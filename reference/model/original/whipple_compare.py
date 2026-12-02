# -*- coding: utf-8 -*-
"""
whipple_compare.py -- Whipple 방패 위성과 노치 패널의 2차 파편 비교 (파국 영역, 철 구 지름 7 cm, 10 km/s).

(1) Whipple 방패가 막을 수 있는 한계: Christiansen 탄도한계식 d_c (프로젝트 문서 `shielding.py` 식)
(2) 구조가 파국적으로 부서질 때 파편 수: 범퍼(1.5 mm Al, 16.2 kg)가 후벽(3 mm Al, 32.4 kg) 앞에 더해진 구조의 자연 파쇄 분포
    - 범퍼와 후벽이 독립적으로 부서진다고 보는 경우 (상한)
    - NASA SBM의 단일 질량 스케일링 N ~ M^0.75 로 보는 경우 (하한)
(3) 노치를 후벽만 / 범퍼와 후벽 모두 새긴 경우
주의: 방패가 막지 못하는 크기에서 범퍼가 만드는 '파편운'과 배면 분출은 이 모델이 계산하지 않는다 (문서는 정성적으로 '많음'으로만 서술).
"""
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fracsim.mesh import build_specimen
from fracsim.catastrophic import run_catastrophic
from fracsim.seeding import stable_seed
from fracsim.kfont import set_korean_font
from fracsim import material as mat
set_korean_font(plt)
ROOT = Path(__file__).resolve().parent; OUT = ROOT / "outputs" / "data_real"; FIG = ROOT / "outputs"
AL, C_AL, RHO, RHO_P = mat.AL6061, mat.AL6061_SOUND_SPEED, 2700.0, 7850.0

# ---------- (1) Whipple 탄도한계 d_c [cm] (Christiansen 1993, 초고속 영역 V cos(theta) >= 7 km/s) ----------
def dc_cm(tw_cm, S_cm, V_kms, rho_p=7.85, rho_b=2.7, sigma_ksi=40.0, theta_deg=0.0):
    return 3.918 * tw_cm ** (2 / 3) * rho_p ** (-1 / 3) * rho_b ** (-1 / 9) * (V_kms * np.cos(np.radians(theta_deg))) ** (-2 / 3) * S_cm ** (1 / 3) * (sigma_ksi / 70.0) ** (1 / 3)
SHIELDS = [("얇은 후벽 3 mm, 이격 10 cm", 0.3, 10.0), ("얇은 후벽 3 mm, 이격 20 cm", 0.3, 20.0), ("두꺼운 후벽 15 mm, 이격 20 cm", 1.5, 20.0)]
rows = []
for nm, tw, S in SHIELDS:
    for V in [7.0, 10.0, 14.0]: rows.append(dict(shield=nm, V_kms=V, d_c_cm=dc_cm(tw, S, V)))
pd.DataFrame(rows).round(3).to_csv(OUT / "whipple_A_ballistic_limit.csv", index=False, encoding="utf-8-sig")
# 문서의 면밀도 스케일링 sigma_W = 4.25 d^1.5 [g/cm2] 로 d를 막는 데 필요한 방패 질량 [kg/m2]
pd.DataFrame([dict(d_cm=d, areal_kg_m2=4.25 * d ** 1.5 * 10.0) for d in [0.1, 0.3, 1.0, 3.0, 10.0]]).round(2).to_csv(OUT / "whipple_A2_areal_density.csv", index=False, encoding="utf-8-sig")

# ---------- (2)(3) 파국 영역 파편 수 비교 ----------
PANEL, MESH_COARSE = 2000.0, 20.0
a = 0.035; KE = 0.5 * RHO_P * 4 / 3 * np.pi * a ** 3 * 1e8; contact = mat.shock_impact(1e4, a, AL, C_AL)
M_WALL = (PANEL / 1000) ** 2 * 3.0e-3 * RHO; M_BUMP = (PANEL / 1000) ** 2 * 1.5e-3 * RHO
DES = {"정사각 8 cm": ("square_grid", {"spacing_mm": 80.0}, 10.0), "삼각 12 cm": ("triangular_grid", {"spacing_mm": 120.0}, 10.0), "다트보드 6·2": ("dartboard", {"n_spokes": 6, "n_rings": 2}, 20.0)}
def spec(pat, kw, mesh, thick, rep):
    rng = np.random.default_rng(stable_seed("wh", pat, repr(kw), thick, rep))
    return build_specimen(pat, size_mm=PANEL, thickness_mm=thick, mesh_spacing_mm=mesh, notch_tol_mm=0.15 * mesh, boundary_margin_mm=100.0,
                          impact_offset_mm=tuple(rng.normal(0, 37.5, 2)), rng=rng, pattern_kwargs=kw, notch_mode="cross")
def counts(pat, kw, mesh, thick, mass, rep, tag):
    sp = spec(pat, kw, mesh, thick, rep)
    r = run_catastrophic(sp, contact=contact, KE_J=KE, panel_mass_kg=mass, eta_joint=0.8, b=1.71, rng=np.random.default_rng(stable_seed("whc", tag, pat, thick, rep)))
    return np.array([r["N_ge_1cm"], r["N_ge_10cm"], r["pool_mass_kg"]])
REPS = 6; res = {}
def avg(pat, kw, mesh, thick, mass, tag): return np.mean([counts(pat, kw, mesh, thick, mass, r, tag) for r in range(REPS)], axis=0)
plain = avg("control", {}, 20.0, 3.0, M_WALL, "plain"); bump = avg("control", {}, 20.0, 1.5, M_BUMP, "bump")
rows = [dict(case="일반 패널 (3 mm, 노치 없음)", pattern="--", N_1cm=plain[0], N_10cm=plain[1]),
        dict(case="Whipple (범퍼 1.5 mm + 후벽 3 mm), 노치 없음 [독립 파쇄 가정, 상한]", pattern="--", N_1cm=plain[0] + bump[0], N_10cm=plain[1] + bump[1]),
        dict(case="Whipple, 노치 없음 [SBM 단일 질량 스케일링, 하한]", pattern="--", N_1cm=plain[0] * ((M_WALL + M_BUMP) / M_WALL) ** 0.75, N_10cm=plain[1] * ((M_WALL + M_BUMP) / M_WALL) ** 0.75)]
for nm, (pat, kw, mesh) in DES.items():
    wall = avg(pat, kw, mesh, 3.0, M_WALL, "wall"); bump_n = avg(pat, kw, mesh, 1.5, M_BUMP, "bumpn")
    rows.append(dict(case="노치 패널 (Whipple 없음)", pattern=nm, N_1cm=wall[0], N_10cm=wall[1]))
    rows.append(dict(case="Whipple + 후벽에만 노치", pattern=nm, N_1cm=bump[0] + wall[0], N_10cm=bump[1] + wall[1]))
    rows.append(dict(case="Whipple + 범퍼와 후벽 모두 노치", pattern=nm, N_1cm=bump_n[0] + wall[0], N_10cm=bump_n[1] + wall[1]))
d = pd.DataFrame(rows); d["N_1cm_vs_plain_pct"] = (d.N_1cm / plain[0] - 1) * 100; d["N_10cm_vs_plain_pct"] = (d.N_10cm / plain[1] - 1) * 100
d.round(1).to_csv(OUT / "whipple_B_catastrophic_counts.csv", index=False, encoding="utf-8-sig")
pd.set_option("display.width", 220); print(d.round(0).to_string(index=False))

# ---------- 그림 ----------
fig, ax = plt.subplots(1, 2, figsize=(14, 5.2)); groups = ["일반 패널", "Whipple\n(노치 없음)", "노치 패널\n(Whipple 없음)", "Whipple +\n후벽에만 노치", "Whipple +\n범퍼·후벽 노치"]
cols = {"정사각 8 cm": "#378ADD", "삼각 12 cm": "#639922", "다트보드 6·2": "#D4537E"}
for a_, key, ttl in zip(ax, ["N_1cm", "N_10cm"], ["1 cm 이상 파편 수", "10 cm 이상 파편 수"]):
    a_.bar(0, plain[0 if key == "N_1cm" else 1], color="#888880"); w = d[d.case.str.startswith("Whipple (범퍼")][key].iloc[0]; a_.bar(1, w, color="#B0B0A8"); a_.text(1, w, "상한", ha="center", va="bottom", fontsize=8)
    lo = d[d.case.str.contains("SBM")][key].iloc[0]; a_.plot([0.6, 1.4], [lo, lo], color="k", ls="--"); a_.text(1.45, lo, "하한(SBM)", fontsize=8, va="center")
    for k, (nm, c) in enumerate(cols.items()):
        for gi, cs in zip([2, 3, 4], ["노치 패널 (Whipple 없음)", "Whipple + 후벽에만 노치", "Whipple + 범퍼와 후벽 모두 노치"]):
            v = d[(d.case == cs) & (d.pattern == nm)][key].iloc[0]; a_.bar(gi + (k - 1) * 0.25, v, 0.25, color=c, label=nm if gi == 2 else None)
    a_.set_yscale("log"); a_.set_xticks(range(5)); a_.set_xticklabels(groups, fontsize=9); a_.set_title(ttl + " (파국 영역, 지름 7 cm, η=0.8)"); a_.grid(alpha=.3, which="both", axis="y")
ax[0].legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIG / "whipple_compare.png", dpi=125); plt.close()
