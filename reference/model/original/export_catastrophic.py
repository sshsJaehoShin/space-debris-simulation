# -*- coding: utf-8 -*-
"""
export_catastrophic.py -- 파국 영역에서 '노치 없음(많고 작음)' vs '노치 있음(적고 큼)' 가설을 직접 비교한다.
같은 에너지, 같은 패널(2 m x 2 m x 3 mm Al, 32.4 kg), 철 구 10 km/s. Q*=40 J/g, b=1.71, l_min=1 mm, eta=0.8 (프로젝트 문서 기본값).
출력: outputs/data_real/cat_*.csv , outputs/real_cat_fig*.png
"""
import time
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fracsim.mesh import build_specimen
from fracsim.catastrophic import run_catastrophic, natural_count_above
from fracsim.seeding import stable_seed
from fracsim.kfont import set_korean_font
from fracsim import material as mat
set_korean_font(plt)
ROOT = Path(__file__).resolve().parent; OUT = ROOT / "outputs" / "data_real"; OUT.mkdir(parents=True, exist_ok=True); FIG = ROOT / "outputs"
AL, C_AL, RHO, RHO_P = mat.AL6061, mat.AL6061_SOUND_SPEED, 2700.0, 7850.0
PANEL, T_MM, MESH, V0 = 2000.0, 3.0, 20.0, 10_000.0
PM = (PANEL / 1000) ** 2 * T_MM * 1e-3 * RHO
P5 = {"control": ("control", {}), "single_line": ("single_line", {}), "square_grid": ("square_grid", {"spacing_mm": 300.0}),
      "dartboard": ("dartboard", {"n_spokes": 8, "n_rings": 3}), "half_grid": ("half_grid", {"spacing_mm": 150.0, "dense_side": "right"})}
cols = {"control": "#888880", "single_line": "#F2A623", "square_grid": "#378ADD", "dartboard": "#D4537E", "half_grid": "#639922"}
t0 = time.time(); _c = {}
def spec(pname, pat, kw, rep):
    key = (pname, repr(sorted(kw.items())), rep)
    if key not in _c:
        rng = np.random.default_rng(stable_seed("cspec", *key))
        _c[key] = build_specimen(pat, size_mm=PANEL, thickness_mm=T_MM, mesh_spacing_mm=MESH, notch_tol_mm=0.15 * MESH, boundary_margin_mm=100.0,
                                 impact_offset_mm=tuple(rng.normal(0, 37.5, 2)), rng=rng, pattern_kwargs=kw, notch_mode="cross")
    return _c[key]
def run(sp, D_cm, seed, eta=0.8, b=1.71, v=V0):
    a = D_cm / 200.0; KE = 0.5 * RHO_P * 4 / 3 * np.pi * a ** 3 * v ** 2
    return run_catastrophic(sp, contact=mat.shock_impact(v, a, AL, C_AL), KE_J=KE, panel_mass_kg=PM, eta_joint=eta, b=b, rng=np.random.default_rng(seed))
KEYS = ["Ep_J_per_g", "n_cells", "cell_mass_kg", "pool_mass_kg", "Lmax_nat_cm", "N_ge_1mm", "N_ge_1cm", "N_ge_10cm", "max_fragment_cm", "R_cells"]
def agg(rows):
    df = pd.DataFrame(rows); return df

# ---------- A. 충돌체 지름 스윕 (20회) ----------
rows = []
for D in [2.0, 3.5, 5.0, 7.0, 10.0, 12.7]:
    for pname, (pat, kw) in P5.items():
        for rep in range(20):
            r = run(spec(pname, pat, kw, rep), D, stable_seed("cA", pname, D, rep))
            rows.append(dict(D_cm=D, pattern=pname, rep=rep, catastrophic=r["catastrophic"], **{k: r[k] for k in KEYS}))
A = pd.DataFrame(rows)
S = A.groupby(["D_cm", "pattern"], sort=False)[KEYS + ["catastrophic"]].mean().reset_index()
ctl = S[S.pattern == "control"].set_index("D_cm")
for k in ["N_ge_1mm", "N_ge_1cm", "N_ge_10cm"]:
    S[f"{k}_vs_control_pct"] = S.apply(lambda r: (r[k] / ctl.loc[r.D_cm, k] - 1) * 100, axis=1)
S.round(3).to_csv(OUT / "cat_A_diameter_sweep.csv", index=False, encoding="utf-8-sig")
print(f"[A] {time.time()-t0:.0f}s")

# ---------- B. 셀 크기(간격) 스윕: 정사각격자, D=7 cm ----------
rows = []
for d in [60, 80, 100, 150, 200, 300, 450, 600]:
    for rep in range(10):
        r = run(spec(f"sg{d}", "square_grid", {"spacing_mm": float(d)}, rep), 7.0, stable_seed("cB", d, rep))
        rows.append(dict(spacing_mm=d, rep=rep, **{k: r[k] for k in KEYS}))
Bd = pd.DataFrame(rows).groupby("spacing_mm")[KEYS].mean().reset_index()
c7 = S[(S.D_cm == 7.0) & (S.pattern == "control")].iloc[0]
for k in ["N_ge_1mm", "N_ge_1cm", "N_ge_10cm"]: Bd[f"{k}_vs_control_pct"] = (Bd[k] / c7[k] - 1) * 100
Bd.round(3).to_csv(OUT / "cat_B_cell_size_sweep.csv", index=False, encoding="utf-8-sig")

# ---------- C. 가정 민감도 (eta, b) : 정사각격자 300 mm, 다트보드, D=7 ----------
rows = []
for b in [1.5, 1.71, 2.0]:
    for eta in [0.5, 0.8, 0.95]:
        res = {}
        for pname in ["control", "square_grid", "dartboard"]:
            pat, kw = P5[pname]; vals = []
            for rep in range(10):
                r = run(spec(pname, pat, kw, rep), 7.0, stable_seed("cC", pname, b, eta, rep), eta=eta, b=b)
                vals.append([r["N_ge_1mm"], r["N_ge_1cm"], r["N_ge_10cm"]])
            res[pname] = np.mean(vals, axis=0)
        for pname in ["square_grid", "dartboard"]:
            rows.append(dict(b=b, eta=eta, pattern=pname, **{f"{k}_vs_control_pct": (res[pname][i] / res["control"][i] - 1) * 100 for i, k in enumerate(["N_ge_1mm", "N_ge_1cm", "N_ge_10cm"])},
                             control_N_ge_1cm=res["control"][1], control_N_ge_10cm=res["control"][2]))
pd.DataFrame(rows).round(2).to_csv(OUT / "cat_C_assumption_sensitivity.csv", index=False, encoding="utf-8-sig")

# ---------- D. 누적 크기분포 N(>L), D=7 ----------
Lg = np.logspace(np.log10(0.001), np.log10(2.0), 60); curves = {}
for pname, (pat, kw) in P5.items():
    acc = np.zeros_like(Lg)
    for rep in range(20):
        r = run(spec(pname, pat, kw, rep), 7.0, stable_seed("cA", pname, 7.0, rep))
        acc += np.array([(r["cells_L"] >= L).sum() + natural_count_above(r["Lmax"], L) for L in Lg])
    curves[pname] = acc / 20
pd.DataFrame({"L_cm": Lg * 100, **{p: curves[p] for p in P5}}).round(3).to_csv(OUT / "cat_D_cumulative_N.csv", index=False, encoding="utf-8-sig")
print(f"[B-D] {time.time()-t0:.0f}s")

# ---------- 레짐 표 ----------
rows = []
for D in [1.0, 2.0, 3.5, 5.0, 7.0, 10.0, 12.7]:
    a = D / 200; KE = 0.5 * RHO_P * 4 / 3 * np.pi * a ** 3 * V0 ** 2
    rows.append(dict(D_cm=D, mass_kg=RHO_P * 4 / 3 * np.pi * a ** 3, KE_MJ=KE / 1e6, Ep_panel_J_per_g=KE / (PM * 1000), Ep_1t_sat_J_per_g=KE / 1e6))
pd.DataFrame(rows).round(3).to_csv(OUT / "cat_regime_table.csv", index=False, encoding="utf-8-sig")

# ================= 그림 =================
fig, ax = plt.subplots(1, 2, figsize=(13, 4.8))
for p in P5: ax[0].loglog(Lg * 100, np.maximum(curves[p], 1e-3), "-", color=cols[p], lw=2, label=p)
ax[0].set_ylim(0.5, 1e6); ax[0].axvline(10, color="k", ls=":", lw=1); ax[0].text(10.5, 2e5, "10 cm(추적 가능)", fontsize=8); ax[0].axvline(1, color="k", ls=":", lw=1); ax[0].text(1.05, 2e5, "1 cm", fontsize=8)
ax[0].set_xlabel("파편 특성길이 L [cm]"); ax[0].set_ylabel("N(>L)  (샷당)"); ax[0].set_title("파국 영역 누적 크기분포 (철 구 지름 7 cm, 10 km/s)"); ax[0].grid(alpha=.3, which="both"); ax[0].legend(fontsize=8)
Sd = pd.read_csv(OUT / "cat_A_diameter_sweep.csv", encoding="utf-8-sig")
for p in ["square_grid", "dartboard", "half_grid", "single_line"]:
    g = Sd[Sd.pattern == p]; ax[1].plot(g.D_cm, g.N_ge_1cm_vs_control_pct, "o-", color=cols[p], label=f"{p}: 1 cm 이상")
    ax[1].plot(g.D_cm, g.N_ge_10cm_vs_control_pct, "s--", color=cols[p], alpha=.6, label=f"{p}: 10 cm 이상")
ax[1].axhline(0, color="k", lw=1); ax[1].set_xlabel("충돌체 지름 [cm]"); ax[1].set_ylabel("대조군 대비 파편 수 변화 [%]"); ax[1].set_title("파편 수 변화 (음수 = 노치가 파편을 줄임)"); ax[1].grid(alpha=.3); ax[1].legend(fontsize=6.5, ncol=2)
plt.tight_layout(); plt.savefig(FIG / "real_cat_fig1.png", dpi=130); plt.close()
Bq = pd.read_csv(OUT / "cat_B_cell_size_sweep.csv", encoding="utf-8-sig")
fig, ax = plt.subplots(figsize=(7.4, 4.8))
ax.semilogx(Bq.spacing_mm / 10, Bq.N_ge_1cm_vs_control_pct, "o-", color="#378ADD", label="1 cm 이상 파편 수")
ax.semilogx(Bq.spacing_mm / 10, Bq.N_ge_10cm_vs_control_pct, "s--", color="#D4537E", label="10 cm 이상 파편 수")
ax.axhline(0, color="k", lw=1); ax.axvline(10, color="gray", ls=":", lw=1); ax.text(10.5, ax.get_ylim()[1] * 0.85, "셀 10 cm", fontsize=8)
ax.set_xlabel("정사각격자 셀 크기 [cm]"); ax.set_ylabel("대조군 대비 파편 수 변화 [%]"); ax.set_title("셀 크기에 따른 효과 (지름 7 cm, 파국 영역)"); ax.grid(alpha=.3, which="both"); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIG / "real_cat_fig2.png", dpi=130); plt.close()
print(f"[그림] {time.time()-t0:.0f}s")
