# -*- coding: utf-8 -*-
"""
연쇄 파편화(캐스케이드)의 주범인 10 cm ~ 1 m급 파편을 기준으로 패턴을 비교한다 (파국 영역, 지름 7 cm, 10 km/s).
  N_trig  : 10 cm ~ 1 m 파편 수          A_trig : 그 구간 파편의 면적합 (충돌 단면적, 충돌 확률에 비례)
  N_src   : 1 m 이상 파편 수 / M_src : 그 질량 (질량 공급원)
"""
from pathlib import Path
import numpy as np, pandas as pd
from fracsim.mesh import build_specimen
from fracsim.catastrophic import run_catastrophic, natural_count_above
from fracsim.seeding import stable_seed
from fracsim import material as mat
ROOT = Path(__file__).resolve().parent; OUT = ROOT / "outputs" / "data_real"; OUT.mkdir(parents=True, exist_ok=True)
AL, C_AL, RHO, RHO_P = mat.AL6061, mat.AL6061_SOUND_SPEED, 2700.0, 7850.0
PANEL, T, MESH, B, ETA = 2000.0, 3.0, 20.0, 1.71, 0.8
PM = (PANEL / 1000) ** 2 * T * 1e-3 * RHO; tm = T * 1e-3
a = 0.035; KE = 0.5 * RHO_P * 4 / 3 * np.pi * a ** 3 * 1e8; contact = mat.shock_impact(1e4, a, AL, C_AL)
DES = [("control", "control", {}), ("single_line", "single_line", {}),
       ("square 30cm", "square_grid", {"spacing_mm": 300.0}), ("square 45cm", "square_grid", {"spacing_mm": 450.0}), ("square 60cm", "square_grid", {"spacing_mm": 600.0}),
       ("dartboard 스포크8 링3", "dartboard", {"n_spokes": 8, "n_rings": 3}), ("dartboard 스포크4 링2", "dartboard", {"n_spokes": 4, "n_rings": 2}),
       ("dartboard 스포크6 링2", "dartboard", {"n_spokes": 6, "n_rings": 2}), ("dartboard 스포크8 링2", "dartboard", {"n_spokes": 8, "n_rings": 2}),
       ("dartboard 스포크12 링3", "dartboard", {"n_spokes": 12, "n_rings": 3}), ("dartboard 스포크8 링5", "dartboard", {"n_spokes": 8, "n_rings": 5}),
       ("half_grid 15cm", "half_grid", {"spacing_mm": 150.0, "dense_side": "right"}), ("half_grid 30cm", "half_grid", {"spacing_mm": 300.0, "dense_side": "right"})]
def nat_area(Lmax, L1, L2):   # 자연 분포에서 [L1, L2] 파편의 면적합 (L>=t 판 파편)
    L2 = min(L2, Lmax)
    if Lmax <= L1: return 0.0
    return Lmax ** B * B * (L2 ** (2 - B) - L1 ** (2 - B)) / (2 - B)
rows = []
for name, pat, kw in DES:
    for rep in range(10):
        rng = np.random.default_rng(stable_seed("trg", name, rep))
        sp = build_specimen(pat, size_mm=PANEL, thickness_mm=T, mesh_spacing_mm=MESH, notch_tol_mm=0.15 * MESH, boundary_margin_mm=100.0,
                            impact_offset_mm=tuple(rng.normal(0, 37.5, 2)), rng=rng, pattern_kwargs=kw, notch_mode="cross")
        r = run_catastrophic(sp, contact=contact, KE_J=KE, panel_mass_kg=PM, eta_joint=ETA, b=B, rng=np.random.default_rng(stable_seed("trg2", name, rep)))
        cl, Lm = r["cells_L"], r["Lmax"]
        trig = (cl >= 0.1) & (cl < 1.0); src = cl >= 1.0
        n_trig = trig.sum() + natural_count_above(Lm, 0.1) - natural_count_above(Lm, 1.0)
        a_trig = (cl[trig] ** 2).sum() + nat_area(Lm, 0.1, 1.0)
        rows.append(dict(design=name, N_ge_1cm=r["N_ge_1cm"], N_trig_10cm_1m=n_trig, A_trig_m2=a_trig, N_src_gt1m=src.sum() + natural_count_above(Lm, 1.0),
                         M_src_kg=(cl[src] ** 2).sum() * tm * RHO, max_cm=r["max_fragment_cm"], n_cells=r["n_cells"]))
d = pd.DataFrame(rows).groupby("design", sort=False).mean().reset_index()
c = d[d.design == "control"].iloc[0]
for k in ["N_ge_1cm", "N_trig_10cm_1m", "A_trig_m2"]: d[f"{k}_vs_control_pct"] = (d[k] / c[k] - 1) * 100
d.round(3).to_csv(OUT / "cat_E_trigger_metric.csv", index=False, encoding="utf-8-sig")
pd.set_option("display.width", 220)
print(d[["design", "n_cells", "N_ge_1cm_vs_control_pct", "N_trig_10cm_1m", "N_trig_10cm_1m_vs_control_pct", "A_trig_m2", "A_trig_m2_vs_control_pct", "N_src_gt1m", "M_src_kg", "max_cm"]].round(1).to_string(index=False))
