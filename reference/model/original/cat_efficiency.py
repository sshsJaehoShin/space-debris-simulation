# -*- coding: utf-8 -*-
"""효율 = 10 cm급(>=10 cm, 그중 10 cm-1 m 트리거 구간) 파편 최소화. 10 cm 미만 셀(촘촘한 격자)의 효과를 점검한다."""
from pathlib import Path
import numpy as np, pandas as pd
from fracsim.mesh import build_specimen
from fracsim.geometry import build_pattern
from fracsim.catastrophic import run_catastrophic, natural_count_above
from fracsim.seeding import stable_seed
from fracsim import material as mat
ROOT = Path(__file__).resolve().parent; OUT = ROOT / "outputs" / "data_real"
AL, C_AL, RHO, RHO_P = mat.AL6061, mat.AL6061_SOUND_SPEED, 2700.0, 7850.0
PANEL, T = 2000.0, 3.0; PM = (PANEL / 1000) ** 2 * T * 1e-3 * RHO
a = 0.035; KE = 0.5 * RHO_P * 4 / 3 * np.pi * a ** 3 * 1e8; contact = mat.shock_impact(1e4, a, AL, C_AL)
DES = [("control", "control", {}, 20.0), ("다트보드 S6R2(기존 ①)", "dartboard", {"n_spokes": 6, "n_rings": 2}, 20.0), ("정사각 30 cm", "square_grid", {"spacing_mm": 300.0}, 20.0)]
DES += [(f"정사각 {d/10:g} cm", "square_grid", {"spacing_mm": float(d)}, 10.0) for d in [60, 70, 80, 90, 110]]
DES += [(f"삼각 선간격 {d/10:g} cm", "triangular_grid", {"spacing_mm": float(d)}, 10.0) for d in [100, 120, 140]]
def _clip(seg, half):   # 판 밖으로 뻗은 선분은 잘라서 센다 (삼각격자 선이 판보다 길게 생성되어 길이가 과대 계산되던 오류 수정)
    (x1, y1), (x2, y2) = seg; dx, dy = x2 - x1, y2 - y1; t0, t1 = 0.0, 1.0
    for p, q in ((-dx, x1 + half), (dx, half - x1), (-dy, y1 + half), (dy, half - y1)):
        if abs(p) < 1e-12:
            if q < 0: return None
        else:
            r = q / p
            if p < 0: t0 = max(t0, r)
            else: t1 = min(t1, r)
    return None if t0 >= t1 else ((x1 + t0 * dx, y1 + t0 * dy), (x1 + t1 * dx, y1 + t1 * dy))
def seglen(pat, kw):
    tot = 0.0
    for sg in build_pattern(pat, PANEL, **kw):
        c = _clip(sg, PANEL / 2)
        if c: tot += np.hypot(c[1][0] - c[0][0], c[1][1] - c[0][1])
    return tot / 1000.0
rows = []
for name, pat, kw, mesh in DES:
    specs = []
    for rep in range(6):
        rng = np.random.default_rng(stable_seed("eff", name, rep))
        specs.append(build_specimen(pat, size_mm=PANEL, thickness_mm=T, mesh_spacing_mm=mesh, notch_tol_mm=0.15 * mesh, boundary_margin_mm=100.0,
                                    impact_offset_mm=tuple(rng.normal(0, 37.5, 2)), rng=rng, pattern_kwargs=kw, notch_mode="cross"))
    for eta in [0.5, 0.8, 0.95]:
        v = []
        for i, sp in enumerate(specs):
            r = run_catastrophic(sp, contact=contact, KE_J=KE, panel_mass_kg=PM, eta_joint=eta, b=1.71, rng=np.random.default_rng(stable_seed("eff2", name, eta, i)))
            cl, Lm = r["cells_L"], r["Lmax"]
            n10 = (cl >= 0.1).sum() + natural_count_above(Lm, 0.1); ntrg = ((cl >= 0.1) & (cl < 1.0)).sum() + natural_count_above(Lm, 0.1) - natural_count_above(Lm, 1.0)
            v.append([n10, ntrg, r["N_ge_1cm"] - n10, r["N_ge_1cm"], r["n_cells"], r["pool_mass_kg"], r["max_fragment_cm"]])
        m = np.mean(v, axis=0)
        rows.append(dict(design=name, eta=eta, N_ge_10cm=m[0], N_trig=m[1], N_1to10cm=m[2], N_ge_1cm=m[3], cells=m[4], pool_kg=m[5], max_cm=m[6], notch_m=seglen(pat, kw)))
d = pd.DataFrame(rows)
c = d[d.design == "control"].set_index("eta")
for k in ["N_ge_10cm", "N_trig", "N_1to10cm", "N_ge_1cm"]: d[f"{k}_vs_ctl_pct"] = d.apply(lambda r: (r[k] / c.loc[r.eta, k] - 1) * 100, axis=1)
d.round(2).to_csv(OUT / "cat_G_efficiency_fine_cells.csv", index=False, encoding="utf-8-sig")
pd.set_option("display.width", 230)
print(d[d.eta == 0.8][["design", "cells", "N_ge_10cm", "N_ge_10cm_vs_ctl_pct", "N_trig_vs_ctl_pct", "N_1to10cm_vs_ctl_pct", "N_ge_1cm_vs_ctl_pct", "max_cm", "notch_m"]].round(0).to_string(index=False))
print(d[d.design.isin(["정사각 8 cm", "정사각 6 cm", "다트보드 S6R2(기존 ①)"])][["design", "eta", "N_ge_10cm_vs_ctl_pct", "N_ge_1cm_vs_ctl_pct", "pool_kg"]].round(0).to_string(index=False))
