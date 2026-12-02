# -*- coding: utf-8 -*-
"""파국 영역(지름 7 cm)에서 노치 설계 후보를 넓게 스윕해 10 cm-1 m 트리거 구간, 1 m 이상 질량, 가정 강건성으로 비교한다."""
from pathlib import Path
import itertools, numpy as np, pandas as pd
from fracsim.mesh import build_specimen
from fracsim.catastrophic import run_catastrophic, natural_count_above, natural_lmax
from fracsim.seeding import stable_seed
from fracsim import material as mat
ROOT = Path(__file__).resolve().parent; OUT = ROOT / "outputs" / "data_real"
AL, C_AL, RHO, RHO_P = mat.AL6061, mat.AL6061_SOUND_SPEED, 2700.0, 7850.0
PANEL, T, MESH = 2000.0, 3.0, 20.0; PM = (PANEL / 1000) ** 2 * T * 1e-3 * RHO; tm = T * 1e-3
a = 0.035; KE = 0.5 * RHO_P * 4 / 3 * np.pi * a ** 3 * 1e8; contact = mat.shock_impact(1e4, a, AL, C_AL)
DES = [("control", "control", {})]
for sp_, rg_ in itertools.product([3, 4, 5, 6, 8], [1, 2, 3]): DES.append((f"dartboard S{sp_} R{rg_}", "dartboard", {"n_spokes": sp_, "n_rings": rg_}))
for n_ in [4, 6, 8]: DES.append((f"radial S{n_}", "radial", {"n_spokes": n_}))
for r_ in [2, 3]: DES.append((f"ring R{r_}", "ring", {"n_rings": r_}))
for d_ in [450, 600, 800]: DES.append((f"square {d_//10}cm", "square_grid", {"spacing_mm": float(d_)}))
for d_ in [400, 600]: DES.append((f"triangular {d_//10}cm", "triangular_grid", {"spacing_mm": float(d_)}))
def nat_area(Lmax, B, L1, L2):
    L2 = min(L2, Lmax)
    if Lmax <= L1: return 0.0
    if abs(2 - B) < 1e-9: return Lmax ** B * B * np.log(L2 / L1)
    return Lmax ** B * B * (L2 ** (2 - B) - L1 ** (2 - B)) / (2 - B)
def metrics(r, B):
    cl, Lm = r["cells_L"], r["Lmax"]; trig = (cl >= 0.1) & (cl < 1.0); src = cl >= 1.0
    return [r["N_ge_1cm"], trig.sum() + natural_count_above(Lm, 0.1, B) - natural_count_above(Lm, 1.0, B), (cl[trig] ** 2).sum() + nat_area(Lm, B, 0.1, 1.0),
            (cl[src] ** 2).sum() * tm * RHO + 0.0, r["max_fragment_cm"]]
BE = [(1.71, 0.8), (1.5, 0.5), (1.5, 0.95), (2.0, 0.5), (2.0, 0.95), (1.71, 0.5), (1.71, 0.95)]
res = {}
for name, pat, kw in DES:
    specs = []
    for rep in range(8):
        rng = np.random.default_rng(stable_seed("opt", name, rep))
        specs.append(build_specimen(pat, size_mm=PANEL, thickness_mm=T, mesh_spacing_mm=MESH, notch_tol_mm=0.15 * MESH, boundary_margin_mm=100.0,
                                    impact_offset_mm=tuple(rng.normal(0, 37.5, 2)), rng=rng, pattern_kwargs=kw, notch_mode="cross"))
    for (B, eta) in BE:
        acc = []
        for i, sp in enumerate(specs):
            r = run_catastrophic(sp, contact=contact, KE_J=KE, panel_mass_kg=PM, eta_joint=eta, b=B, rng=np.random.default_rng(stable_seed("o2", name, B, eta, i)))
            acc.append(metrics(r, B) + [r["n_cells"]])
        res[(name, B, eta)] = np.mean(acc, axis=0)
rows = []
for name, pat, kw in DES[1:]:
    rel = {k: [] for k in ["N_ge_1cm", "N_trig", "A_trig"]}; msrc = []; mx = []; nc = None
    for (B, eta) in BE:
        v = res[(name, B, eta)]; c = res[("control", B, eta)]
        rel["N_ge_1cm"].append(v[0] / c[0] - 1); rel["N_trig"].append(v[1] / c[1] - 1); rel["A_trig"].append(v[2] / c[2] - 1); msrc.append(v[3]); mx.append(v[4]); nc = v[5]
    base = BE.index((1.71, 0.8))
    rows.append(dict(design=name, cells=nc, small_vs_ctl=rel["N_ge_1cm"][base] * 100, trig_vs_ctl=rel["N_trig"][base] * 100, area_vs_ctl=rel["A_trig"][base] * 100,
                     trig_worst=max(rel["N_trig"]) * 100, area_worst=max(rel["A_trig"]) * 100, small_worst=max(rel["N_ge_1cm"]) * 100,
                     M_src_kg=msrc[base], max_cm=mx[base]))
d = pd.DataFrame(rows); d.round(1).to_csv(OUT / "cat_F_design_search.csv", index=False, encoding="utf-8-sig")
pd.set_option("display.width", 220); pd.set_option("display.max_rows", 100)
print(d.round(0).sort_values("trig_vs_ctl").to_string(index=False))
