# -*- coding: utf-8 -*-
"""분쇄 코어 낱알까지 포함한 '분리되는 전체'를 대조군과 비교한다 (지름 7 cm, 10 km/s)."""
from pathlib import Path
import numpy as np, pandas as pd
from fracsim.mesh import build_specimen
from fracsim.shockfield import run_shockfield
from fracsim.fragments import compute_metrics
from fracsim.seeding import stable_seed
from fracsim import material as mat
OUT = Path(__file__).resolve().parent / "outputs" / "data_real"; OUT.mkdir(parents=True, exist_ok=True)
AL = mat.AL6061; PANEL = 2000.0; T = 3.0; RHO = 2700.0; PM = (PANEL / 1000) ** 2 * T * 1e-3 * RHO
P5 = {"control": ("control", {}), "single_line": ("single_line", {}), "square_grid": ("square_grid", {"spacing_mm": 300.0}),
      "dartboard": ("dartboard", {"n_spokes": 8, "n_rings": 3}), "half_grid": ("half_grid", {"spacing_mm": 150.0, "dense_side": "right"})}
a = 0.035; KE = 0.5 * 7850.0 * 4 / 3 * np.pi * a ** 3 * 1e8; contact = mat.shock_impact(1e4, a, AL, mat.AL6061_SOUND_SPEED)
rows = []
for pn, (pat, kw) in P5.items():
    for rep in range(10):
        rng = np.random.default_rng(stable_seed("spec", pn, repr(sorted(kw.items())), rep, PANEL, 20.0))
        sp = build_specimen(pat, size_mm=PANEL, thickness_mm=T, mesh_spacing_mm=20.0, notch_tol_mm=3.0, boundary_margin_mm=100.0,
                            impact_offset_mm=tuple(rng.normal(0, 37.5, 2)), rng=rng, pattern_kwargs=kw, notch_mode="cross")
        for n in [1.0, 2.5]:
            res = run_shockfield(sp, contact=contact, E_avail_J=0.05 * KE, sigma_bulk=AL.sigma_f, Gc_bulk=AL.G_IC, Kt=6.0, n_atten=2.5, n_far=n,
                                 weibull_shape=20.0, rng=np.random.default_rng(stable_seed("K", pn, n, rep)))
            m = compute_metrics(res, size_threshold_mm=75.0); L = m.fragment_char_lengths_mm
            big = L >= 75.0; mass = lambda x: (x ** 2).sum() * 1e-6 * T * 1e-3 * RHO
            rows.append(dict(n_far=n, pattern=pn, rep=rep, detached_total=len(L), small_grains=int((~big).sum()), large_ge7p5cm=int(big.sum()),
                             small_mass_kg=mass(L[~big]), large_mass_kg=mass(L[big])))
d = pd.DataFrame(rows).groupby(["n_far", "pattern"], sort=False).mean(numeric_only=True).drop(columns="rep").reset_index()
d["total_mass_kg"] = d.small_mass_kg + d.large_mass_kg; d["total_pct_of_panel"] = d.total_mass_kg / PM * 100
d.round(2).to_csv(OUT / "real_K_total_detached.csv", index=False, encoding="utf-8-sig")
pd.set_option("display.width", 200); print(d.round(1).to_string(index=False)); print("panel mass", PM)
