# -*- coding: utf-8 -*-
"""
orbital_design_window.py -- 궤도 조건에서 노치 간격(셀 크기) 설계창.
충돌체 지름 2 cm(r_c ~ 8.8 cm) 고정, 정사각격자 간격 d를 스윕해 '떨어져 나온 통제 파편 수'를
d/r_c 의 함수로 본다. 원거리 감쇠지수 n_far 3가지(1.0 / 1.5 / 2.5)를 비교.
"""
from pathlib import Path
import numpy as np
import zlib
def hash(x):  # 고정 시드 (재현성)
    return zlib.crc32(repr(x).encode("utf-8"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fracsim.mesh import build_specimen
from fracsim.shockfield import run_shockfield
from fracsim.fragments import compute_metrics
from fracsim.fracture import crush_radius_mm
from fracsim.kfont import set_korean_font
from fracsim import material as mat
set_korean_font(plt)
OUT = Path(__file__).resolve().parent / "outputs"; OUT.mkdir(exist_ok=True)

V, D_CM, KT = 10_000.0, 2.0, 6.0
PANEL, MESH, THR = 1000.0, 8.0, 40.0
a = D_CM / 200.0
contact = mat.shock_impact(V, a, mat.AL6061, mat.AL6061_SOUND_SPEED)
KE = 0.5 * 2700 * 4/3*np.pi*a**3 * V**2
r_c = crush_radius_mm(contact, mat.AL6061.sigma_f, 2.5)
spacings = [30, 40, 50, 70, 100, 130, 180, 260, 330]
N_FARS = [1.0, 1.5, 2.5]
N_REPS = 6

out = {n: [] for n in N_FARS}
for d in spacings:
    for rep in range(N_REPS):
        pass
print(f"r_c = {r_c/10:.1f} cm,  판 {PANEL/1000:.0f} m, 메시 {MESH:.0f} mm, 임계크기 {THR:.0f} mm")
print(f"{'d(mm)':>6s} {'d/r_c':>6s} | " + " | ".join(f"n_far={n:<4} 개수  최대cm  평균cm" for n in N_FARS))
for d in spacings:
    row = []
    specs = []
    for rep in range(N_REPS):
        rng = np.random.default_rng(hash(("win", d, rep)) % (2**31))
        specs.append(build_specimen("square_grid", size_mm=PANEL, thickness_mm=3.0, mesh_spacing_mm=MESH,
                                     notch_tol_mm=0.15*MESH, boundary_margin_mm=40.0,
                                     impact_offset_mm=tuple(rng.normal(0, 0.02*PANEL, 2)), rng=rng,
                                     pattern_kwargs={"spacing_mm": float(d)}, notch_mode="cross"))
    for n in N_FARS:
        cnt, mx, mean_big = [], [], []
        for rep, sp in enumerate(specs):
            rng = np.random.default_rng(hash(("run", d, rep, n)) % (2**31))
            res = run_shockfield(sp, contact=contact, E_avail_J=0.05*KE, sigma_bulk=mat.AL6061.sigma_f,
                                 Gc_bulk=mat.AL6061.G_IC, Kt=KT, n_atten=2.5, n_far=n, weibull_shape=20.0, rng=rng)
            m = compute_metrics(res, size_threshold_mm=THR)
            L = m.fragment_char_lengths_mm; big = L[L >= THR]
            cnt.append(len(big)); mx.append(big.max() if len(big) else 0.0)
            mean_big.append(big.mean() if len(big) else 0.0)
        out[n].append((d, np.mean(cnt), np.mean(mx), np.mean(mean_big)))
        row.append(f"{np.mean(cnt):6.1f} {np.mean(mx)/10:6.1f} {np.mean(mean_big)/10:6.1f}")
    print(f"{d:6d} {d/r_c:6.2f} | " + " | ".join(f"{r:^22s}" for r in row))

fig, ax = plt.subplots(figsize=(8.2, 5.6))
cols = {1.0: "#378ADD", 1.5: "#639922", 2.5: "#D4537E"}
for n in N_FARS:
    arr = np.array(out[n])
    ax.plot(arr[:, 0] / r_c, arr[:, 1], "o-", color=cols[n], label=f"n_far={n}  (노치 도달반경 {KT**(1/n):.1f} r_c)")
    ax.axvline(KT**(1/n) / np.sqrt(2), color=cols[n], ls=":", lw=1)
ax.set_xlabel("노치 격자 간격 d / 분쇄반경 r_c")
ax.set_ylabel("떨어져 나온 통제 파편 수 (샷당, 임계 이상)")
ax.set_title("궤도 조건 정사각격자 설계창 (충돌체 2 cm, 10 km/s)\n점선 = 예측 한계 d_max = r_c x Kt^(1/n_far) / sqrt(2)")
ax.set_xscale("log"); ax.grid(alpha=0.3, which="both"); ax.legend(fontsize=9)
plt.tight_layout(); plt.savefig(OUT / "orbital_design_window.png", dpi=130)
print("저장:", OUT / "orbital_design_window.png")

import csv
(OUT/"data").mkdir(exist_ok=True)
with open(OUT/"data"/"orbital_design_window.csv","w",newline="",encoding="utf-8-sig") as fh:
    w=csv.writer(fh); w.writerow(["n_far","spacing_mm","spacing_over_r_c","controlled_fragments_per_shot","max_fragment_mm","mean_fragment_mm"])
    for n in N_FARS:
        for (d,c,m,mb) in out[n]:
            w.writerow([n,d,round(d/r_c,3),round(c,2),round(m,1),round(mb,1)])
