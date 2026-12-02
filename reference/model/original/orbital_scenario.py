# -*- coding: utf-8 -*-
"""
orbital_scenario.py -- '원래 실험 조건'(궤도 충돌) 시뮬레이션.

실험실 장비 한계(130 m/s, 80 mm 시편)를 벗고, 프로젝트 문서의 기준 시나리오를 그대로 쓴다.
  충돌체 : 알루미늄 구, 10 km/s            (문서: 위성 파편 충돌 10 km/s)
  표적   : Al 6061 구조 패널 2 m x 2 m, 두께 3 mm (실험실 시편의 25배 확대)
  노치   : 실험실 패턴을 같은 비율로 확대 (정사각격자 12 mm -> 300 mm 등), Kt=6 동일
  변수   : 충돌체 지름 D (1~7 cm) x 감쇠지수 n (1.0 / 2.5)  -- 노치 형태가 유일한 설계변수
"""
import os, sys, time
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
from fracsim.plotting import plot_fracture, plot_fragments_map, PATTERN_COLORS
from fracsim.kfont import set_korean_font
from fracsim import material as mat
set_korean_font(plt)

OUT = Path(__file__).resolve().parent / "outputs"; OUT.mkdir(exist_ok=True)

V = 10_000.0
PANEL_MM, THICK_MM, MESH_MM = 2000.0, 3.0, 20.0
S = PANEL_MM / 80.0                      # 실험실 대비 확대비 (25배)
KT, ETA, M_WEIBULL = 6.0, 0.05, 20.0
AIM_STD_MM = 1.5 * S
THRESH_MM = 3.0 * S                      # 실험실 임계크기 3 mm의 같은 비율
D_LIST_CM = [1.0, 2.0, 3.5, 7.0]
N_LIST = [1.0, 2.5]   # 여기서 N은 원거리(탄성파) 감쇠지수 n_far, 근거리는 2.5 고정
N_REPS = 6

PATTERNS = {                             # 실험실 파라미터 x S
    "control": ("control", {}),
    "single_line": ("single_line", {}),
    "square_grid": ("square_grid", {"spacing_mm": 12.0 * S}),
    "dartboard": ("dartboard", {"n_spokes": 8, "n_rings": 3}),
    "half_grid": ("half_grid", {"spacing_mm": 6.0 * S, "dense_side": "right"}),
}

def R_of(angles):
    if len(angles) == 0: return np.nan
    r = np.radians(angles); return float(np.hypot(np.mean(np.cos(r)), np.mean(np.sin(r))))

# 시편은 (패턴, rep)당 1번만 만들어 모든 (D, n)에 재사용한다 (같은 시편에 충돌체만 바꿈)
t0 = time.time()
specs = {}
for name, (pat, kw) in PATTERNS.items():
    for rep in range(N_REPS):
        rng = np.random.default_rng(hash((name, rep)) % (2**31))
        off = tuple(rng.normal(0, AIM_STD_MM, 2))
        specs[(name, rep)] = build_specimen(
            pat, size_mm=PANEL_MM, thickness_mm=THICK_MM, mesh_spacing_mm=MESH_MM,
            notch_tol_mm=0.15 * MESH_MM, boundary_margin_mm=100.0, impact_offset_mm=off,
            rng=rng, pattern_kwargs=kw, notch_mode="cross")
print(f"시편 {len(specs)}개 생성: {time.time()-t0:.1f}s  (노드 {specs[('control',0)].n_nodes}, 엣지 {specs[('control',0)].n_edges})")

results = {}   # (D, n, pattern) -> dict
last_res = {}
for D in D_LIST_CM:
    a = D / 200.0
    m_proj = 2700.0 * 4/3 * np.pi * a**3
    KE = 0.5 * m_proj * V**2
    contact = mat.shock_impact(V, a, mat.AL6061, mat.AL6061_SOUND_SPEED)
    for n in N_LIST:
        for name in PATTERNS:
            nf, ml, comp, ang, eu, rc = [], [], [], [], [], None
            for rep in range(N_REPS):
                rng = np.random.default_rng(hash((name, rep, D, n)) % (2**31))
                res = run_shockfield(specs[(name, rep)], contact=contact, E_avail_J=ETA*KE,
                                     sigma_bulk=mat.AL6061.sigma_f, Gc_bulk=mat.AL6061.G_IC,
                                     Kt=KT, n_atten=2.5, n_far=n, weibull_shape=M_WEIBULL, rng=rng)
                m = compute_metrics(res, size_threshold_mm=THRESH_MM)
                nf.append(m.n_fragments_above_threshold); ml.append(m.max_fragment_char_length_mm)
                if m.pattern_compliance is not None: comp.append(m.pattern_compliance)
                ang.extend(m.scatter_angles_deg[m.fragment_char_lengths_mm >= THRESH_MM].tolist()); eu.append(res.energy_used_J/KE); rc = res.crush_radius_mm
                if rep == 0: last_res[(D, n, name)] = res
            results[(D, n, name)] = dict(nf=np.mean(nf), ml=np.mean(ml), R=R_of(np.array(ang)),
                                          comp=np.mean(comp) if comp else np.nan, eu=np.mean(eu), rc=rc)
print(f"전체 계산 완료: {time.time()-t0:.1f}s")

import pickle
pickle.dump({k: v for k, v in results.items()}, open(OUT/"orbital_results.pkl", "wb"))

for n in N_LIST:
    print(f"\n=== 원거리 감쇠지수 n_far = {n}  (노치 유효반경 = r_c x Kt^(1/n_far) = r_c x {KT**(1/n):.2f}) ===")
    print(f"{'D(cm)':>6s} {'r_c(cm)':>8s} {'r_notch':>8s} | " + " | ".join(f"{p:^26s}" for p in PATTERNS))
    print(f"{'':>6s} {'':>8s} {'(cm)':>8s} | " + " | ".join(f"{'개수  최대cm  R  준수':^26s}" for _ in PATTERNS))
    for D in D_LIST_CM:
        rc = results[(D, n, 'control')]['rc'] / 10
        row = f"{D:6.1f} {rc:8.1f} {rc*KT**(1/n):8.1f} | "
        cells = []
        for p in PATTERNS:
            r = results[(D, n, p)]
            comp = f"{r['comp']:.2f}" if not np.isnan(r['comp']) else " -- "
            cells.append(f"{r['nf']:4.1f} {r['ml']/10:6.1f} {r['R']:.2f} {comp}")
        print(row + " | ".join(f"{c:^26s}" for c in cells))
print("\n(R은 임계크기 이상 '통제된 파편'만으로 계산 -- 분쇄 코어의 낱알 수백 개는 등방이라 R을 희석시키므로 제외. 개수는 샷당 평균)")
print("\n에너지 사용률(사용한 파괴에너지 / 충돌체 KE) 최댓값:", f"{max(v['eu'] for v in results.values()):.2e}", "  (예산 η=0.05 대비 사실상 0 -> 에너지는 구속조건이 아님)")
pickle.dump(last_res, open(OUT/"orbital_lastres.pkl", "wb"))

# --- 그림: D=3.5 cm, n_far=1.0 에서 5개 패턴의 파괴패턴 / 파편지도 ---
Dsel, nsel = 3.5, 1.0
fig, axes = plt.subplots(2, 5, figsize=(22, 9.4))
for j, name in enumerate(PATTERNS):
    res = last_res[(Dsel, nsel, name)]
    plot_fracture(res, ax=axes[0, j], title=f"{name}", show_notch_design=True)
    plot_fragments_map(res, ax=axes[1, j], title=f"{name} - 파편지도")
    for ax in axes[:, j]:
        ax.set_xticks([-1000, -500, 0, 500, 1000]); ax.tick_params(labelsize=7)
fig.suptitle(f"궤도 조건(10 km/s, Al 구 지름 {Dsel} cm -> 2 m x 2 m Al 패널), 원거리 감쇠지수 n_far={nsel}   [축: mm]", y=0.995)
plt.tight_layout()
plt.savefig(OUT/"orbital_patterns.png", dpi=110)
print("저장:", OUT/"orbital_patterns.png")

import csv
(OUT/"data").mkdir(exist_ok=True)
with open(OUT/"data"/"orbital_scenario_results.csv","w",newline="",encoding="utf-8-sig") as fh:
    w=csv.writer(fh); w.writerow(["projectile_D_cm","n_far","pattern","r_c_cm","r_notch_theory_cm","controlled_fragments_per_shot","max_fragment_mm","R_controlled","pattern_compliance","energy_used_over_KE"])
    for (D,n,name),r in results.items():
        w.writerow([D,n,name,round(r["rc"]/10,2),round(r["rc"]/10*KT**(1/n),2),round(r["nf"],2),round(r["ml"],1),round(r["R"],3) if r["R"]==r["R"] else "",round(r["comp"],3) if r["comp"]==r["comp"] else "",f"{r['eu']:.3e}"])
