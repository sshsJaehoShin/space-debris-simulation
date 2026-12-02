# -*- coding: utf-8 -*-
"""
비산각 표준편차(방향)와 2차파편화 강도(개수·최대크기로 대표)가
서로 독립적인 축인지, 아니면 상관관계가 있는지 직접 스윕으로 확인한다.

실험 A: Kt만 바꾸고(=파편화 "강도"를 조절), 조준은 항상 정중앙 고정
        -> 강도가 변할 때 비산각도 같이 변하는가?
실험 B: Kt는 고정하고 조준오차만 키움(=대칭성을 깸)
        -> 강도는 그대로인데 비산각만 변하는가?
"""
import numpy as np
import zlib
def hash(x):  # 고정 시드 (재현성)
    return zlib.crc32(repr(x).encode("utf-8"))
from fracsim.mesh import build_specimen
from fracsim.fracture import run_impact
from fracsim.fragments import compute_metrics
from fracsim import material as mat

ke = mat.projectile_KE(0.00088, 130.0)
contact = mat.hertz_impact(0.00088, 130.0, 0.003, mat.PMMA)
E_avail = 0.5 * ke
N_REPS = 6

def run_batch(pattern, kt, aim_error_mm):
    nfrags, maxlens, sstds, angles_all = [], [], [], []
    for rep in range(N_REPS):
        rng = np.random.default_rng(hash((pattern, kt, aim_error_mm, rep)) % (2**31))
        offset = rng.normal(0, aim_error_mm, size=2) if aim_error_mm > 0 else (0.0, 0.0)
        sp = build_specimen(pattern, impact_offset_mm=tuple(offset), rng=rng)
        res = run_impact(sp, contact=contact, E_avail_J=E_avail, Kt=kt, rng=rng)
        m = compute_metrics(res)
        nfrags.append(m.n_fragments_above_threshold)
        maxlens.append(m.max_fragment_char_length_mm)
        sstds.append(m.scatter_angle_std_deg)
        angles_all.append(m.scatter_angles_deg)
    return (np.mean(nfrags), np.mean(maxlens), np.nanmean(sstds))

print("=== 실험 A: 조준 정중앙 고정, Kt만 스윕 (파편화 '강도'만 변화) ===")
print(f"{'Kt':>6s} {'파편개수':>10s} {'최대파편mm':>12s} {'비산각표준편차deg':>18s}")
for kt in [2, 4, 6, 8, 12, 20]:
    n, l, s = run_batch("square_grid", kt, aim_error_mm=0.0)
    print(f"{kt:6.1f} {n:10.1f} {l:12.2f} {s:18.1f}")

print()
print("=== 실험 B: Kt=6 고정, 조준오차만 스윕 (대칭성만 변화) ===")
print(f"{'조준오차mm':>10s} {'파편개수':>10s} {'최대파편mm':>12s} {'비산각표준편차deg':>18s}")
for aim in [0.0, 1.0, 3.0, 6.0, 10.0, 15.0]:
    n, l, s = run_batch("square_grid", 6.0, aim_error_mm=aim)
    print(f"{aim:10.1f} {n:10.1f} {l:12.2f} {s:18.1f}")

print()
print("=== 실험 C: 상관계수 -- 4패턴 x 여러 Kt 조합 전체에서 (강도지표) vs (비산각) ===")
records = []
for pat in ["single_line", "square_grid", "dartboard"]:
    for kt in [2, 4, 6, 8, 12, 20]:
        n, l, s = run_batch(pat, kt, aim_error_mm=1.5)
        records.append((n, l, s))
records = np.array(records)
corr_n = np.corrcoef(records[:, 0], records[:, 2])[0, 1]
corr_l = np.corrcoef(records[:, 1], records[:, 2])[0, 1]
print(f"파편개수 vs 비산각표준편차: 상관계수 r = {corr_n:+.3f}")
print(f"최대파편크기 vs 비산각표준편차: 상관계수 r = {corr_l:+.3f}")

print()
print("=== 실험 D: 방사형(radial) 패턴의 스포크 개수(=회전대칭 차수)만 스윕 ===")
print("           (노치 밀도는 비슷하게 유지, 오직 '몇 겹 대칭인가'만 바꿈)")
print(f"{'스포크수':>8s} {'파편개수':>10s} {'최대파편mm':>12s} {'비산각표준편차deg':>18s}")
for n_spokes in [1, 2, 3, 4, 6, 8, 12]:
    nfrags, maxlens, sstds = [], [], []
    for rep in range(6):
        rng = np.random.default_rng(hash(("radial", n_spokes, rep)) % (2**31))
        sp = build_specimen("radial", rng=rng, pattern_kwargs={"n_spokes": n_spokes})
        res = run_impact(sp, contact=contact, E_avail_J=E_avail, Kt=6.0, rng=rng)
        m = compute_metrics(res)
        nfrags.append(m.n_fragments_above_threshold)
        maxlens.append(m.max_fragment_char_length_mm)
        sstds.append(m.scatter_angle_std_deg)
    print(f"{n_spokes:8d} {np.mean(nfrags):10.1f} {np.mean(maxlens):12.2f} {np.nanmean(sstds):18.1f}")
