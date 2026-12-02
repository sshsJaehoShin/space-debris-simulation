# -*- coding: utf-8 -*-
"""
"파편 수는 적고 크기는 크지만, 한쪽으로 쏠리게" 설계 후보 탐색.

기존 single_line(중심 관통, 2겹대칭=양끝 균등)과 달리, 진짜 1겹 대칭(비대칭)
후보 두 가지를 테스트한다:
  (a) radial n_spokes=1: 중심에서 한쪽 가장자리로만 뻗는 반쪽 스포크
  (b) single_line + offset: 중심을 관통하지 않고 한쪽으로 치우친 평행선
      (판을 "큰 조각 하나 + 나머지"로 가르는 절취선 개념)

지표: 표준편차 대신 평균결과벡터 길이 R(0=완전등방, 1=한 방향에 완전집중)과
그 방향 ±60도 안에 들어오는 파편 비율(fraction)로 "한쪽 쏠림"을 직접 잰다.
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
N_REPS = 8


def one_sidedness(angles_deg):
    if len(angles_deg) == 0:
        return np.nan, np.nan, np.nan
    rad = np.radians(angles_deg)
    mx, my = np.mean(np.cos(rad)), np.mean(np.sin(rad))
    R = np.sqrt(mx**2 + my**2)
    dom = np.degrees(np.arctan2(my, mx))
    diff = (angles_deg - dom + 180) % 360 - 180
    frac60 = np.mean(np.abs(diff) <= 60)
    return R, dom, frac60


def run_design(pattern, pattern_kwargs, kt=6.0):
    nfrags, maxlens, all_angles = [], [], []
    for rep in range(N_REPS):
        rng = np.random.default_rng(hash((pattern, str(pattern_kwargs), rep)) % (2**31))
        sp = build_specimen(pattern, rng=rng, pattern_kwargs=pattern_kwargs)
        res = run_impact(sp, contact=contact, E_avail_J=E_avail, Kt=kt, rng=rng)
        m = compute_metrics(res)
        nfrags.append(m.n_fragments_above_threshold)
        maxlens.append(m.max_fragment_char_length_mm)
        all_angles.extend(m.scatter_angles_deg.tolist())
    R, dom, frac60 = one_sidedness(np.array(all_angles))
    return np.mean(nfrags), np.mean(maxlens), R, dom, frac60, len(all_angles)


print(f"{'설계':28s} {'파편개수':>8s} {'최대파편mm':>10s} {'R(쏠림도)':>10s} {'주방향':>8s} {'60도내비율':>10s}")
print("-" * 90)

n, l, R, dom, f60, cnt = run_design("single_line", {"angle_deg": 0.0, "offset_mm": 0.0})
print(f"{'기존 single_line(중심관통)':28s} {n:8.1f} {l:10.2f} {R:10.3f} {dom:8.0f} {f60:10.2f}")

for off in [5.0, 10.0, 15.0, 20.0]:
    n, l, R, dom, f60, cnt = run_design("single_line", {"angle_deg": 0.0, "offset_mm": off})
    print(f"{'단일선 오프셋 ' + str(off) + 'mm':28s} {n:8.1f} {l:10.2f} {R:10.3f} {dom:8.0f} {f60:10.2f}")

n, l, R, dom, f60, cnt = run_design("radial", {"n_spokes": 1})
print(f"{'반쪽 스포크(radial n=1)':28s} {n:8.1f} {l:10.2f} {R:10.3f} {dom:8.0f} {f60:10.2f}")

n, l, R, dom, f60, cnt = run_design("square_grid", {"spacing_mm": 12.0})
print(f"{'(참고) 정사각격자':28s} {n:8.1f} {l:10.2f} {R:10.3f} {dom:8.0f} {f60:10.2f}")

n, l, R, dom, f60, cnt = run_design("control", {})
print(f"{'(참고) 대조군':28s} {n:8.1f} {l:10.2f} {R:10.3f} {dom:8.0f} {f60:10.2f}")

print()
print("=== 오프셋 10mm 단일선을 Kt로 밀어붙이면 '깔끔한 2조각 분리'에 가까워지는가 ===")
print(f"{'Kt':>6s} {'파편개수':>10s} {'최대파편mm':>12s} {'R(쏠림도)':>10s} {'60도내비율':>10s}")
for kt in [6.0, 12.0, 20.0, 30.0, 40.0]:
    n, l, R, dom, f60, cnt = run_design("single_line", {"angle_deg": 0.0, "offset_mm": 10.0}, kt=kt)
    print(f"{kt:6.1f} {n:10.1f} {l:12.2f} {R:10.3f} {f60:10.2f}")

print()
print("=== 좌우 비대칭 격자(half_grid): 오른쪽만 조밀노치, 왼쪽은 무노치 ===")
print(f"{'설계':28s} {'파편개수':>8s} {'최대파편mm':>10s} {'R(쏠림도)':>10s} {'주방향':>8s} {'60도내비율':>10s}")
for spacing in [8.0, 12.0, 16.0]:
    n, l, R, dom, f60, cnt = run_design("half_grid", {"spacing_mm": spacing, "dense_side": "right"})
    print(f"{'half_grid spacing='+str(spacing)+'mm':28s} {n:8.1f} {l:10.2f} {R:10.3f} {dom:8.0f} {f60:10.2f}")
