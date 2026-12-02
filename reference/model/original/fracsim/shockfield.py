# -*- coding: utf-8 -*-
"""
shockfield.py -- 초고속(궤도 조건) 충돌용 '감쇠하는 충격응력장' 파괴 모드.

기존 fracture.run_impact(RFM)는 고정 하중을 판 전체에 나르는 준정적 망 해석이라 저속(130 m/s)
실험에는 맞지만, 수 MN급 충격압의 10 km/s에서는 응력의 거리 감쇠가 빠져 의미가 없다.
여기서는 프로젝트 문서(유도균열 3장)와 같은 감쇠법칙을 직접 쓴다.

    (core_cap_radii: 박판이면 구멍 반경을 이 값 x 충돌체 반지름으로 제한. 구멍 가장자리 응력은 Y로 둔다)
    sigma(r) = P0 * (a / r)^n      (n: 감쇠지수. 3차원 벌크 2~3, 얇은 판 면내파는 ~1 이하로 불확실)

엣지는 sigma(r_mid) >= (그 엣지 강도) 이면 끊어진다. 노치 엣지 강도는 Y/Kt 이므로
    벌크 파괴 반경 r_c     = a (P0/Y)^(1/n)
    노치 파괴 반경 r_notch = r_c * Kt^(1/n)
노치 패턴이 효과를 내는 구간은 r_c < r < r_notch 이다 (n=2.5 -> 2.0배, n=1 -> 6배).
"""
from __future__ import annotations
import numpy as np

from .mesh import Specimen
from .fracture import FractureResult, crush_radius_mm, _pulverize_core
from . import material as mat


def run_shockfield(specimen: Specimen, *, contact: "mat.ImpactContact", E_avail_J: float,
                   sigma_bulk: float, Gc_bulk: float, Kt: float = 6.0,
                   n_atten: float = 2.5, n_far: float | None = None, core_cap_radii: float | None = None,
                   weibull_shape: float = 20.0,
                   rng: np.random.Generator | None = None) -> FractureResult:
    if rng is None:
        rng = np.random.default_rng()
    pts, edges = specimen.points_mm, specimen.edges
    impact = pts[specimen.source_node]
    mid = 0.5 * (pts[edges[:, 0]] + pts[edges[:, 1]])
    r_m = np.linalg.norm(mid - impact, axis=1) * 1e-3
    a = contact.contact_radius_m

    # 두 영역 감쇠: 근거리(충격파, r<=r_c)는 프로젝트 값 n_atten, 원거리(탄성파)는 n_far.
    # 한 지수로 두 영역을 다 설명하면 n이 작을 때 분쇄반경 r_c 자체가 판 전체로 커지는
    # 비물리적 결과가 나오므로 분리한다. r_c에서 sigma=Y로 연속이다.
    if n_far is None:
        n_far = n_atten
    r_c_m = crush_radius_mm(contact, sigma_bulk, n_atten) * 1e-3
    if core_cap_radii is not None:   # 박판 보정: 분쇄 영역(구멍) 반경 상한 = core_cap_radii x 충돌체 반지름
        r_c_m = min(r_c_m, core_cap_radii * a)
    near = contact.contact_pressure_Pa * (a / np.maximum(r_m, a)) ** n_atten
    far = sigma_bulk * (r_c_m / np.maximum(r_m, r_c_m)) ** n_far
    sigma_field = np.where(r_m <= r_c_m, near, far)
    sigma0 = np.where(specimen.is_notch, sigma_bulk / Kt, sigma_bulk)
    noise = rng.weibull(weibull_shape, size=len(sigma0))
    noise /= noise.mean()
    ratio = sigma_field / (sigma0 * noise)

    r_c = r_c_m * 1e3
    pulverized = _pulverize_core(specimen, r_c)

    area = specimen.edge_len_mm * 1e-3 * specimen.thickness_mm * 1e-3
    Gc0 = np.where(specimen.is_notch, Gc_bulk / Kt ** 2, Gc_bulk)
    cost = Gc0 * area

    cand = np.where((ratio >= 1.0) & ~pulverized)[0]
    cand = cand[np.argsort(-ratio[cand])]
    cum = np.cumsum(cost[cand])
    k = int(np.searchsorted(cum, E_avail_J, side="right"))
    chosen = cand[:k]
    energy_used = float(cum[k - 1]) if k > 0 else 0.0

    active = np.ones(specimen.n_edges, dtype=bool)
    active[pulverized] = False
    active[chosen] = False
    return FractureResult(
        specimen=specimen, active_final=active,
        broken_order=[(int(e), bool(specimen.is_notch[e])) for e in chosen],
        pulverized_edges=pulverized, crush_radius_mm=r_c, energy_used_J=energy_used,
        energy_avail_J=E_avail_J, penetrated=bool(contact.contact_pressure_Pa > sigma_bulk),
        n_solve_iters=0,
    )
