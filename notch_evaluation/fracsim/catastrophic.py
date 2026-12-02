# -*- coding: utf-8 -*-
"""
catastrophic.py -- 파국(Ep >= Q*) 영역: 노치 없는 구조 vs 노치 있는 구조의 파편 개수·크기 비교.

국소 모드(shockfield.py)는 코어 바깥 판이 본체에 붙은 채 남는 '비파국' 손상을 계산한다. 충돌
에너지가 구조 전체를 부술 만큼(Ep = KE/M >= Q*) 크면 노치 없는 구조는 자연 파쇄 분포로 산산이
부서진다. 이 모듈은 프로젝트 문서(유도균열 2~3장)와 같은 가정으로 두 경우를 비교한다.

  자연 파쇄   : N(>L) = (L_max / L)^b,  b = 1.71 (NASA 표준 파쇄모형의 개수 지수), 질량 보존으로 L_max 결정
  노치 구조   : 노치선이 모두 끊어져(파국이면 어디서나 응력 > 노치 강도) 격자가 정한 셀로 분리된다.
                셀은 접합부 효율 eta의 확률로 온전히 남고, 나머지 질량은 자연 파쇄 풀로 되돌아간다.
  분쇄 코어   : 충격압이 정한 코어(국소 모드와 같은 r_c)의 질량은 자연 파쇄 풀로 들어간다.
이 모듈의 결과는 '처방된' 자연 분포와 셀 기하(격자 시뮬레이션)의 결합이므로, 자연 분포 지수 b,
접합부 효율 eta, L_max 규칙이 결과를 좌우한다 (민감도는 export_catastrophic.py에서 점검).
"""
from __future__ import annotations
import numpy as np
import scipy.sparse as sp
from scipy.optimize import brentq
from scipy.sparse.csgraph import connected_components

from .mesh import Specimen
from .fracture import crush_radius_mm, _pulverize_core
from . import material as mat


def _pool_mass(Lmax, b, rho, t, lmin):
    """자연 분포(N(>Lmax)=1, dN ~ b L^(-b-1))의 총 질량. 판 파편: L>=t 이면 rho t L^2, L<t 이면 rho L^3."""
    A = Lmax ** b
    cube_hi = min(t, Lmax)
    m = rho * A * b * (cube_hi ** (3 - b) - lmin ** (3 - b)) / (3 - b)
    if Lmax > t:
        plate = t * (np.log(Lmax / t) if abs(2 - b) < 1e-9 else (Lmax ** (2 - b) - t ** (2 - b)) / (2 - b))
        m += rho * A * b * plate
    return m


def natural_lmax(M_kg, b=1.71, rho=2700.0, t=0.003, lmin=1e-3):
    """질량 M_kg 이 자연 분포로 부서질 때 가장 큰 파편의 크기 L_max [m]."""
    if M_kg <= 0:
        return 0.0
    if _pool_mass(lmin * 1.0001, b, rho, t, lmin) >= M_kg:
        return lmin
    return brentq(lambda L: _pool_mass(L, b, rho, t, lmin) - M_kg, lmin * 1.0001, 200.0)


def natural_count_above(Lmax, L, b=1.71, lmin=1e-3):
    """자연 분포에서 크기 L 이상 파편의 기대 개수 (L < lmin 은 lmin 으로 취급)."""
    if Lmax <= 0 or L > Lmax:
        return 0.0
    return (Lmax / max(L, lmin)) ** b


def run_catastrophic(specimen: Specimen, *, contact, KE_J: float, panel_mass_kg: float,
                     Qstar_J_per_g: float = 40.0, eta_joint: float = 0.8, b: float = 1.71,
                     sigma_bulk: float = mat.AL6061.sigma_f, n_atten: float = 2.5,
                     rho: float = 2700.0, lmin_m: float = 1e-3, cell_min_mm: float = 50.0,
                     rng: np.random.Generator | None = None, record_cell_labels: bool = False) -> dict:
    if rng is None:
        rng = np.random.default_rng()
    Ep = KE_J / (panel_mass_kg * 1000.0)
    t_m = specimen.thickness_mm * 1e-3
    out = dict(Ep_J_per_g=Ep, catastrophic=bool(Ep >= Qstar_J_per_g))

    r_c = crush_radius_mm(contact, sigma_bulk, n_atten)
    pulverized = _pulverize_core(specimen, r_c)
    has_notch = bool(specimen.is_notch.any())
    cells_L, cells_xy = [], []
    retained_labels = np.zeros(specimen.n_nodes, dtype=np.int32) if record_cell_labels else None

    if has_notch:
        active = ~pulverized & ~specimen.is_notch      # 노치선과 코어가 모두 끊어진 뒤의 연결성분 = 셀
        e = specimen.edges[active]
        n = specimen.n_nodes
        g = sp.coo_matrix((np.ones(len(e) * 2), (np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]])), shape=(n, n))
        _, labels = connected_components(g, directed=False)
        area_per_node = specimen.size_mm ** 2 / n
        node_in_core = np.linalg.norm(specimen.points_mm - specimen.points_mm[specimen.source_node], axis=1) <= r_c
        impact = specimen.points_mm[specimen.source_node]
        for c in np.unique(labels):
            ids = np.where(labels == c)[0]
            if node_in_core[ids].all():
                continue
            L = np.sqrt(len(ids) * area_per_node)
            if L >= cell_min_mm and rng.random() < eta_joint:       # 접합부 효율: 온전히 남는 셀
                cells_L.append(L * 1e-3)
                cells_xy.append(specimen.points_mm[ids].mean(axis=0) - impact)
                if record_cell_labels:
                    retained_labels[ids] = len(cells_L)

    cell_mass = sum(L ** 2 * t_m * rho for L in cells_L)
    M_pool = max(panel_mass_kg - cell_mass, 0.0)
    Lmax = natural_lmax(M_pool, b, rho, t_m, lmin_m)
    cells_L = np.array(cells_L)

    def N_ge(Lq):
        return float((cells_L >= Lq).sum()) + natural_count_above(Lmax, Lq, b, lmin_m)

    ang = np.degrees(np.arctan2([c[1] for c in cells_xy], [c[0] for c in cells_xy])) if cells_xy else np.array([])
    R = float(np.hypot(np.mean(np.cos(np.radians(ang))), np.mean(np.sin(np.radians(ang))))) if len(ang) >= 3 else np.nan
    out.update(n_cells=int(len(cells_L)), cell_mass_kg=cell_mass, pool_mass_kg=M_pool, Lmax_nat_cm=Lmax * 100,
               N_ge_1mm=N_ge(1e-3), N_ge_1cm=N_ge(0.01), N_ge_10cm=N_ge(0.10),
               max_fragment_cm=100 * max(Lmax, cells_L.max() if len(cells_L) else 0.0), R_cells=R,
               mass_check_kg=cell_mass + M_pool, cells_L=cells_L, Lmax=Lmax)
    if record_cell_labels:
        out.update(retained_labels=retained_labels, core_radius_mm=r_c)
    return out
