# -*- coding: utf-8 -*-
"""
fracture.py
===========
격자 파괴 네트워크 해석 (Random Fuse Model 계열, 에너지 예산으로 정지).

물리적 그림
-----------
1. 발사체 충돌력 F_source(Hertz 접촉이론으로 계산)를 시편 중심 노드에
   가한다. 가장자리(클램프)는 접지(phi=0)로 고정한다.
2. 이 하중 하에서 네트워크를 선형망(그래프 라플라시안)으로 풀어 각
   결합(엣지)이 나르는 "내력" e_ij = k_ij (phi_i - phi_j) 를 구한다.
   이는 truss/스프링망으로 이산화한 평판의 국소 변형장에 대한 스칼라
   근사이며, 완전한 2축 응력장을 재현하지는 못한다 (한계 참고).
3. 내력/강도 비율이 1을 넘는 엣지들을 동시에 끊는다("avalanche" 스텝).
   하중을 점진적으로 늘리는 표준 정적(quasistatic) RFM과 달리, 여기서는
   하중이 이미 고정된 채로 주어지므로 여러 결합이 한 번에 임계치를
   넘을 수 있다 -- 실제 저속충격에서도 다발적 균열 개시가 흔하다.
4. 끊을 때마다 그 결합의 파괴에너지(G_c * 면적)만큼 예산(E_avail,
   발사체 운동에너지의 일부)을 소모한다. 예산이 없으면 그 결합은
   끊지 못한다 -- Grady-Kipp류 에너지 기반 파쇄이론과 같은 원리다.
5. 중심 노드가 포함된 성분이 접지 노드를 하나도 포함하지 않게 되면
   그 순간 "완전관통"(발사체가 뚫고 나간 코어가 분리)으로 확정하고
   정지한다. 그렇지 않고 더 이상 끊을 엣지가 없으면 "미관통균열" 또는
   "무손상"으로 정지한다.
"""

from __future__ import annotations
from dataclasses import dataclass, field
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy.sparse.csgraph import connected_components

from .mesh import Specimen
from . import material as mat

# 접촉점 재료는 3축 구속(confined contact) 상태라 단순 인장/굴곡강도보다
# 훨씬 높은 압력을 버틴다(고분자의 압입경도가 인장강도의 수배인 것과 같은
# 원리). 이 배수는 저속 캘리브레이션 램프(방법서 7.1절)에서 무손상/
# 미관통/완전관통이 실제로 바뀌는 속도를 측정해 역산해야 하는 미확정
# 계수다 -- 기본값 5.0은 자릿수 정도만 맞춘 잠정치다.
CRUSH_CONFINEMENT_FACTOR = 5.0


@dataclass
class EdgeState:
    stiffness: np.ndarray     # k_ij [N/m], truss 강성
    threshold: np.ndarray     # t_ij [N], 파괴 임계 내력
    energy_cost: np.ndarray   # e0_ij [J], 이 결합을 끊는 데 드는 에너지
    active: np.ndarray        # bool, 아직 안 끊어졌는지


@dataclass
class FractureResult:
    specimen: Specimen
    active_final: np.ndarray          # (M,) bool, 최종까지 안 끊어진 엣지
    broken_order: list                # RFM 단계에서 끊어진 순서대로 (edge_idx, is_notch)
    pulverized_edges: np.ndarray      # (M,) bool, 즉시분쇄 코어에서 끊어진 엣지(패턴 무관)
    crush_radius_mm: float
    energy_used_J: float
    energy_avail_J: float
    penetrated: bool
    n_solve_iters: int


def crush_radius_mm(contact: "mat.ImpactContact", sigma_target_Pa: float,
                     n_exponent: float = 2.5) -> float:
    """즉시분쇄(shock-pulverization) 반경.

    claude_유도균열_파편화형태설계.md 3장과 동일한 식(r_c/a = (P0/Y)^(1/n))을
    재사용한다 -- 충돌점 바로 근처는 충격압이 재료강도를 압도해 노치 설계와
    무관하게 분쇄되는 영역이며, 이 반경 바깥에서부터 노치 패턴이 실제로
    파괴 경로를 통제하기 시작한다는 것이 그 문서의 핵심 결론이었다.
    n_exponent=2.5는 그 문서가 채택한 값이며, 감쇠지수의 문헌범위(2~3)에
    따라 유효 창 폭이 달라진다는 동일한 한계가 여기에도 적용된다.
    """
    a_mm = contact.contact_radius_m * 1000.0
    ratio = contact.contact_pressure_Pa / sigma_target_Pa
    if ratio <= 1.0:
        return a_mm
    return a_mm * ratio ** (1.0 / n_exponent)


def _pulverize_core(specimen: Specimen, r_c_mm: float) -> np.ndarray:
    """충돌점 중심 r_c_mm 이내에 끝점이 하나라도 있는 엣지를 모두 제거해
    코어를 나머지 구조에서 완전히 분리한다(둘 다 안에 있는 엣지만 지우면
    경계를 가로지르는 엣지가 살아남아 코어가 여전히 바깥과 이어진 채로
    남는 오류가 생긴다)."""
    dist = np.linalg.norm(specimen.points_mm - specimen.points_mm[specimen.source_node], axis=1)
    node_in_core = dist <= r_c_mm
    a_in = node_in_core[specimen.edges[:, 0]]
    b_in = node_in_core[specimen.edges[:, 1]]
    return a_in | b_in


def _annulus_nodes(specimen: Specimen, r_inner_mm: float, r_outer_mm: float) -> np.ndarray:
    """충돌점 중심 [r_inner, r_outer] 고리 안의 노드. r_inner=0이면 접촉점 자체를 포함."""
    dist = np.linalg.norm(specimen.points_mm - specimen.points_mm[specimen.source_node], axis=1)
    sel = (dist >= r_inner_mm) & (dist <= r_outer_mm)
    if not np.any(sel):
        sel = np.zeros(len(dist), dtype=bool)
        sel[specimen.source_node] = True
    return np.where(sel)[0]


def _prepare_edge_state(specimen: Specimen, sigma_bulk: float, sigma_notch: float,
                          Gc_bulk: float, Gc_notch: float, E_modulus: float,
                          weibull_shape: float, rng: np.random.Generator) -> EdgeState:
    L = specimen.edge_len_mm * 1e-3          # m
    t_thick = specimen.thickness_mm * 1e-3   # m
    area = L * t_thick                        # 이 결합이 대표하는 단면적 [m^2]

    sigma0 = np.where(specimen.is_notch, sigma_notch, sigma_bulk)
    Gc0 = np.where(specimen.is_notch, Gc_notch, Gc_bulk)

    # 취성재료의 약한고리(weakest-link) 통계 -- Weibull 분산을 강도에 부여.
    # shape가 클수록(형상모수 m 큼) 산포가 작다 -- 전형적인 취성 세라믹/
    # 유리질 재료는 m~5-15 범위가 흔히 보고된다.
    weibull_noise = rng.weibull(weibull_shape, size=len(sigma0))
    weibull_noise /= np.mean(weibull_noise)  # 평균 1로 정규화 (강도 스케일 유지)
    sigma_eff = sigma0 * weibull_noise

    stiffness = E_modulus * area / np.maximum(L, 1e-6)   # 간이 truss 강성
    threshold = sigma_eff * area                          # 힘 단위 [N]
    energy_cost = Gc0 * area                               # [J]

    return EdgeState(stiffness=stiffness, threshold=threshold,
                      energy_cost=energy_cost, active=np.ones(len(L), dtype=bool))


def _solve_phi(specimen: Specimen, edges_active_idx: np.ndarray, stiffness: np.ndarray,
               node_subset: np.ndarray, boundary_subset: np.ndarray,
               source_nodes: np.ndarray, source_forces: np.ndarray) -> np.ndarray | None:
    """활성 서브네트워크에서 phi를 푼다. node_subset: 이 계산에 포함할 전역 노드 idx.
    반환값은 전역 노드 인덱스 크기의 배열(비활성/미포함 노드는 nan)."""
    n_global = specimen.n_nodes
    phi = np.full(n_global, np.nan)

    local_of = {g: i for i, g in enumerate(node_subset)}
    n_local = len(node_subset)
    free_local_mask = np.zeros(n_local, dtype=bool)
    for i, g in enumerate(node_subset):
        free_local_mask[i] = not boundary_subset[i]

    rows, cols, vals = [], [], []
    for e in edges_active_idx:
        a, b = specimen.edges[e]
        if a not in local_of or b not in local_of:
            continue
        la, lb = local_of[a], local_of[b]
        k = stiffness[e]
        rows += [la, lb, la, lb]
        cols += [la, lb, lb, la]
        vals += [k, k, -k, -k]
    L_full = sp.coo_matrix((vals, (rows, cols)), shape=(n_local, n_local)).tocsr()

    free_idx = np.where(free_local_mask)[0]
    if len(free_idx) == 0:
        return phi
    L_ff = L_full[free_idx][:, free_idx]

    f = np.zeros(n_local)
    for g_node, force_val in zip(source_nodes, source_forces):
        if g_node in local_of:
            f[local_of[g_node]] += force_val
    f_free = f[free_idx]

    # 완전히 고립된(다른 자유노드와 연결이 끊긴) 노드는 특이행렬을 유발하므로
    # 대각에 작은 정칙화를 더해 안정화 (실제로는 그런 노드의 phi는 사실상
    # 의미 없는 절점이므로 결과 해석에는 영향 없음)
    L_ff = L_ff + sp.eye(L_ff.shape[0]) * 1e-9 * (stiffness.mean() if len(stiffness) else 1.0)

    phi_free = spla.spsolve(L_ff.tocsc(), f_free)
    for i_local, val in zip(free_idx, phi_free):
        phi[node_subset[i_local]] = val
    for i_local in range(n_local):
        if not free_local_mask[i_local]:
            phi[node_subset[i_local]] = 0.0
    return phi


def run_impact(specimen: Specimen, *, contact: "mat.ImpactContact", E_avail_J: float,
               E_modulus: float = mat.PMMA.E,
               sigma_bulk: float = mat.PMMA.sigma_f,
               sigma_crush: float | None = None,
               Kt: float = 6.0,
               weibull_shape: float = 8.0,
               crush_exponent_n: float = 2.5,
               max_iters: int = 400,
               rng: np.random.Generator | None = None) -> FractureResult:
    """
    sigma_crush: 접촉점 즉시분쇄 판정에 쓰는 유효강도 [Pa].
        None이면 sigma_bulk*CRUSH_CONFINEMENT_FACTOR를 쓴다.
        접촉점 재료는 3축 구속(confined) 상태라 단순 인장/굴곡강도보다
        훨씬 높은 압력을 버틴다(고분자 압입경도가 인장강도의 수 배인 것과
        같은 이유) -- sigma_bulk를 그대로 쓰면 아주 낮은 속도에서도
        "완전관통"으로 과대판정된다(검증 스윕에서 실제로 확인된 문제).
        CRUSH_CONFINEMENT_FACTOR는 실측(저속 캘리브레이션 램프에서
        무손상/미관통/완전관통이 바뀌는 실제 속도)으로 역산해야 하는
        미확정 계수다.
    """
    if rng is None:
        rng = np.random.default_rng()

    sigma_notch = mat.notch_sigma(sigma_bulk, Kt)
    Gc_bulk = mat.PMMA.G_IC
    Gc_notch = mat.notch_G_c(Gc_bulk, Kt)

    state = _prepare_edge_state(specimen, sigma_bulk, sigma_notch, Gc_bulk, Gc_notch,
                                 E_modulus, weibull_shape, rng)

    if sigma_crush is None:
        sigma_crush = sigma_bulk * CRUSH_CONFINEMENT_FACTOR

    # 1단계: 즉시분쇄 코어 -- 패턴과 무관하게 접촉압이 (구속)강도를 압도하는 영역.
    # ratio<=1 이면 코어가 접촉반경 자체로 축소되고(추가증폭 없음), pulverize는
    # 생략한다 -- 이 경우 "관통"은 자동 확정이 아니라 아래 RFM 해석 결과로
    # 판정된다(약한 노치가 저에너지에서도 갈라질 수 있는지까지 포함해서).
    ratio = contact.contact_pressure_Pa / sigma_crush
    r_c = crush_radius_mm(contact, sigma_crush, crush_exponent_n)
    guaranteed_penetration = ratio > 1.0

    if guaranteed_penetration:
        pulverized = _pulverize_core(specimen, r_c)
        state.active[pulverized] = False
        mesh_spacing_est = np.median(specimen.edge_len_mm)
        load_nodes = _annulus_nodes(specimen, r_c, r_c + 2.0 * mesh_spacing_est)
    else:
        pulverized = np.zeros(specimen.n_edges, dtype=bool)
        load_nodes = _annulus_nodes(specimen, 0.0, r_c)
    load_forces = np.full(len(load_nodes), contact.F_max_N / len(load_nodes))
    track_node = int(load_nodes[0])  # 연결성 추적 기준점(분쇄 후엔 source_node 자체가 고립되므로)

    energy_avail = E_avail_J
    broken_order = []
    penetrated = guaranteed_penetration
    n_iter = 0

    edges = specimen.edges
    n_nodes = specimen.n_nodes

    for n_iter in range(1, max_iters + 1):
        active_idx = np.where(state.active)[0]
        if len(active_idx) == 0:
            break

        # 활성 엣지만으로 그래프 연결성 파악
        rows = np.concatenate([edges[active_idx, 0], edges[active_idx, 1]])
        cols = np.concatenate([edges[active_idx, 1], edges[active_idx, 0]])
        graph = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_nodes, n_nodes))
        n_comp, labels = connected_components(graph, directed=False)

        src_label = labels[track_node]
        comp_nodes = np.where(labels == src_label)[0]
        comp_has_boundary = np.any(specimen.boundary_mask[comp_nodes])

        if not comp_has_boundary:
            penetrated = True
            break

        boundary_subset = specimen.boundary_mask[comp_nodes]
        phi = _solve_phi(specimen, active_idx, state.stiffness, comp_nodes,
                          boundary_subset, load_nodes, load_forces)

        # 이 성분(추적노드가 속한 연결요소)에 속하는 활성 엣지들의 내력 계산
        a_nodes = edges[active_idx, 0]
        b_nodes = edges[active_idx, 1]
        comp_mask = (labels[a_nodes] == src_label) & (labels[b_nodes] == src_label)
        cand_idx = active_idx[comp_mask]
        if len(cand_idx) == 0:
            break

        phi_a = phi[edges[cand_idx, 0]]
        phi_b = phi[edges[cand_idx, 1]]
        force = state.stiffness[cand_idx] * (phi_a - phi_b)
        ratio = np.abs(force) / np.maximum(state.threshold[cand_idx], 1e-30)

        overloaded_mask = ratio >= 1.0
        if not np.any(overloaded_mask):
            break

        over_idx = cand_idx[overloaded_mask]
        over_ratio = ratio[overloaded_mask]
        order = np.argsort(-over_ratio)  # 가장 많이 넘친 것부터

        any_broken = False
        for k in order:
            e = over_idx[k]
            cost = state.energy_cost[e]
            if cost <= energy_avail:
                state.active[e] = False
                energy_avail -= cost
                broken_order.append((int(e), bool(specimen.is_notch[e])))
                any_broken = True
            else:
                # 에너지가 모자라면 이후(더 비싼) 것들도 스킵하고 이번 라운드 종료
                break
        if not any_broken:
            break

    return FractureResult(
        specimen=specimen, active_final=state.active.copy(),
        broken_order=broken_order, pulverized_edges=pulverized, crush_radius_mm=r_c,
        energy_used_J=E_avail_J - energy_avail,
        energy_avail_J=E_avail_J, penetrated=penetrated, n_solve_iters=n_iter,
    )
