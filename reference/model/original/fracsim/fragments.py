# -*- coding: utf-8 -*-
"""
fragments.py
============
파괴 해석 결과(FractureResult)를 방법서 5장의 지표로 변환한다.

- 파편 크기 지표 (5.3): 파편별 면적 -> 특성길이(sqrt(area))
- 파편 개수 지표 (5.3): 임계크기 이상 파편 개수
- 비산 방향 지표 (5.3): 충돌점 기준 각 파편 중심 방향 -> 비산각 표준편차
- 관통 판정 (5.1): 무손상 / 미관통균열 / 완전관통
- 패턴 준수도 (5.3): 끊어진 결합 중 노치 위에 있던 비율
  (단, 즉시분쇄 코어에서 끊긴 결합은 패턴과 무관하게 파괴되므로 제외)
"""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np
import scipy.sparse as sp
from scipy.sparse.csgraph import connected_components

from .fracture import FractureResult


@dataclass
class Fragment:
    node_ids: np.ndarray
    area_mm2: float
    char_length_mm: float     # sqrt(area), 방법서 5.3의 "특성 길이" 근사
    centroid_mm: np.ndarray
    scatter_angle_deg: float  # 충돌점 기준 방위각
    distance_from_impact_mm: float
    touches_boundary: bool


@dataclass
class ShotMetrics:
    penetration_class: str    # "무손상" | "미관통균열" | "완전관통"
    n_fragments: int
    n_fragments_above_threshold: int
    fragment_char_lengths_mm: np.ndarray
    max_fragment_char_length_mm: float
    scatter_angles_deg: np.ndarray
    scatter_angle_std_deg: float
    pattern_compliance: float | None   # None이면 노치가 없어 정의 불가(대조군)
    crack_total_length_mm: float
    n_broken_total: int
    n_pulverized: int


def _node_area_weight(specimen, node_ids: np.ndarray) -> float:
    """노드 집합의 대표면적 -- 각 노드에 인접한 엣지 평균길이의 제곱으로 근사.
    (엄밀한 보로노이 셀 면적 대신 쓰는 저렴한 근사치)"""
    # 시편 전체의 평균 노드밀도로 단순화: 노드 1개당 면적 = size^2 / n_nodes
    total_area = specimen.size_mm ** 2
    return total_area / specimen.n_nodes * len(node_ids)


def extract_fragments(result: FractureResult, size_threshold_mm: float = 3.0) -> tuple[list[Fragment], np.ndarray]:
    specimen = result.specimen
    active = result.active_final
    n_nodes = specimen.n_nodes
    edges = specimen.edges

    active_idx = np.where(active)[0]
    rows = np.concatenate([edges[active_idx, 0], edges[active_idx, 1]])
    cols = np.concatenate([edges[active_idx, 1], edges[active_idx, 0]])
    graph = sp.coo_matrix((np.ones(len(rows)), (rows, cols)), shape=(n_nodes, n_nodes))
    n_comp, labels = connected_components(graph, directed=False)

    impact_xy = specimen.points_mm[specimen.source_node]
    fragments = []
    for c in range(n_comp):
        node_ids = np.where(labels == c)[0]
        area = _node_area_weight(specimen, node_ids)
        centroid = specimen.points_mm[node_ids].mean(axis=0)
        rel = centroid - impact_xy
        dist = float(np.linalg.norm(rel))
        angle = float(np.degrees(np.arctan2(rel[1], rel[0]))) if dist > 1e-6 else 0.0
        touches_boundary = bool(np.any(specimen.boundary_mask[node_ids]))
        fragments.append(Fragment(
            node_ids=node_ids, area_mm2=area, char_length_mm=float(np.sqrt(area)),
            centroid_mm=centroid, scatter_angle_deg=angle,
            distance_from_impact_mm=dist, touches_boundary=touches_boundary,
        ))
    return fragments, labels


def classify_penetration(result: FractureResult, fragments: list[Fragment]) -> str:
    if result.penetrated:
        return "완전관통"
    n_broken = result.pulverized_edges.sum() + len(result.broken_order)
    if n_broken == 0:
        return "무손상"
    return "미관통균열"


def compute_metrics(result: FractureResult, size_threshold_mm: float = 3.0) -> ShotMetrics:
    fragments, labels = extract_fragments(result, size_threshold_mm)
    specimen = result.specimen

    penetration = classify_penetration(result, fragments)

    # 본체(가장자리에 붙어 있는 최대 조각)를 뺀 "떨어져 나온" 파편만 집계.
    # 본체는 여전히 클램프에 붙어 있으므로 "비산"한 것이 아니다.
    detached = [f for f in fragments if not f.touches_boundary]
    if not detached:
        detached = fragments  # 대조군처럼 아무것도 안 끊긴 경우 대비

    char_lengths = np.array([f.char_length_mm for f in detached])
    above = char_lengths >= size_threshold_mm
    angles = np.array([f.scatter_angle_deg for f in detached if True])

    # 비산각 표준편차는 원형통계(circular statistics)로 -- 각도는 -180~180
    # 랩어라운드가 있으므로 단순 std를 쓰면 안 된다.
    if len(angles) >= 2:
        rad = np.radians(angles)
        R = np.sqrt(np.mean(np.cos(rad)) ** 2 + np.mean(np.sin(rad)) ** 2)
        circ_std = float(np.degrees(np.sqrt(max(-2 * np.log(max(R, 1e-9)), 0.0))))
    else:
        circ_std = float("nan")

    is_notch_broken = [nb for (_, nb) in result.broken_order]
    if len(is_notch_broken) > 0:
        pattern_compliance = float(np.mean(is_notch_broken))
    else:
        pattern_compliance = None

    crack_len = float(specimen.edge_len_mm[~result.active_final].sum())

    return ShotMetrics(
        penetration_class=penetration,
        n_fragments=len(detached),
        n_fragments_above_threshold=int(above.sum()),
        fragment_char_lengths_mm=char_lengths,
        max_fragment_char_length_mm=float(char_lengths.max()) if len(char_lengths) else 0.0,
        scatter_angles_deg=angles,
        scatter_angle_std_deg=circ_std,
        pattern_compliance=pattern_compliance,
        crack_total_length_mm=crack_len,
        n_broken_total=int((~result.active_final).sum()),
        n_pulverized=int(result.pulverized_edges.sum()),
    )
