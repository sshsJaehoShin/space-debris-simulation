# -*- coding: utf-8 -*-
"""
mesh.py
=======
시편을 불규칙 삼각격자(jittered hex point cloud + Delaunay)로 이산화하고,
각 엣지가 노치 위에 있는지 태깅한다. 결과물(Specimen)이 fracture.py의
파괴해석 입력이 된다.

격자를 완전 규칙격자가 아니라 지터를 준 육방배치+Delaunay로 만드는 이유:
규칙격자는 격자축 방향으로 균열이 인위적으로 편향되는 'mesh bias'를
일으킨다(특히 다트보드형의 방사형 선분처럼 임의 각도를 갖는 노치를
공정하게 대접하려면 메시 자체가 특정 방향을 선호하면 안 된다).
"""

from __future__ import annotations
from dataclasses import dataclass, field
import numpy as np
from scipy.spatial import Delaunay

from . import geometry


def _hex_points(size_mm: float, spacing_mm: float, jitter_frac: float,
                 rng: np.random.Generator) -> np.ndarray:
    half = size_mm / 2
    dy = spacing_mm * np.sqrt(3) / 2
    pts = []
    y = -half
    row = 0
    while y <= half + 1e-9:
        x_off = spacing_mm / 2 if row % 2 else 0.0
        x = -half + x_off
        while x <= half + 1e-9:
            pts.append((x, y))
            x += spacing_mm
        y += dy
        row += 1
    pts = np.array(pts)
    if jitter_frac > 0:
        pts = pts + rng.uniform(-jitter_frac * spacing_mm, jitter_frac * spacing_mm, pts.shape)
    # 도메인 살짝 밖으로 나간 점은 클리핑(경계 삼각형 왜곡 방지용 여유는 유지)
    return pts


def _build_edges(points: np.ndarray, spacing_mm: float,
                  max_len_factor: float = 1.8) -> tuple[np.ndarray, np.ndarray]:
    tri = Delaunay(points)
    edge_set = set()
    for simplex in tri.simplices:
        for i in range(3):
            a, b = simplex[i], simplex[(i + 1) % 3]
            edge_set.add((min(a, b), max(a, b)))
    edges = np.array(sorted(edge_set), dtype=int)
    lengths = np.linalg.norm(points[edges[:, 0]] - points[edges[:, 1]], axis=1)
    mask = lengths <= max_len_factor * spacing_mm
    return edges[mask], lengths[mask]


def _point_segment_dist(p: np.ndarray, a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """p: (M,2) 쿼리점들, a/b: 선분 양끝점(각 1개). 벡터화된 점-선분 거리."""
    ab = b - a
    denom = np.dot(ab, ab)
    if denom < 1e-12:
        return np.linalg.norm(p - a, axis=1)
    t = np.clip(((p - a) @ ab) / denom, 0.0, 1.0)
    proj = a + t[:, None] * ab
    return np.linalg.norm(p - proj, axis=1)


def tag_notch_edges(midpoints: np.ndarray, segments: list, tol_mm: float) -> np.ndarray:
    if not segments:
        return np.zeros(len(midpoints), dtype=bool)
    min_dist = np.full(len(midpoints), np.inf)
    for (p1, p2) in segments:
        a, b = np.array(p1), np.array(p2)
        d = _point_segment_dist(midpoints, a, b)
        min_dist = np.minimum(min_dist, d)
    return min_dist <= tol_mm


def tag_notch_edges_cross(points: np.ndarray, edges: np.ndarray, midpoints: np.ndarray,
                           segments: list, tol_mm: float) -> np.ndarray:
    """노치선을 가로지르는 모든 엣지 + 선 바로 위(tol 이내) 엣지를 노치로 태깅한다.
    거리 기준만 쓰면 선을 비스듬히 가로지르는 엣지 일부가 벌크로 남아 '완전한 절단'이
    되지 않는다(정적 응력장 모델에서는 균열이 그 틈을 알아서 메워주지 못하므로 필요)."""
    flag = tag_notch_edges(midpoints, segments, tol_mm)
    if not segments:
        return flag
    p1, p2 = points[edges[:, 0]], points[edges[:, 1]]

    def orient(a, b, c):
        return (b[..., 0] - a[..., 0]) * (c[..., 1] - a[..., 1]) - (b[..., 1] - a[..., 1]) * (c[..., 0] - a[..., 0])

    for (q1, q2) in segments:
        q1, q2 = np.array(q1, float), np.array(q2, float)
        d1, d2 = orient(q1, q2, p1), orient(q1, q2, p2)
        d3, d4 = orient(p1, p2, q1), orient(p1, p2, q2)
        flag |= (d1 * d2 < 0) & (d3 * d4 < 0)
    return flag


@dataclass
class Specimen:
    pattern_name: str
    size_mm: float
    thickness_mm: float
    points_mm: np.ndarray            # (N,2)
    edges: np.ndarray                # (M,2) int, node index pairs
    edge_len_mm: np.ndarray          # (M,)
    is_notch: np.ndarray             # (M,) bool
    boundary_mask: np.ndarray        # (N,) bool -- 클램핑된(접지) 노드
    source_node: int                 # 발사체 충돌점에 가장 가까운 노드
    notch_segments: list = field(default_factory=list)

    @property
    def n_nodes(self) -> int:
        return len(self.points_mm)

    @property
    def n_edges(self) -> int:
        return len(self.edges)


def build_specimen(pattern_name: str, *, size_mm: float = 80.0,
                    thickness_mm: float = 2.0, mesh_spacing_mm: float = 2.5,
                    jitter_frac: float = 0.18, notch_tol_mm: float = 1.0,
                    boundary_margin_mm: float = 4.0,
                    impact_offset_mm: tuple[float, float] = (0.0, 0.0),
                    rng: np.random.Generator | None = None,
                    pattern_kwargs: dict | None = None,
                    notch_mode: str = "distance") -> Specimen:
    if rng is None:
        rng = np.random.default_rng()
    pattern_kwargs = pattern_kwargs or {}

    points = _hex_points(size_mm, mesh_spacing_mm, jitter_frac, rng)
    edges, lengths = _build_edges(points, mesh_spacing_mm)

    segments = geometry.build_pattern(pattern_name, size_mm, **pattern_kwargs)
    midpoints = 0.5 * (points[edges[:, 0]] + points[edges[:, 1]])
    if notch_mode == "cross":
        is_notch = tag_notch_edges_cross(points, edges, midpoints, segments, notch_tol_mm)
    else:
        is_notch = tag_notch_edges(midpoints, segments, notch_tol_mm)

    half = size_mm / 2
    boundary_mask = (np.abs(points[:, 0]) >= half - boundary_margin_mm) | \
                    (np.abs(points[:, 1]) >= half - boundary_margin_mm)

    target = np.array(impact_offset_mm)
    source_node = int(np.argmin(np.linalg.norm(points - target, axis=1)))
    # 발사체 접촉 지점 근처 노드는 경계(클램프)로 오인되면 안 됨
    boundary_mask[source_node] = False

    return Specimen(
        pattern_name=pattern_name, size_mm=size_mm, thickness_mm=thickness_mm,
        points_mm=points, edges=edges, edge_len_mm=lengths, is_notch=is_notch,
        boundary_mask=boundary_mask, source_node=source_node,
        notch_segments=segments,
    )
