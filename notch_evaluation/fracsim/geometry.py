# -*- coding: utf-8 -*-
"""
geometry.py
===========
방법서 표3의 노치 패턴 10종을 선분(segment) 목록으로 생성한다.
좌표계는 시편 중심이 원점, 단위는 mm.

각 함수는 [((x1,y1),(x2,y2)), ...] 형태의 선분 리스트를 반환한다.
1차 시험 4종(대조군/패턴9/패턴1/패턴6)은 정확하게 구현했고,
나머지(2,3,5,7,8,10)는 표3의 정성적 기대효과를 재현하는 근사 구현이다
(패턴 8 나선형은 원 방법서에도 "물리적 근거가 약한 탐색적 패턴"으로
명시되어 있으므로 근사로도 목적에 맞다).
"""

from __future__ import annotations
import numpy as np

Segment = tuple[tuple[float, float], tuple[float, float]]


def pattern_control(size_mm: float) -> list[Segment]:
    """대조군: 무패턴."""
    return []


def pattern_single_line(size_mm: float, angle_deg: float = 0.0,
                         offset_mm: float = 0.0) -> list[Segment]:
    """패턴 9: 단일 직선 (표3 -- 대조군 다음으로 시험하는 '선 하나의 효과').
    offset_mm != 0 이면 선을 각도에 수직인 방향으로 평행이동한다 -- 중심을
    지나지 않는 완전 비대칭 노치를 만들 때 쓴다 (한쪽으로 쏠린 파편화 설계)."""
    half = size_mm / 2
    c, s = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
    nx, ny = -s, c
    ox, oy = nx * offset_mm, ny * offset_mm
    p1 = (ox - half * c, oy - half * s)
    p2 = (ox + half * c, oy + half * s)
    return [(p1, p2)]


def pattern_square_grid(size_mm: float, spacing_mm: float) -> list[Segment]:
    """패턴 1: 정사각 격자."""
    half = size_mm / 2
    n = int(np.floor(half / spacing_mm))
    coords = np.arange(-n * spacing_mm, n * spacing_mm + 1e-6, spacing_mm)
    segs = []
    for c in coords:
        segs.append(((c, -half), (c, half)))
        segs.append(((-half, c), (half, c)))
    return segs


def pattern_triangular_grid(size_mm: float, spacing_mm: float) -> list[Segment]:
    """패턴 2: 삼각 격자 (0/60/120도 세 방향 평행선 계열)."""
    half = size_mm / 2
    diag = half * np.sqrt(2) * 1.05  # 회전해도 영역을 덮도록 여유
    n = int(np.ceil(diag / spacing_mm))
    segs = []
    for angle_deg in (0.0, 60.0, 120.0):
        c, s = np.cos(np.radians(angle_deg)), np.sin(np.radians(angle_deg))
        nx, ny = -s, c  # 선 방향에 수직인 벡터 (오프셋 방향)
        for k in range(-n, n + 1):
            ox, oy = nx * k * spacing_mm, ny * k * spacing_mm
            p1 = (ox - c * diag, oy - s * diag)
            p2 = (ox + c * diag, oy + s * diag)
            segs.append((p1, p2))
    return segs


def pattern_radial(size_mm: float, n_spokes: int = 8) -> list[Segment]:
    """패턴 4: 방사형(스포크) -- 중심에서 가장자리로."""
    half = size_mm / 2
    segs = []
    for i in range(n_spokes):
        ang = 2 * np.pi * i / n_spokes
        p2 = (half * np.cos(ang), half * np.sin(ang))
        segs.append(((0.0, 0.0), p2))
    return segs


def _ring_polyline(radius_mm: float, n_seg: int = 48) -> list[Segment]:
    ang = np.linspace(0, 2 * np.pi, n_seg + 1)
    xs, ys = radius_mm * np.cos(ang), radius_mm * np.sin(ang)
    return [((xs[i], ys[i]), (xs[i + 1], ys[i + 1])) for i in range(n_seg)]


def pattern_ring(size_mm: float, n_rings: int = 3) -> list[Segment]:
    """패턴 5: 동심원 -- 반경방향 파편 크기 통제."""
    half = size_mm / 2
    segs = []
    for k in range(1, n_rings + 1):
        r = half * k / (n_rings + 1)
        segs.extend(_ring_polyline(r))
    return segs


def pattern_dartboard(size_mm: float, n_spokes: int = 8, n_rings: int = 3) -> list[Segment]:
    """패턴 6: 방사형+동심원(다트보드형) -- 각도·반경 동시 통제, 최종 목표."""
    return pattern_radial(size_mm, n_spokes) + pattern_ring(size_mm, n_rings)


def pattern_voronoi(size_mm: float, n_seeds: int = 24, seed: int = 0) -> list[Segment]:
    """패턴 7: 보로노이 -- 불규칙하지만 재현 가능한 셀 패턴."""
    from scipy.spatial import Voronoi
    rng = np.random.default_rng(seed)
    half = size_mm / 2
    pad = half * 1.5
    pts = rng.uniform(-pad, pad, size=(n_seeds, 2))
    vor = Voronoi(pts)
    segs = []
    for ridge in vor.ridge_vertices:
        if -1 in ridge:
            continue
        p1, p2 = vor.vertices[ridge[0]], vor.vertices[ridge[1]]
        if max(abs(p1[0]), abs(p1[1]), abs(p2[0]), abs(p2[1])) > half * 1.6:
            continue
        segs.append(((p1[0], p1[1]), (p2[0], p2[1])))
    return segs


def pattern_spiral(size_mm: float, n_turns: float = 2.5, n_seg: int = 200) -> list[Segment]:
    """패턴 8: 나선형 -- 회전방향성 탐색용. 물리적 근거는 약함(표3 명시)."""
    half = size_mm / 2
    theta = np.linspace(0.0, n_turns * 2 * np.pi, n_seg)
    r = half * theta / theta.max()
    xs, ys = r * np.cos(theta), r * np.sin(theta)
    return [((xs[i], ys[i]), (xs[i + 1], ys[i + 1])) for i in range(n_seg - 1)]


def pattern_graded_grid(size_mm: float, inner_spacing_mm: float,
                         outer_spacing_mm: float) -> list[Segment]:
    """패턴 10: 경사형 밀도 격자 -- 중심 조밀, 외곽 성김."""
    half = size_mm / 2
    # 중심으로 갈수록 촘촘해지도록 좌표 간격을 비선형으로 배치
    n = 14
    frac = np.linspace(0, 1, n)
    spacing_at = inner_spacing_mm + (outer_spacing_mm - inner_spacing_mm) * frac
    coords = [0.0]
    c = 0.0
    for sp in spacing_at:
        c += sp
        if c > half:
            break
        coords.append(c)
    coords = np.array(sorted(set(coords) | {-c for c in coords}))
    coords = coords[np.abs(coords) <= half]
    segs = []
    for c in coords:
        segs.append(((c, -half), (c, half)))
        segs.append(((-half, c), (half, c)))
    return segs


def pattern_half_grid(size_mm: float, spacing_mm: float = 10.0,
                       dense_side: str = "right") -> list[Segment]:
    """비대칭 격자 -- 한쪽 절반만 조밀한 정사각격자, 반대쪽은 무노치.
    표3에는 없는 탐색적 패턴: '한쪽으로 쏠린, 적고 큰 파편' 설계를
    시도하기 위해 대칭패턴(격자)의 예측가능성과 비대칭성을 동시에 노린다."""
    half = size_mm / 2
    n = int(np.floor(half / spacing_mm))
    coords = np.arange(-n * spacing_mm, n * spacing_mm + 1e-6, spacing_mm)
    segs = []
    sign = 1.0 if dense_side == "right" else -1.0
    for c in coords:
        if sign * c >= 0:  # 지정한 쪽 절반에서만 세로선을 촘촘히
            segs.append(((c, -half), (c, half)))
    # 가로선은 양쪽에 걸치므로, 지정한 쪽 절반 구간만 잘라서 넣는다
    for c in coords:
        segs.append(((0.0, c), (sign * half, c)))
    return segs


PATTERNS = {
    "control": lambda size_mm, **kw: pattern_control(size_mm),
    "single_line": lambda size_mm, **kw: pattern_single_line(size_mm, **kw),
    "square_grid": lambda size_mm, **kw: pattern_square_grid(size_mm, **kw),
    "triangular_grid": lambda size_mm, **kw: pattern_triangular_grid(size_mm, **kw),
    "radial": lambda size_mm, **kw: pattern_radial(size_mm, **kw),
    "ring": lambda size_mm, **kw: pattern_ring(size_mm, **kw),
    "dartboard": lambda size_mm, **kw: pattern_dartboard(size_mm, **kw),
    "voronoi": lambda size_mm, **kw: pattern_voronoi(size_mm, **kw),
    "spiral": lambda size_mm, **kw: pattern_spiral(size_mm, **kw),
    "graded_grid": lambda size_mm, **kw: pattern_graded_grid(size_mm, **kw),
    "half_grid": lambda size_mm, **kw: pattern_half_grid(size_mm, **kw),
}


# 1차 시험 4종(방법서 4.3절)은 물론, 나머지 6종의 기본 파라미터도 명시한다.
DEFAULT_PARAMS = {
    "control": {},
    "single_line": {"angle_deg": 0.0},
    "square_grid": {"spacing_mm": 12.0},
    "triangular_grid": {"spacing_mm": 12.0},
    "radial": {"n_spokes": 8},
    "ring": {"n_rings": 3},
    "dartboard": {"n_spokes": 8, "n_rings": 3},
    "voronoi": {"n_seeds": 24, "seed": 0},
    "spiral": {"n_turns": 2.5, "n_seg": 200},
    "graded_grid": {"inner_spacing_mm": 6.0, "outer_spacing_mm": 18.0},
}


def build_pattern(name: str, size_mm: float, **kwargs) -> list[Segment]:
    params = dict(DEFAULT_PARAMS.get(name, {}))
    params.update(kwargs)
    return PATTERNS[name](size_mm, **params)
