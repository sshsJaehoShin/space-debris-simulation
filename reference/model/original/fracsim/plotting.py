# -*- coding: utf-8 -*-
"""
plotting.py
===========
시편별 파괴 패턴(끊어진 결합)과 파편 지도를 시각화한다.
"""

from __future__ import annotations
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection

from .kfont import set_korean_font
set_korean_font(plt)

from .fracture import FractureResult
from .fragments import extract_fragments

# 패턴별 고정 색상 -- 여러 그림에 걸쳐 같은 패턴은 항상 같은 색으로 표시해
# 서로 다른 그림을 나란히 볼 때도 바로 알아보게 한다.
PATTERN_COLORS = {
    "control": "#888880",
    "single_line": "#F2A623",
    "square_grid": "#378ADD",
    "dartboard": "#D4537E",
    "triangular_grid": "#639922",
    "radial": "#7F77DD",
    "ring": "#1D9E75",
    "voronoi": "#D85A30",
    "spiral": "#BA7517",
    "graded_grid": "#993556",
}


def _pattern_color(name: str) -> str:
    return PATTERN_COLORS.get(name, "#888880")


def plot_fracture(result: FractureResult, ax=None, title: str = "",
                   show_notch_design: bool = True):
    specimen = result.specimen
    pts = specimen.points_mm
    edges = specimen.edges

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 6))

    if show_notch_design:
        for (p1, p2) in specimen.notch_segments:
            ax.plot([p1[0], p2[0]], [p1[1], p2[1]], color="#cccccc", lw=0.8, zorder=0)

    active = result.active_final
    intact_segs = [[tuple(pts[a]), tuple(pts[b])] for a, b in edges[active]]
    if intact_segs:
        ax.add_collection(LineCollection(intact_segs, colors="#4477aa", linewidths=0.6, zorder=1))

    broken_mask = ~active & ~result.pulverized_edges
    notch_broken = broken_mask & specimen.is_notch
    bulk_broken = broken_mask & ~specimen.is_notch
    for mask, color, lw, label in [
        (notch_broken, "#d62728", 1.6, "노치를 따라 끊어짐"),
        (bulk_broken, "#ff7f0e", 1.2, "노치 밖에서 끊어짐"),
        (result.pulverized_edges, "#7f7f7f", 1.0, "즉시분쇄 코어"),
    ]:
        segs = [[tuple(pts[a]), tuple(pts[b])] for a, b in edges[mask]]
        if segs:
            ax.add_collection(LineCollection(segs, colors=color, linewidths=lw, zorder=2, label=label))

    impact = pts[specimen.source_node]
    ax.scatter([impact[0]], [impact[1]], marker="*", s=140, color="black", zorder=5, label="충돌점")

    half = specimen.size_mm / 2
    ax.set_xlim(-half * 1.05, half * 1.05)
    ax.set_ylim(-half * 1.05, half * 1.05)
    ax.set_aspect("equal")
    ax.set_title(title or specimen.pattern_name)
    return ax


def plot_fragments_map(result: FractureResult, ax=None, title: str = ""):
    specimen = result.specimen
    fragments, labels = extract_fragments(result)
    pts = specimen.points_mm

    if ax is None:
        fig, ax = plt.subplots(figsize=(6, 6))

    rng = np.random.default_rng(0)
    n_labels = labels.max() + 1
    colors = rng.uniform(0.15, 0.95, size=(n_labels, 3))
    # 클램프에 붙어 있는(비산하지 않은) 본체는 회색으로 통일
    for f in fragments:
        if f.touches_boundary:
            colors[labels[f.node_ids[0]]] = [0.85, 0.85, 0.85]

    ax.scatter(pts[:, 0], pts[:, 1], s=6, c=colors[labels], zorder=1)
    impact = pts[specimen.source_node]
    ax.scatter([impact[0]], [impact[1]], marker="*", s=140, color="black", zorder=5)

    half = specimen.size_mm / 2
    ax.set_xlim(-half * 1.05, half * 1.05)
    ax.set_ylim(-half * 1.05, half * 1.05)
    ax.set_aspect("equal")
    ax.set_title(title or f"{specimen.pattern_name} -- 파편 지도")
    return ax


def plot_metric_bars(summaries: dict, patterns: list[str], fig=None):
    """패턴별 3대 지표(파편개수·최대파편크기·비산각표준편차)를 오차막대와 함께
    한눈에 비교하는 막대그래프 3연. 방법서 5.3절이 정의한 세 지표를 표(숫자)
    대신 그림으로 직접 비교할 수 있게 한다."""
    if fig is None:
        fig, axes = plt.subplots(1, 3, figsize=(15, 4.5))
    else:
        axes = fig.axes

    metrics = [
        ("n_fragments_mean", "n_fragments_std", "파편개수 (>3mm)", "개"),
        ("max_length_mean_mm", "max_length_std_mm", "최대 파편 특성길이", "mm"),
        ("scatter_std_mean_deg", "scatter_std_std_deg", "비산각 표준편차\n(작을수록 방향 집중)", "deg"),
    ]
    x = np.arange(len(patterns))
    colors = [_pattern_color(p) for p in patterns]

    for ax, (mkey, skey, title, unit) in zip(axes, metrics):
        means = [summaries[p][mkey] for p in patterns]
        stds = [summaries[p][skey] for p in patterns]
        ax.bar(x, means, yerr=stds, capsize=4, color=colors, edgecolor="black", linewidth=0.5)
        ax.set_xticks(x)
        ax.set_xticklabels(patterns, rotation=20, ha="right")
        ax.set_ylabel(unit)
        ax.set_title(title)
        ax.grid(axis="y", alpha=0.3)
    fig.suptitle("패턴별 지표 비교 (오차막대 = 반복 시행 표준편차)", y=1.02)
    fig.tight_layout()
    return fig


def plot_scatter_rose(all_angles: dict, patterns: list[str], fig=None):
    """패턴별 비산각을 극좌표 로즈 다이어그램으로 그린다. 충돌점(중심)에서
    파편이 실제로 어느 방위로 튀었는지 보여줘, '표준편차 몇 도'라는 숫자보다
    훨씬 직접적으로 방향 집중/분산 여부를 눈으로 확인할 수 있다."""
    n = len(patterns)
    if fig is None:
        fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 4.6), subplot_kw={"projection": "polar"})
    else:
        axes = fig.axes
    if n == 1:
        axes = [axes]

    n_bins = 16
    bin_edges = np.linspace(-180, 180, n_bins + 1)
    theta = np.radians(0.5 * (bin_edges[:-1] + bin_edges[1:]))
    width = np.radians(360 / n_bins) * 0.95

    for ax, pat in zip(axes, patterns):
        angles = all_angles.get(pat, np.array([]))
        if len(angles) > 0:
            counts, _ = np.histogram(angles, bins=bin_edges)
        else:
            counts = np.zeros(n_bins)
        ax.bar(theta, counts, width=width, color=_pattern_color(pat), edgecolor="black",
               linewidth=0.4, alpha=0.85)
        ax.set_theta_zero_location("E")
        ax.set_theta_direction(1)
        ax.set_title(f"{pat}\n(n={len(angles)}개 파편)", pad=18, fontsize=11)
        ax.set_yticklabels([])
    fig.suptitle("비산 방향 로즈 다이어그램 -- 중심(충돌점) 기준 파편 개수 분포", y=1.05)
    fig.tight_layout()
    return fig


def plot_size_histograms(all_lengths: dict, patterns: list[str], fig=None,
                          size_threshold_mm: float = 3.0):
    """패턴별 파편 특성길이 분포 히스토그램. 방법서 8장 "파편 크기 분포:
    ... 히스토그램으로 시각화"와 같은 형식이라, 나중에 실측 히스토그램과
    나란히 놓고 비교하기 쉽다."""
    n = len(patterns)
    if fig is None:
        fig, axes = plt.subplots(1, n, figsize=(4.2 * n, 4), sharey=True)
    else:
        axes = fig.axes
    if n == 1:
        axes = [axes]

    all_vals = np.concatenate([all_lengths.get(p, np.array([])) for p in patterns])
    max_val = max(all_vals.max(), size_threshold_mm * 2) if len(all_vals) else 10.0
    bins = np.linspace(0, max_val * 1.05, 18)

    for ax, pat in zip(axes, patterns):
        vals = all_lengths.get(pat, np.array([]))
        ax.hist(vals, bins=bins, color=_pattern_color(pat), edgecolor="black", linewidth=0.5)
        ax.axvline(size_threshold_mm, color="red", ls="--", lw=1, label=f"임계크기 {size_threshold_mm}mm")
        ax.set_title(pat)
        ax.set_xlabel("파편 특성길이 [mm]")
        ax.legend(fontsize=8, loc="upper right")
        ax.grid(axis="y", alpha=0.3)
    axes[0].set_ylabel("파편 개수")
    fig.suptitle("패턴별 파편 크기 분포 (전체 반복 시행 합산)", y=1.03)
    fig.tight_layout()
    return fig
