# -*- coding: utf-8 -*-
"""
montecarlo.py
=============
패턴별 n회 반복(방법서 7.3절 "패턴별 n=5 반복 기본") 실행 및 통계 집계.

샷마다 바뀌는 것:
- 메시 지터(시편 개체차 대용)
- 취성강도의 Weibull 산포(재료 산포)
- 조준 오차(발사 오차로 탄착점이 중심에서 수 mm 벗어남, 방법서 4.2절 명시)
"""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np

from .mesh import build_specimen
from .fracture import run_impact
from . import material as mat
from .fragments import compute_metrics, ShotMetrics


@dataclass
class PatternRunConfig:
    pattern: str
    n_reps: int = 5
    size_mm: float = 80.0
    thickness_mm: float = 2.0
    mesh_spacing_mm: float = 2.5
    Kt: float = 6.0
    energy_efficiency: float = 0.5     # 발사체 KE 중 파괴에너지로 쓰이는 비율 (요실측 -- 대조군 파일럿으로 보정 권장)
    aim_error_std_mm: float = 1.5      # 조준오차 표준편차
    projectile_mass_kg: float = 0.00088
    projectile_velocity_ms: float = 130.0
    projectile_radius_m: float = 0.003
    pattern_kwargs: dict | None = None
    size_threshold_mm: float = 3.0
    notch_tol_mm: float = 1.0


@dataclass
class PatternRunResult:
    config: PatternRunConfig
    shots: list          # list of ShotMetrics
    contact: "mat.ImpactContact"
    KE_J: float


def run_pattern(cfg: PatternRunConfig, seed: int = 0) -> PatternRunResult:
    rng = np.random.default_rng(seed)
    ke = mat.projectile_KE(cfg.projectile_mass_kg, cfg.projectile_velocity_ms)
    contact = mat.hertz_impact(cfg.projectile_mass_kg, cfg.projectile_velocity_ms,
                                cfg.projectile_radius_m, mat.PMMA)
    E_avail = cfg.energy_efficiency * ke

    shots = []
    for i in range(cfg.n_reps):
        offset = rng.normal(0, cfg.aim_error_std_mm, size=2)
        specimen = build_specimen(
            cfg.pattern, size_mm=cfg.size_mm, thickness_mm=cfg.thickness_mm,
            mesh_spacing_mm=cfg.mesh_spacing_mm, impact_offset_mm=tuple(offset),
            rng=rng, pattern_kwargs=cfg.pattern_kwargs, notch_tol_mm=cfg.notch_tol_mm,
        )
        result = run_impact(specimen, contact=contact, E_avail_J=E_avail,
                             Kt=cfg.Kt, rng=rng)
        metrics = compute_metrics(result, size_threshold_mm=cfg.size_threshold_mm)
        shots.append((metrics, result))

    return PatternRunResult(config=cfg, shots=shots, contact=contact, KE_J=ke)


def summarize(run: PatternRunResult) -> dict:
    ms = [m for (m, _) in run.shots]
    n_frag = np.array([m.n_fragments_above_threshold for m in ms], dtype=float)
    max_len = np.array([m.max_fragment_char_length_mm for m in ms], dtype=float)
    scatter_std = np.array([m.scatter_angle_std_deg for m in ms], dtype=float)
    compliance = np.array([m.pattern_compliance for m in ms if m.pattern_compliance is not None], dtype=float)
    classes = [m.penetration_class for m in ms]

    def _mean_std(arr):
        arr = arr[~np.isnan(arr)]
        if len(arr) == 0:
            return float("nan"), float("nan")
        return float(np.mean(arr)), float(np.std(arr))

    n_mean, n_std = _mean_std(n_frag)
    l_mean, l_std = _mean_std(max_len)
    s_mean, s_std = _mean_std(scatter_std)
    c_mean, c_std = _mean_std(compliance) if len(compliance) else (float("nan"), float("nan"))

    return dict(
        pattern=run.config.pattern,
        n_fragments_mean=n_mean, n_fragments_std=n_std,
        max_length_mean_mm=l_mean, max_length_std_mm=l_std,
        scatter_std_mean_deg=s_mean, scatter_std_std_deg=s_std,
        pattern_compliance_mean=c_mean, pattern_compliance_std=c_std,
        penetration_classes=classes,
    )
