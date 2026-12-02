# -*- coding: utf-8 -*-
"""
run_experiment.py
==================
방법서(개정판 2) 4.3절의 1차 시험 4패턴(대조군/단일선/정사각격자/다트보드)을
방법서 6.1절 설계값(6mm/0.88g/130m/s, 7.44J)으로 각 5회씩 시뮬레이션하고
5장 지표(파편개수/크기/비산각/관통판정/패턴준수도)를 비교표로 출력한다.

사용:
    python run_experiment.py                     # 기본 설정
    python run_experiment.py --reps 10 --eta 0.4  # 반복수·효율계수 변경
"""
import argparse
import sys
import os
from pathlib import Path
import numpy as np
import zlib
def hash(x):  # 고정 시드 (재현성)
    return zlib.crc32(repr(x).encode("utf-8"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from fracsim.montecarlo import PatternRunConfig, run_pattern, summarize
from fracsim.plotting import (plot_fracture, plot_fragments_map,
                               plot_metric_bars, plot_scatter_rose, plot_size_histograms)
from fracsim import material as mat
from fracsim.kfont import set_korean_font

set_korean_font(plt)

DEFAULT_OUT_DIR = str(Path(__file__).resolve().parent / "outputs")

PATTERNS_1CHA = ["control", "single_line", "square_grid", "dartboard"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--reps", type=int, default=5, help="패턴당 반복 횟수 (방법서 7.3절 기본 n=5)")
    ap.add_argument("--eta", type=float, default=0.5, help="에너지 효율계수 (요실측 -- 대조군 파일럿으로 보정)")
    ap.add_argument("--kt", type=float, default=6.0, help="노치 응력집중계수 Kt (요실측)")
    ap.add_argument("--out", default=DEFAULT_OUT_DIR, help="출력 디렉토리 (기본: 스크립트 옆의 outputs/ 폴더)")
    args = ap.parse_args()

    ke = mat.projectile_KE(0.00088, 130.0)
    contact = mat.hertz_impact(0.00088, 130.0, 0.003, mat.PMMA)
    print(f"=== 발사체·접촉 물리량 (방법서 6.1절 사양 기준) ===")
    print(f"운동에너지 KE = {ke:.3f} J (방법서 목표 7.44 J)")
    print(f"Hertz 최대접촉력 F_max = {contact.F_max_N:.0f} N")
    print(f"접촉압 = {contact.contact_pressure_Pa/1e9:.2f} GPa "
          f"(PMMA 강도 대비 {contact.contact_pressure_Pa/mat.PMMA.sigma_f:.1f}배 -- "
          f"이 값이 1을 넘으면 접촉점 즉시분쇄/관통이 물리적으로 거의 확정적임)")
    validity = "유효" if contact.small_deformation_ok else "한계(압입량/반경이 커서 상한추정치로 해석)"
    print(f"Hertz 소변형 가정 유효성: {validity}")
    print()

    results = {}
    for pat in PATTERNS_1CHA:
        cfg = PatternRunConfig(pattern=pat, n_reps=args.reps, energy_efficiency=args.eta, Kt=args.kt)
        run = run_pattern(cfg, seed=hash(pat) % (2**31))
        summary = summarize(run)
        results[pat] = (run, summary)

    # --- 비교표 출력 ---
    header = f"{'패턴':14s} {'파편수(>3mm)':>14s} {'최대파편(mm)':>14s} {'비산각표준편차(deg)':>20s} {'패턴준수도':>10s} {'관통분류':>20s}"
    print(header)
    print("-" * len(header))
    for pat in PATTERNS_1CHA:
        run, s = results[pat]
        classes = s["penetration_classes"]
        class_summary = ",".join(sorted(set(classes)))
        compliance_str = f"{s['pattern_compliance_mean']:.2f}" if not np.isnan(s['pattern_compliance_mean']) else "N/A"
        print(f"{pat:14s} {s['n_fragments_mean']:8.1f}±{s['n_fragments_std']:4.1f} "
              f"{s['max_length_mean_mm']:8.2f}±{s['max_length_std_mm']:4.2f} "
              f"{s['scatter_std_mean_deg']:12.1f}±{s['scatter_std_std_deg']:5.1f} "
              f"{compliance_str:>10s} {class_summary:>20s}")

    # --- 대조군 대비 상대값 (방법서 5.3절 "대조군 대비 상대 비교") ---
    print()
    print("=== 대조군 대비 상대 개선율 ===")
    base = results["control"][1]
    for pat in PATTERNS_1CHA[1:]:
        s = results[pat][1]
        d_n = (s["n_fragments_mean"] - base["n_fragments_mean"])
        d_l = (s["max_length_mean_mm"] / base["max_length_mean_mm"] - 1) * 100 if base["max_length_mean_mm"] else float("nan")
        print(f"{pat:14s} 파편개수 변화 {d_n:+.1f}개, 최대파편크기 변화 {d_l:+.1f}%")

    # --- 시각화 저장 (1) 패턴별 대표 1샷의 파괴패턴+파편지도 ---
    fig, axes = plt.subplots(2, 4, figsize=(20, 10))
    for j, pat in enumerate(PATTERNS_1CHA):
        run, _ = results[pat]
        _, res0 = run.shots[0]
        plot_fracture(res0, ax=axes[0, j], title=f"{pat} (파괴패턴)")
        plot_fragments_map(res0, ax=axes[1, j], title=f"{pat} (파편지도)")
    plt.tight_layout()
    os.makedirs(args.out, exist_ok=True)
    out_path = f"{args.out}/fracture_patterns_comparison.png"
    plt.savefig(out_path, dpi=130)
    print(f"\n비교 그림 저장: {out_path}")

    # --- 반복시행 전체에서 원자료(파편길이·비산각) 수집 ---
    all_lengths = {pat: np.concatenate([m.fragment_char_lengths_mm for (m, _) in results[pat][0].shots])
                   if results[pat][0].shots else np.array([]) for pat in PATTERNS_1CHA}
    all_angles = {pat: np.concatenate([m.scatter_angles_deg for (m, _) in results[pat][0].shots])
                  if results[pat][0].shots else np.array([]) for pat in PATTERNS_1CHA}
    summaries_only = {pat: results[pat][1] for pat in PATTERNS_1CHA}

    # --- 시각화 (2) 3대 지표 막대비교 ---
    fig2 = plot_metric_bars(summaries_only, PATTERNS_1CHA)
    path2 = f"{args.out}/metric_bar_comparison.png"
    fig2.savefig(path2, dpi=130, bbox_inches="tight")
    print(f"지표 막대비교 그림 저장: {path2}")

    # --- 시각화 (3) 비산 방향 로즈 다이어그램 ---
    fig3 = plot_scatter_rose(all_angles, PATTERNS_1CHA)
    path3 = f"{args.out}/scatter_rose_diagram.png"
    fig3.savefig(path3, dpi=130, bbox_inches="tight")
    print(f"비산방향 로즈 다이어그램 저장: {path3}")

    # --- 시각화 (4) 파편 크기 분포 히스토그램 ---
    fig4 = plot_size_histograms(all_lengths, PATTERNS_1CHA)
    path4 = f"{args.out}/fragment_size_histograms.png"
    fig4.savefig(path4, dpi=130, bbox_inches="tight")
    print(f"파편크기 히스토그램 저장: {path4}")

    return results


if __name__ == "__main__":
    main()
