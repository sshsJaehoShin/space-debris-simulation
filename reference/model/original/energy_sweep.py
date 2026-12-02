# -*- coding: utf-8 -*-
"""
energy_sweep.py
================
방법서 7.1절의 "낮은 압력부터 단계적으로 올리며 캘리브레이션" 절차를 위해,
속도(=압력)를 스윕하며 무손상 -> 미관통균열 -> 완전관통 전이가 어디서
일어나는지 시뮬레이터로 미리 예측한다. 실제 캘리브레이션 샷 결과와
이 예측을 대조하면 Kt·에너지효율 η 등 미실측 파라미터를 역산할 수 있다.
"""
import os
from pathlib import Path
import numpy as np
import zlib
def hash(x):  # 고정 시드 (재현성)
    return zlib.crc32(repr(x).encode("utf-8"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fracsim.kfont import set_korean_font
set_korean_font(plt)

OUT_DIR = Path(__file__).resolve().parent / "outputs"

from fracsim.mesh import build_specimen
from fracsim.fracture import run_impact
from fracsim.fragments import compute_metrics
from fracsim import material as mat

CLASS_ORDER = {"무손상": 0, "미관통균열": 1, "완전관통": 2}
CLASS_COLOR = {"무손상": "#2ca02c", "미관통균열": "#ff7f0e", "완전관통": "#d62728"}


def sweep(pattern: str, velocities: np.ndarray, n_reps: int = 3, eta: float = 0.5, Kt: float = 6.0):
    rows = []
    for v in velocities:
        ke = mat.projectile_KE(0.00088, v)
        contact = mat.hertz_impact(0.00088, v, 0.003, mat.PMMA)
        classes = []
        for rep in range(n_reps):
            rng = np.random.default_rng(hash((pattern, v, rep)) % (2**31))
            sp = build_specimen(pattern, rng=rng)
            res = run_impact(sp, contact=contact, E_avail_J=eta * ke, Kt=Kt, rng=rng)
            m = compute_metrics(res)
            classes.append(m.penetration_class)
        rows.append((v, ke, classes))
    return rows


def main():
    velocities = np.concatenate([np.linspace(2, 20, 8), np.linspace(25, 150, 10)])
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))

    for pattern, ax in zip(["control", "square_grid"], axes):
        rows = sweep(pattern, velocities)
        for v, ke, classes in rows:
            for i, c in enumerate(classes):
                ax.scatter(v, CLASS_ORDER[c] + i * 0.06, color=CLASS_COLOR[c], s=40)
        ax.set_yticks([0, 1, 2])
        ax.set_yticklabels(["무손상", "미관통균열", "완전관통"])
        ax.set_xlabel("발사체 속도 [m/s]")
        ax.axvline(130.0, color="black", ls="--", lw=1, label="방법서 목표속도 130 m/s")
        ax.set_title(f"{pattern} -- 속도별 관통분류 전이 예측")
        ax.legend(loc="lower right", fontsize=8)
        ax.grid(alpha=0.3)

    plt.tight_layout()
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    out = str(OUT_DIR / "penetration_transition_sweep.png")
    plt.savefig(out, dpi=130)
    print(f"저장: {out}")

    # 콘솔에도 대략적 전이속도 출력
    for pattern in ["control", "square_grid"]:
        rows = sweep(pattern, velocities, n_reps=5)
        first_full = None
        for v, ke, classes in rows:
            if all(c == "완전관통" for c in classes) and first_full is None:
                first_full = v
        print(f"{pattern}: 5/5 완전관통이 시작되는 근사 속도 ~ {first_full} m/s "
              f"(KE={mat.projectile_KE(0.00088, first_full):.2f} J)" if first_full else
              f"{pattern}: 스윕 범위 내 완전관통 미도달")


if __name__ == "__main__":
    main()
