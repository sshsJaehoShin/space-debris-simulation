# -*- coding: utf-8 -*-
"""
Kt(노치 응력집중계수) x CRUSH_CONFINEMENT_FACTOR(접촉점 구속강도 배수)
2차원 격자에 대해 패턴별 결과가 얼마나 견고한지 스윕한다.
"""
import numpy as np
import zlib
def hash(x):  # 고정 시드 (재현성)
    return zlib.crc32(repr(x).encode("utf-8"))
from pathlib import Path
from fracsim.mesh import build_specimen
from fracsim.fracture import run_impact
from fracsim.fragments import compute_metrics
from fracsim import material as mat

PATTERNS = ["single_line", "square_grid", "dartboard"]
KT_GRID = [2.0, 4.0, 6.0, 8.0, 12.0, 20.0]
CONF_GRID = [1.5, 3.0, 5.0, 8.0, 15.0]
N_REPS = 4

ke = mat.projectile_KE(0.00088, 130.0)
contact = mat.hertz_impact(0.00088, 130.0, 0.003, mat.PMMA)
E_avail = 0.5 * ke

results = {}  # (pattern, kt, conf) -> dict of means

for kt in KT_GRID:
    for conf in CONF_GRID:
        sigma_crush = mat.PMMA.sigma_f * conf
        for pat in PATTERNS:
            compliances, maxlens, nfrags, crush_rs = [], [], [], []
            for rep in range(N_REPS):
                rng = np.random.default_rng(hash((pat, kt, conf, rep)) % (2**31))
                sp = build_specimen(pat, rng=rng)
                res = run_impact(sp, contact=contact, E_avail_J=E_avail, Kt=kt,
                                  sigma_crush=sigma_crush, rng=rng)
                m = compute_metrics(res)
                compliances.append(m.pattern_compliance if m.pattern_compliance is not None else 0.0)
                maxlens.append(m.max_fragment_char_length_mm)
                nfrags.append(m.n_fragments_above_threshold)
                crush_rs.append(res.crush_radius_mm)
            results[(pat, kt, conf)] = dict(
                compliance=np.mean(compliances), maxlen=np.mean(maxlens),
                nfrag=np.mean(nfrags), crush_r=np.mean(crush_rs),
            )

# --- 표 1: 패턴준수도, Kt별 평균(전 confinement 격자 평균) -> Kt 민감도
print("=== 표1: 패턴준수도 평균 (5개 confinement 값 평균) -- Kt 민감도 ===")
print(f"{'Kt':>6s}", *[f"{p:>14s}" for p in PATTERNS])
for kt in KT_GRID:
    row = [np.mean([results[(p, kt, c)]["compliance"] for c in CONF_GRID]) for p in PATTERNS]
    print(f"{kt:6.1f}", *[f"{v:14.3f}" for v in row])

print()
print("=== 표2: 패턴준수도 평균 (6개 Kt값 평균) -- confinement 민감도 ===")
print(f"{'conf':>6s}", *[f"{p:>14s}" for p in PATTERNS])
for conf in CONF_GRID:
    row = [np.mean([results[(p, kt, conf)]["compliance"] for kt in KT_GRID]) for p in PATTERNS]
    print(f"{conf:6.1f}", *[f"{v:14.3f}" for v in row])

print()
print("=== 표3: 최대파편 특성길이[mm] 평균 (5개 confinement 평균) -- Kt 민감도 ===")
print(f"{'Kt':>6s}", *[f"{p:>14s}" for p in PATTERNS])
for kt in KT_GRID:
    row = [np.mean([results[(p, kt, c)]["maxlen"] for c in CONF_GRID]) for p in PATTERNS]
    print(f"{kt:6.1f}", *[f"{v:14.2f}" for v in row])

print()
print("=== 표4: 즉시분쇄 반경[mm] (패턴무관, confinement별) -- 코어가 얼마나 잠식하는가 ===")
for conf in CONF_GRID:
    r = results[("square_grid", KT_GRID[0], conf)]["crush_r"]
    print(f"conf={conf:5.1f} -> r_c={r:.2f}mm  (참고: square_grid 격자간격=12mm, dartboard 최내곽 링 반경=10mm)")

print()
print("=== 순위 역전 여부: 전체 격자 30개 조합 중 square_grid vs dartboard 패턴준수도 비교 ===")
sg_wins, db_wins, ties = 0, 0, 0
for kt in KT_GRID:
    for conf in CONF_GRID:
        sg = results[("square_grid", kt, conf)]["compliance"]
        db = results[("dartboard", kt, conf)]["compliance"]
        if abs(sg - db) < 0.02:
            ties += 1
        elif sg > db:
            sg_wins += 1
        else:
            db_wins += 1
print(f"square_grid 우세: {sg_wins}/30, dartboard 우세: {db_wins}/30, 동률(오차범위내): {ties}/30")

# --- 히트맵: dartboard - square_grid 패턴준수도 차이 (양수=다트보드 우세) ---
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
try:
    from fracsim.kfont import set_korean_font
    set_korean_font(plt)
except Exception:
    plt.rcParams["axes.unicode_minus"] = False

diff = np.zeros((len(CONF_GRID), len(KT_GRID)))
for i, conf in enumerate(CONF_GRID):
    for j, kt in enumerate(KT_GRID):
        diff[i, j] = results[("dartboard", kt, conf)]["compliance"] - results[("square_grid", kt, conf)]["compliance"]

fig, ax = plt.subplots(figsize=(7, 5))
im = ax.imshow(diff, cmap="RdBu_r", vmin=-0.3, vmax=0.3, aspect="auto", origin="lower")
ax.set_xticks(range(len(KT_GRID))); ax.set_xticklabels(KT_GRID)
ax.set_yticks(range(len(CONF_GRID))); ax.set_yticklabels(CONF_GRID)
ax.set_xlabel("Kt (노치 응력집중계수, 미실측)")
ax.set_ylabel("CRUSH_CONFINEMENT_FACTOR (미실측)")
ax.set_title("패턴준수도 차이: 다트보드 − 정사각격자\n(빨강=다트보드 우세, 파랑=정사각격자 우세)")
for i in range(len(CONF_GRID)):
    for j in range(len(KT_GRID)):
        ax.text(j, i, f"{diff[i,j]:+.2f}", ha="center", va="center", fontsize=9,
                 color="white" if abs(diff[i,j]) > 0.15 else "black")
plt.colorbar(im, ax=ax, label="준수도 차이")
plt.tight_layout()
Path(__file__).resolve().parent.joinpath("outputs").mkdir(parents=True, exist_ok=True)
out_path = str(Path(__file__).resolve().parent / "outputs" / "kt_confinement_sensitivity_heatmap.png")
plt.savefig(out_path, dpi=130)
print(f"저장: {out_path}")
