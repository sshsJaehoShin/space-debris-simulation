# -*- coding: utf-8 -*-
import re, subprocess
from pathlib import Path
import numpy as np, pandas as pd

O = Path("outputs"); D = O / "data"
rd = lambda f: pd.read_csv(D / f, encoding="utf-8-sig")

def table(df, cols=None, hdr=None, fmt=None):
    cols = cols or list(df.columns); hdr = hdr or cols; fmt = fmt or {}
    out = ["| " + " | ".join(hdr) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, r in df.iterrows():
        cells = []
        for c in cols:
            v = r[c]; f = fmt.get(c)
            cells.append(f.format(v) if (f and v == v and v != "") else ("" if v != v else str(v)))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)

base = rd("lab_baseline_summary.csv")
base_t = table(base, ["pattern", "fragments_ge3mm_mean", "fragments_ge3mm_sd", "max_fragment_mm_mean", "max_fragment_mm_sd", "scatter_std_deg_mean", "compliance_mean", "full_penetration_rate"],
               ["패턴", "파편수(≥3mm) 평균", "표준편차", "최대파편 평균(mm)", "표준편차", "비산각 표준편차(°)", "패턴준수도", "완전관통률"],
               {"fragments_ge3mm_mean": "{:.1f}", "fragments_ge3mm_sd": "{:.1f}", "max_fragment_mm_mean": "{:.1f}", "max_fragment_mm_sd": "{:.1f}",
                "scatter_std_deg_mean": "{:.0f}", "compliance_mean": "{:.2f}", "full_penetration_rate": "{:.0%}"})
hg = rd("lab_half_grid_sweep.csv"); co = rd("lab_tradeoff_coefficients.csv").iloc[0]
hg_t = table(hg, ["spacing_mm", "R_concentration", "max_fragment_mm", "fragments_ge3mm", "fragments_gt10mm"], ["간격(mm)", "쏠림도 R", "최대파편(mm)", "파편수(≥3mm)", "10mm 초과 파편수"],
             {"R_concentration": "{:.2f}", "max_fragment_mm": "{:.1f}", "fragments_ge3mm": "{:.1f}", "fragments_gt10mm": "{:.2f}"})
sb = rd("lab_size_bins.csv").merge(rd("lab_size_slopes.csv"), on="design")
sb_t = table(sb, ["design", "3-5mm", "5-8mm", "8-12mm", "12-18mm", "18-25mm", "total", "loglog_slope_3_10mm"], ["설계", "3–5", "5–8", "8–12", "12–18", "18–25", "합계", "멱지수(3–10mm)"],
             {c: "{:.1f}" for c in ["3-5mm", "5-8mm", "8-12mm", "12-18mm", "18-25mm", "total"]} | {"loglog_slope_3_10mm": "{:.2f}"})
wins = rd("lab_sensitivity_dartboard_vs_grid_wins.csv").set_index(rd("lab_sensitivity_dartboard_vs_grid_wins.csv").columns[0]).iloc[:, 0]
sens = rd("lab_sensitivity_Kt_confinement.csv")
kt_tab = sens.groupby(["Kt", "pattern"]).compliance.mean().unstack()[["single_line", "square_grid", "dartboard"]].reset_index()
kt_t = table(kt_tab, ["Kt", "single_line", "square_grid", "dartboard"], ["Kt", "단일선", "정사각격자", "다트보드"], {c: "{:.2f}" for c in ["single_line", "square_grid", "dartboard"]} | {"Kt": "{:.0f}"})
rc = rd("lab_scatter_vs_intensity_corr.csv").iloc[0]
cp = rd("lab_contact_physics.csv").iloc[0]
vel = rd("lab_velocity_sweep.csv")
def trans(pat):
    d = vel[vel.pattern == pat].sort_values("velocity_ms"); f = d[d.full_penetration == 5]
    return f.velocity_ms.min(), d[d.no_damage == 5].velocity_ms.max()
tc_full, tc_nodmg = trans("control")
orb = rd("orbital_scenario_results.csv"); win = rd("orbital_design_window.csv")
def orb_t(n):
    d = orb[(orb.n_far == n) & (orb.projectile_D_cm.isin([2.0, 3.5, 7.0]))]
    rows = []
    for D_, g in d.groupby("projectile_D_cm"):
        g = g.set_index("pattern")
        rows.append(dict(D=f"{D_:g}", rc=f"{g.r_c_cm.iloc[0]:.1f}", rn=f"{g.r_notch_theory_cm.iloc[0]:.0f}", sq=f"{g.loc['square_grid','controlled_fragments_per_shot']:.1f}",
                         db=f"{g.loc['dartboard','controlled_fragments_per_shot']:.1f}", hgf=f"{g.loc['half_grid','controlled_fragments_per_shot']:.1f}",
                         hgR=("" if g.loc['half_grid','R_controlled'] != g.loc['half_grid','R_controlled'] else f"{g.loc['half_grid','R_controlled']:.2f}"),
                         ctl=f"{g.loc['control','controlled_fragments_per_shot']:.1f} / {g.loc['single_line','controlled_fragments_per_shot']:.1f}"))
    return table(pd.DataFrame(rows), ["D", "rc", "rn", "ctl", "sq", "db", "hgf", "hgR"], ["충돌체 지름(cm)", "분쇄반경 r_c(cm)", "노치 도달(cm)", "대조군·단일선", "정사각격자", "다트보드", "좌우비대칭격자", "비대칭 R"])
w_rows = []
for n in [1.0, 1.5, 2.5]:
    g = win[win.n_far == n]; ok = g[g.controlled_fragments_per_shot >= 0.5]
    w_rows.append(dict(n=f"{n:g}", reach=f"{6**(1/n):.2f}", pred=f"{6**(1/n)/np.sqrt(2):.2f}", obs=f"{ok.spacing_over_r_c.max():.2f}"))
w_t = table(pd.DataFrame(w_rows), ["n", "reach", "pred", "obs"], ["원거리 지수 n_far", "노치 도달반경 (r_c 배)", "예측 한계 d/r_c", "관측 최대 d/r_c(파편 ≥0.5개/샷)"])
ver = [l for l in open("/tmp/ver.txt", encoding="utf-8").read().splitlines() if l.startswith("[PASS]") or l.startswith("[FAIL]")]
ver_rows = []
for l in ver:
    m = re.match(r"\[(PASS|FAIL)\] \[(\d+)\] (.*?)(?: -- (.*))?$", l)
    ver_rows.append(dict(n=m.group(2), item=m.group(3), res="통과" if m.group(1) == "PASS" else "실패", det=(m.group(4) or "")))
ver_t = table(pd.DataFrame(ver_rows), ["n", "item", "det", "res"], ["#", "항목", "측정값", "결과"])

md = f'''---
title: "fracsim — 노치 파편화 시뮬레이터"
subtitle: "제원·구성·작동방식 및 실행 결과 요약"
date: "2026-10-12"
geometry: margin=2cm
fontsize: 10pt
header-includes:
  - \\usepackage{{etoolbox}}
  - \\AtBeginEnvironment{{longtable}}{{\\small}}
  - \\usepackage{{float}}
  - \\floatplacement{{figure}}{{H}}
---

# 1. 개요

fracsim은 저에너지 노치 파편화 실험(방법서 개정판 2: 6 mm 강구, 0.88 g, 130 m/s, 7.44 J, 아크릴 노치 시편)을 컴퓨터로 재현하는 파이썬 패키지이다. 시편을 노드–엣지 격자로 나누고, 노치 위의 결합은 응력집중계수 Kt만큼 약하게 두어 **노치 형태 하나만 바꿔가며** 파편 개수·크기·비산 방향·관통 여부·패턴준수도를 비교한다. 방법서 5장이 요구하는 지표를 모두 출력한다.

두 가지 모드가 있다.

- **실험실 모드** (`fracture.py`): Hertz 충돌력으로 하중을 계산하고, 즉시분쇄 코어와 에너지 예산이 있는 망 해석(Random Fuse Model 계열)으로 파괴를 진행시킨다. 130 m/s 실험 조건용이다.
- **궤도 모드** (`shockfield.py`): 10 km/s급 초고속 충돌에서 충격응력이 거리에 따라 감쇠하는 법칙(σ(r)=P0(a/r)^n)을 직접 적용해 파괴 범위를 정한다. 알루미늄 패널 등 실제 위성 구조 조건용이다.

# 2. 제원

## 2.1 시험 조건과 모델 크기

| 항목 | 실험실 모드 | 궤도 모드 (기본 시나리오) |
|---|---|---|
| 충돌체 | 크롬강 구 지름 6 mm, 0.88 g, 130 m/s | Al 구 지름 1–7 cm, 10 km/s |
| 운동에너지 | {cp.KE_J:.2f} J | 지름 2 cm: 약 {0.5*2700*4/3*np.pi*0.01**3*1e8/1e3:.0f} kJ |
| 시편 | PMMA 80×80 mm, 두께 2 mm (1.5–3 가변) | Al 6061 2000×2000 mm, 두께 3 mm |
| 격자 | 노드 약 1,200 · 엣지 약 3,500 (간격 2.5 mm, 지터 18 %) | 노드 약 11,700 · 엣지 약 34,600 (간격 20 mm) |
| 경계 | 가장자리 4 mm 클램프(접지) | 가장자리 100 mm 클램프 |
| 충돌점 | 중심 + 조준오차 N(0, 1.5 mm) | 중심 + 조준오차 N(0, 37.5 mm) |
| 1샷 계산시간 | 약 15–25 ms | 약 0.1–0.3 s |
| 전체 실행 | `export_data.py` 약 1분 | 시나리오 전체 약 10초 |

## 2.2 재료·접촉 상수

| 항목 | PMMA(시편) | Al 6061-T6 | 크롬강(발사체) |
|---|---|---|---|
| 밀도 (kg/m³) | 1180 | 2700 | 7830 |
| 영률 E (GPa) | 3.2 | 69 | 200 |
| 포아송비 | 0.37 | 0.33 | 0.30 |
| 강도 σ_f / Y (MPa) | 70 | 300 | — |
| 파괴인성 K_IC (MPa√m) | 1.2 | 29 | — |
| 임계 에너지해방률 G_IC (J/m²) | 450 | 약 12,200 | — |

Hertz 접촉 결과(실험실 기본 조건): 최대 접촉력 {cp.F_max_N:,.0f} N, 압입량 {cp.delta_max_mm:.2f} mm, 접촉반경 {cp.contact_radius_mm:.2f} mm, 접촉압 {cp.contact_pressure_GPa:.2f} GPa(PMMA 강도의 {cp.pressure_over_PMMA_strength:.0f}배). 궤도 모드는 충격 임피던스 근사 P0=ρ_t c_t v/2를 쓰며 Al, 10 km/s에서 68.8 GPa(Y의 230배)이다.

## 2.3 조절 변수와 미확정 계수

| 변수 | 기본값 | 의미 | 상태 |
|---|---|---|---|
| Kt | 6 | 노치 실효 응력집중계수(단면손실 포함) | **실측 필요** (3점굽힘시험) |
| η | 0.5 | 운동에너지 중 파괴에 쓰이는 비율 | 실측 필요 |
| CRUSH_CONFINEMENT_FACTOR | 5 | 접촉점 구속강도 / 인장강도 | **실측 필요** (저속 램프) |
| Weibull 형상 m | 8 (Al: 20) | 강도 산포 | 가정 |
| n (근거리 감쇠) | 2.5 | 충격파 감쇠지수(프로젝트 문서값) | 문헌 범위 2–3 |
| n_far (원거리 감쇠) | 1.0–2.5 | 탄성파 감쇠지수 | **불확실(최대 변수)** |

## 2.4 노치 패턴 (11종, `geometry.py`)

방법서 표3의 10종(대조군 포함)에 비대칭 탐색용 half_grid를 더했다: control, single_line, square_grid, triangular_grid, radial, ring, dartboard, voronoi, spiral, graded_grid, half_grid. 1차 시험 4종(대조군·단일선·정사각격자·다트보드)은 방법서 4.3절을 그대로 따르고, 나머지는 근사 구현이다. 모든 패턴은 선분 목록으로 정의되어 같은 방식으로 격자에 새겨진다.

# 3. 구성

![데이터 흐름](outputs/fig_architecture.png){{width=100%}}

| 파일 | 역할 |
|---|---|
| `material.py` | 재료 상수, Hertz 접촉, 충격 임피던스 접촉, 노치 강도·에너지 환산 |
| `geometry.py` | 노치 패턴 선분 생성 |
| `mesh.py` | 지터 육방점+Delaunay 격자, 엣지 노치 태깅(거리 기준 / 선분 교차 기준), 클램프·충돌점 지정 |
| `fracture.py` | 실험실 모드: 분쇄 코어 + 망 해석 + 에너지 예산 |
| `shockfield.py` | 궤도 모드: 감쇠 충격응력장 파괴 |
| `fragments.py` | 연결성분 → 파편, 크기·비산각·관통분류·패턴준수도 |
| `montecarlo.py` | 패턴별 n회 반복, 통계 집계 |
| `plotting.py`, `kfont.py` | 그림, 운영체제별 한글 폰트 자동 탐색 |
| `seeding.py` | 고정 시드(같은 코드는 같은 결과) |
| `run_experiment.py` 등 | 4패턴 비교, 속도 스윕, 민감도, 궤도 시나리오, 데이터 추출 |
| `verify.py` | 자동 검증 10항목 |

# 4. 작동 방식

## 4.1 실험실 모드

1. **격자 생성.** 육방 배치 점에 지터를 주고 Delaunay 삼각분할하여 엣지를 만든다. 규칙격자는 격자축 방향으로 균열이 쏠리는 편향이 생기므로 쓰지 않는다.
2. **노치 태깅.** 노치 선분 가까이에 있는 엣지를 노치 엣지로 표시한다. 노치 엣지의 강도는 $\\sigma_{{notch}}=\\sigma_{{bulk}}/K_t$, 파괴에너지는 $G_{{notch}}=G_{{bulk}}/K_t^2$이다. 강도에는 평균 1의 Weibull 산포를 곱한다.
3. **하중 계산.** Hertz 이론으로 최대 접촉력 $F_{{max}}=k_H^{{2/5}}(5mv^2/4)^{{3/5}}$를 구한다.
4. **즉시분쇄 코어.** 접촉압이 구속강도를 넘으면 반경 $r_c=a\\,(P_0/Y)^{{1/n}}$ 안의 결합을 모두 제거한다. 이 영역은 노치와 무관하게 분쇄된다.
5. **망 해석과 파괴 진행.** 코어 바깥 고리에 힘을 분산 주입하고 가장자리를 접지한 뒤 선형망 $K\\phi=f$를 푼다. 내력/강도 비가 1 이상인 엣지를 한꺼번에 끊고(avalanche), 끊을 때마다 $G_c\\times$면적만큼 에너지 예산(η·KE)을 소모하며 다시 푼다. 넘치는 엣지가 없거나 예산이 바닥나면 멈춘다(Grady–Kipp류 에너지 기반 파쇄 원리).
6. **파편 추출.** 남은 결합망의 연결성분이 파편이다. 클램프에 붙어 있는 본체는 비산하지 않은 것으로 보고 제외한다.

## 4.2 궤도 모드

실험실 모드의 망 해석은 하중이 고정된 준정적 계산이라 수 MN급 충격압에서는 거리 감쇠가 빠진다. 궤도 모드는 근거리(r≤r_c)에서 $\\sigma=P_0(a/r)^n$, 원거리에서 $\\sigma=Y(r_c/r)^{{n_{{far}}}}$로 응력장을 주고, 엣지 중점의 $\\sigma(r)$가 그 엣지의 강도 이상이면 끊는다. 따라서

$$r_c=a\\,(P_0/Y)^{{1/n}},\\qquad r_{{notch}}=r_c\\,K_t^{{1/n_{{far}}}}$$

이고 노치 패턴은 $r_c<r<r_{{notch}}$ 구간에서만 파괴 경로를 지정한다. 노치 엣지는 선분과 교차하는 모든 결합을 포함하도록 태깅한다.

## 4.3 출력 지표 (방법서 5장)

| 지표 | 정의 |
|---|---|
| 파편 개수 | 임계크기(실험실 3 mm) 이상 분리 파편 수 |
| 파편 크기 | 성분 면적의 제곱근(특성길이), 최대값·분포·멱지수 |
| 비산각 표준편차 | 충돌점 기준 파편 중심 방위각의 원형 표준편차 |
| 쏠림도 R | 평균결과벡터 길이(0=등방, 1=한 방향 집중) |
| 관통 분류 | 무손상 / 미관통균열 / 완전관통 |
| 패턴준수도 | 2차 파괴에서 끊어진 결합 중 노치 위 비율(분쇄 코어 제외) |

# 5. 검증

`verify.py` 자동 검증 {len(ver)}개 항목 중 {sum(r["res"]=="통과" for r in ver_rows)}개 통과.

{ver_t}

개발 중 실제로 잡은 오류는 (1) 분쇄 코어가 경계 엣지 때문에 바깥과 이어져 있던 문제, (2) 분쇄강도와 노치강도를 같은 값으로 써서 저속에서도 항상 관통이 나오던 문제, (3) 내장 hash()로 시드를 만들어 실행마다 결과가 달라지던 문제(현재는 고정 시드)이다.

# 6. 실행 결과 (실험실 조건, 130 m/s)

모든 수치는 `export_data.py`를 고정 시드로 실행해 얻었다. 이전 대화에서 보여드린 일부 수치와 소수점 이하가 다른 것은 시드를 고정해 반복 횟수를 늘렸기 때문이다.

## 6.1 4패턴 비교 (패턴당 20회)

{base_t}

![파괴 패턴과 파편 지도(대표 1샷)](outputs/fracture_patterns_comparison.png){{width=100%}}

패턴준수도는 대조군 0, 단일선 0.31, 정사각격자 0.83, 다트보드 0.78로 방법서의 가설 구조(선 하나로는 부족, 격자 필요)와 일치한다. 최대 파편은 격자 쪽이 대조군보다 크다. 대조군은 분쇄 코어 낱알만 떨어져 나오고, 격자는 셀 단위로 통째로 떨어지기 때문이다. 노치 설계는 더 작은 파편이 아니라 크기에 상한이 있고 예측 가능한 파편을 만든다. 130 m/s에서는 모든 패턴이 100% 완전관통이었다.

![비산 방향 로즈 다이어그램](outputs/scatter_rose_diagram.png){{width=100%}}

## 6.2 비산각과 파편화 강도의 관계

Kt를 2에서 20까지 바꿔 강도(개수·크기)를 크게 움직여도 비산각 표준편차는 일정한 추세가 없었다. 3패턴 × 6개 Kt(18점)에서 파편 개수와 비산각의 상관은 r={rc.r_count_vs_scatter:+.2f}, 최대파편과 비산각의 상관은 r={rc.r_maxlen_vs_scatter:+.2f}로 사실상 무상관이다. 비산각은 얼마나 부서지는가가 아니라 노치 패턴의 회전대칭 차수가 정하는 것으로 보인다.

## 6.3 Kt × 접촉점 구속계수 민감도

패턴준수도(Kt별, 5개 구속계수 평균):

{kt_t}

정사각격자와 다트보드의 패턴준수도를 30개 (Kt, 구속계수) 조합에서 비교하면 다트보드 우세 {wins.get("dartboard", 0)}, 정사각격자 우세 {wins.get("square_grid", 0)}, 차이 0.02 이내 {wins.get("tie", 0)}이다. 다트보드의 우위는 Kt가 낮을 때(≈2)에 가장 뚜렷하고, Kt≥4에서는 사실상 동률이다. 단일선은 어떤 조건에서도 경쟁하지 못했다.

![Kt × 구속계수 민감도(다트보드 − 정사각격자)](outputs/kt_confinement_sensitivity_heatmap.png){{width=65%}}

## 6.4 비대칭 설계(half_grid): 쏠림도와 최대파편의 교환

한쪽 절반에만 격자를 새긴 비대칭 패턴의 간격을 4–20 mm로 스윕했다(간격당 20회).

{hg_t}

![half_grid 교환 곡선](outputs/fig_tradeoff.png){{width=100%}}

두 값 사이에는 뚜렷한 교환관계가 있다. 최대파편(mm) ≈ {co.linear_intercept:.1f} {co.linear_slope:+.1f}·R (R²={co.linear_R2:.2f}), 즉 쏠림도 R을 0.1 낮출 때마다 최대파편이 약 {abs(co.linear_slope)*0.1:.1f} mm 커진다. 로그–로그 탄력성은 k={co.loglog_elasticity_k:.2f}(R²={co.loglog_R2:.2f})이다. 파레토 전선에 남는 간격은 {co.pareto_spacings_mm} mm이다. 간격 11–14 mm 부근에서 10 mm 초과 파편이 나타나기 시작하지만 반복 20회로도 점 간 요동이 있어, 이 구간은 반복을 늘려 확인해야 한다.

## 6.5 크기구간별 파편 개수

{sb_t}

![크기구간별 파편 개수(샷당 평균)](outputs/fig_sizebins.png){{width=80%}}

누적분포 N(>L)의 3–10 mm 구간 멱지수는 대조군이 가장 가파르고(−2.8, 대부분 잔챙이) 정사각격자가 가장 완만하다(−0.4, 셀 크기 근처에 파편이 몰림). 쏠림이 가장 강했던 half_grid 4 mm는 −3.6으로 대조군보다 가파르다. 쏠리긴 하지만 큰 파편이라는 목표는 달성하지 못한다. 크기를 우선하면 10 mm 부근(−1.3)이 낫다.

## 6.6 속도에 따른 관통 분류 전이

![속도별 관통분류 전이 예측](outputs/penetration_transition_sweep.png){{width=90%}}

대조군은 {tc_nodmg:.1f} m/s까지 무손상, {tc_full:.1f} m/s부터 5/5 완전관통이다. 이 전이 속도는 구속계수(기본 5)로 정해지므로, 실제 저속 캘리브레이션 램프의 전이 속도와 대조해 구속계수를 역산할 수 있다.

# 7. 실행 결과 (궤도 조건, 10 km/s)

Al 6061 2 m × 2 m 패널에 Al 구가 10 km/s로 충돌하는 시나리오이다. 패턴은 실험실 패턴을 25배 확대했고(정사각격자 간격 300 mm, 좌우비대칭격자 150 mm) Kt=6은 같다. 아래는 코어 바깥에서 떨어져 나온 통제 파편의 샷당 개수이다(반복 6회). 노치 도달은 r_c·Kt^(1/n_far)이다.

원거리 지수 n_far = 1.0 (노치 도달반경 6.0 r_c):

{orb_t(1.0)}

원거리 지수 n_far = 2.5 (노치 도달반경 2.05 r_c):

{orb_t(2.5)}

![궤도 조건 패턴별 파괴 양상(지름 3.5 cm, n_far=1)](outputs/orbital_patterns.png){{width=100%}}

노치는 분쇄반경의 $K_t^{{1/n_{{far}}}}$배 안에서만 작동하므로, 격자 간격에는 상한 $d_{{max}}\\approx r_c K_t^{{1/n_{{far}}}}/\\sqrt{{2}}$가 있다. 충돌체 지름 2 cm에서 간격을 스윕한 결과는 예측과 잘 맞는다.

{w_t}

![궤도 조건 정사각격자 설계창](outputs/orbital_design_window.png){{width=75%}}

지름 1 cm 충돌체(n_far=2.5)에서는 어떤 패턴도 파편을 만들지 못했다. 에너지 사용량은 충돌체 운동에너지의 1e-4 미만이라 궤도 조건에서는 에너지가 아니라 응력의 도달 범위가 파편화를 결정한다.

# 8. 한계와 실험 연결

- 망 해석은 스칼라 포텐셜 근사라 2축 응력장을 재현하지 못한다. 순위 비교(어느 패턴이 나은가)는 신뢰할 수 있어도 절대 개수·크기는 자릿수 수준으로 읽어야 한다.
- 미확정 계수 Kt, 구속계수, η, n_far가 결과를 좌우한다. 특히 궤도 모드는 n_far에 따라 같은 패턴이 효과를 내기도, 전혀 내지 못하기도 한다.
- Hertz 이론은 반무한체 가정이라 얇은 판의 배면 굽힘을 무시하고, 압입량/반경(0.46)이 커서 접촉력은 상한 추정이다.
- Al은 연성 금속이라 취성 파괴 가정은 근사이다. 파편 속도(운동에너지 배분)는 계산하지 않는다.
- 비산각 표준편차는 정반대 두 방향 쏠림과 전방위 분산을 구분하지 못하므로, 쏠림은 R과 로즈 다이어그램으로 본다.

**실측으로 계수 확정하기:** Kt는 노치 유무 3점굽힘시험(Kt = P_무노치/P_노치), 구속계수는 저속 램프의 무손상→관통 전이 속도, n_far는 $n_{{far}}=\\ln K_t/\\ln(r_{{reach}}/r_c)$ (r_reach: 실사격 후 노치를 따라 균열이 간 최대 거리, r_c: 크레이터 반경)로 역산한다.

# 9. 재현 방법과 파일

```
python verify.py                    # 자동 검증 10항목
python run_experiment.py --reps 10  # 4패턴 비교 + 그림 4종
python export_data.py               # 아래 CSV 전체 생성
python energy_sweep.py              # 속도 스윕
python sensitivity_kt_confinement.py
python orbital_scenario.py          # 궤도 시나리오
python orbital_design_window.py     # 궤도 설계창
```

출력 데이터(`outputs/data/`, Excel에서 바로 열리는 UTF-8 CSV): lab_baseline_shots, lab_baseline_summary, lab_fragments_raw, lab_sensitivity_Kt_confinement, lab_half_grid_sweep, lab_tradeoff_coefficients, lab_size_bins, lab_size_slopes, lab_velocity_sweep, lab_scatter_vs_intensity, lab_contact_physics, orbital_scenario_results, orbital_design_window.
'''
Path("report.md").write_text(md, encoding="utf-8")
r = subprocess.run(["pandoc", "report.md", "-o", "fracsim_요약보고서.pdf", "--pdf-engine=xelatex", "-V", "mainfont=Noto Sans CJK KR", "-V", "monofont=Noto Sans Mono CJK KR",
                    "--resource-path=."], capture_output=True, text=True)
print(r.returncode, r.stderr[-1500:])
