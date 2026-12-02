# -*- coding: utf-8 -*-
import os, subprocess
from pathlib import Path
md = '''---
title: "선택한 노치 설계 3종 시각화"
subtitle: "설계도 · 파편화 단계 · 크기 비교 (파국 영역, 철 구 지름 7 cm, 10 km/s, 2 m × 2 m Al 패널)"
geometry: "landscape, margin=1.2cm"
fontsize: 10pt
header-includes:
  - \\usepackage{float}
  - \\floatplacement{figure}{H}
---

## 1. 설계도

![](outputs/viz1_design_drawings.png){width=100%}

붉은 선이 노치(깊이 2.4–2.5 mm, 판 두께 3 mm)이고 회색 원이 분쇄 코어(반경 308 mm)이다. 80 mm 실험판에는 모든 치수를 1/25로 줄여 적용한다(링 반경은 반폭 40 mm의 비율).

\\newpage

## 2. 파편화 단계

![](outputs/viz2_fragmentation_storyboard.png){width=78%}

준정적 모델이라 시간 해상이 아니라 단계 개념도이다. 접합부 효율 η = 0.8로 셀의 20 %는 온전히 남지 못하고 자연 파쇄 영역(회색)으로 돌아간다. **노치 바깥 영역이 1 m 이상 큰 조각으로 남는 것**이 그림에서 바로 보인다(설계 ①, ③). 방사선이 판 가장자리까지 닿지 않기 때문이다.

\\newpage

## 3. 파편 크기 비교

![](outputs/viz3_size_treemap.png){width=100%}

각 파편을 정사각형(면적 = L²)으로 환산해 2 m 패널 면적에 배치한 개념도이다. 위치는 실제가 아니라 크기 구성만 의미가 있다. 대조군은 10 cm–1 m 파편 42개가 전부이고, 노치 설계는 파편 수가 줄지만 1 m 이상 조각이 생긴다.

![](outputs/viz4_cumulative.png){width=48%}

\\newpage

## 4. 미세 셀 설계 (10 cm급 최소화)

![](outputs/viz5_fine_cell_design.png){width=70%}

![](outputs/viz6_fine_cell_storyboard.png){width=70%}

\\newpage

![](outputs/viz7_cliff_and_eta.png){width=90%}

셀이 10 cm 미만이면 셀 자체가 10 cm급에 들어가지 않는다. 셀이 10 cm를 넘으면 모든 셀이 10 cm급이 되어 파편 수가 폭증한다. 효율을 가장 크게 좌우하는 것은 셀 모양보다 접합부 효율 η이다.

## 5. 읽을 때 주의

- 노치 셀의 위치와 모양은 격자 시뮬레이션 결과이고, 자연 파쇄 조각의 개수와 크기는 자연 분포(N(>L) ∝ L^−1.71)에서 계산한 값이다(위치는 모사하지 않음).
- 이 결과는 파국 가정, 접합부 효율 η = 0.8, 자연 분포 지수에 의존한다. 반복 8회 평균이다.
'''
Path("viz_report.md").write_text(md, encoding="utf-8")
r = subprocess.run(["pandoc", "viz_report.md", "-o", "notch_design_visualization.pdf", "--pdf-engine=xelatex", "-V", "mainfont=Noto Sans CJK KR", "-V", "monofont=Noto Sans Mono CJK KR", "--resource-path=."],
                   capture_output=True, text=True, env={**os.environ, "TEXINPUTS": "./texstub:"})
print(r.returncode, "\n".join(l for l in r.stderr.splitlines() if "Missing" in l or "rror" in l)[:800])
