# 우주쓰레기 충돌에 의한 2차 파편 형성 시뮬레이션

정사각격자형(간격 8 cm), 정삼각격자형(선간격 12 cm), 다트보드형(방사선 6개·동심원 2개)의 결과를 무노치 대조군과 비교하였다. 보고서 부록용 버전은 `report-sim2-v1`이다.

## 보고서 수치와 근거 자료

| 유도균열 형태 | 10 cm 이상 파편 기대 개수¹ | 대조군 대비 변화율¹ | 평균 S² |
|---|---:|---:|---:|
| 다트보드형 | 21.19 | −50.34% | 0.3485 |
| 정삼각격자형 | 14.74 | −65.45% | 0.2379 |
| 정사각격자형 | 18.28 | −57.17% | 0.2369 |

¹ **최종 세 설계의 파편 개수 비교.** 효율 계수 η = 0.8인 원 모형의 설계별 결과를 사용하였다. 대조군의 기대 개수는 42.67개이다. 변화율은 원자료에 기록된 값을 사용하였다. [원자료 CSV](reference/data/cat_G_efficiency_fine_cells.csv) · [편집 가능한 엑셀 그래프](outputs/2차_시뮬레이션/최종_세_형태_파편_변화율.xlsx) · [보고서용 그림](outputs/2차_시뮬레이션/최종_세_형태_10cm_이상_파편_변화율.png)

² **충돌 위치를 바꾼 별도 시행의 S 비교.** 2 m × 2 m 판에서 다트보드 바깥 원의 안과 밖에 각각 24개 목표 좌표를 설정하고 네 설계에 공통으로 적용하였다. 192회 중 유도균열 설계는 144회, 대조군은 48회이다. 각 시행의 S = x₁^0.35 × x₂^0.15 × x₃^0.30 × x₄^0.20을 구한 뒤 설계별 48회를 같은 비중으로 평균하였다. x₁의 전체 균열 길이는 자연 파편의 등가 정사각형 둘레로 추정하였다. [시행별 좌표와 결과](notch_evaluation/results/position_shots.csv) · [S 계산표와 그래프](outputs/2차_시뮬레이션/균열형태별_S지표_비교와_계산.xlsx)

원 안과 밖의 실제 면적 비율(π/9, 1−π/9)을 적용한 결과도 보관하였다. 이 경우 다트보드형 평균 S는 0.3532이다. 위 표의 0.3485는 원 안과 밖의 시행 수를 동일하게 둔 값이다. [구역별 평균](notch_evaluation/results/position_by_region_summary.csv) · [면적 가중 결과](notch_evaluation/results/position_weighted_summary.csv)

## 자료 구성

| 경로 | 내용 |
|---|---|
| [notch_evaluation](notch_evaluation) | 최종 평가 실행 코드, 모형 모듈, 아크릴판·궤도 모형·충돌 위치별 결과 CSV. [조건과 변수 정의](notch_evaluation/읽어보기.md) |
| [reference/model](reference/model) | 원 시뮬레이터 소스와 별도로 배포된 최종 소스 묶음 `fracsim_final.zip` |
| [reference/data](reference/data) | 원 모형의 설계 탐색, 재료·충돌 조건, 민감도, 파편 크기별 결과 CSV |
| [reference/documents](reference/documents) · [reference/workbooks](reference/workbooks) | 원 해설서, 요약보고서, 설계 그림 및 기존 결과표. 내용이 다른 판본은 원래 파일명으로 보관 |
| [outputs/2차_시뮬레이션](outputs/2차_시뮬레이션) | 연구 결과 문단의 DOCX 판본, 분석 엑셀, 최종 그림. 보고서의 최종 두 수치는 위 표의 링크에서 확인 |
| [reference/report_builders](reference/report_builders) | 엑셀·문서·그림 작성 당시의 보조 스크립트. 원 작업 환경의 임시 경로와 글꼴, 문서 작성 도구 설정이 포함됨 |

## 재현 방법

저장소 최상위에서 Python 3.12를 사용한다. 가상 환경에서 다음 명령을 실행하면 보관된 원자료를 유지하면서 `reproduced/`에 새 CSV를 생성한다.

```sh
python -m pip install -r notch_evaluation/requirements.txt
python notch_evaluation/run_report.py position --orbital-reps 24 --out reproduced/position
python notch_evaluation/run_report.py both --out reproduced/lab_orbital
python notch_evaluation/run_report.py orbital-local --out reproduced/local
python notch_evaluation/run_report.py lab --lab-mesh-mm 1.25 --out reproduced/mesh_1p25
```

충돌 위치별 분석의 대표값은 `position_shots.csv`의 `s_square` 열을 설계별로 평균하여 확인한다. 무노치 대조군의 x₁은 정의상 0이므로 S도 0이다. 파편 개수의 변화율은 원자료 `cat_G_efficiency_fine_cells.csv`에서 `eta = 0.8`인 행의 `N_ge_10cm_vs_ctl_pct` 열을 읽는다.

## 보고서 부록에 넣을 문단

2차 시뮬레이션에 사용한 계산 코드, 설계별 원자료, 충돌 위치별 시행 결과 및 그래프를 Git 보충자료 「우주쓰레기 충돌에 의한 2차 파편 형성 시뮬레이션」(버전 `report-sim2-v1`)에 수록하였다. 10 cm 이상 파편 개수의 변화율은 효율 계수 η = 0.8인 조건에서 무노치 대조군을 기준으로 산출하였다. 종합 평가지수 S는 세 유도균열 형태에 대하여 바깥 원 안과 밖에서 각각 24회씩 계산한 뒤 형태별로 평균하였다. 각 시행의 충돌 좌표와 네 세부 지표를 함께 제시하여 표와 그래프의 값을 확인할 수 있도록 하였다.
