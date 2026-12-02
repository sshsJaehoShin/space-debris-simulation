from pathlib import Path
import csv
from docx import Document
from docx.shared import Mm, Pt
out=Path('outputs/2차_시뮬레이션')
doc=Document(out/'보고서_2차_시뮬레이션_S지수_반영.docx')
ps=doc.paragraphs
def write(i,text):
    p=ps[i];p.runs[0].text=text
    for run in p.runs[1:]:run.text=''
write(1,'다트보드형 유도균열선은 충돌점이 바깥 원 안에 있는지에 따라 파괴 양상이 달라질 수 있다. 기존 6회의 충돌점은 모두 패턴 중심으로부터 9.1 cm 이내에 있었다. 이를 보완하기 위해 2 m × 2 m 패널에서 바깥 원(반경 66.7 cm)의 안쪽과 바깥쪽에 각각 24개의 충돌점을 무작위로 뽑았다. 같은 48개 위치를 대조군과 세 설계에 적용하여 모두 192회를 계산하였다.')
write(2,'패널의 각 지점에 충돌할 확률이 같다고 가정하면 바깥 원 안쪽의 면적은 전체의 34.9%, 바깥쪽은 65.1%이다. 따라서 원 안과 원 밖의 시행 결과를 각각 평균한 뒤 두 면적 비율로 가중하였다. 원의 안팎은 모든 설계에서 같은 위치를 비교하기 위한 구분으로 사용하였다.')
write(3,'전체 균열 길이는 온전한 셀의 둘레와 자연 파편의 등가 정사각형 둘레로 추정하였다. 노치 준수도, 판 잔존율, 10 cm 이상 파편의 질량 비율, 파편 개수 점수의 가중치는 차례로 0.35, 0.15, 0.30, 0.20으로 두고 각 시행의 S를 계산하였다.')
by=list(csv.DictReader(open('notch_evaluation/results/position_by_region_summary.csv',encoding='utf-8-sig')))
weighted=list(csv.DictReader(open('notch_evaluation/results/position_weighted_summary.csv',encoding='utf-8-sig')))
def update(cell,v):
    cell.paragraphs[0].runs[0].text=v
table=doc.tables[0]
for c,v in zip(table.rows[0].cells,['유도균열 형태','면적 가중 파편 수\n(개/시행)','원 안\nS','원 밖\nS','면적 가중\nS','개수\n감소율','참고 S¹']):update(c,v)
ctl=float(next(r for r in weighted if r['design']=='control')['n_ge_10cm_mean'])
for i,(token,label) in enumerate([('control','무노치 대조군'),('정사각','정사각격자 8 cm'),('삼각','삼각격자 선간격 12 cm'),('다트','다트보드 6·2')],1):
    w=next(r for r in weighted if r['design'].startswith(token))
    v=[float(next(r for r in by if r['design']==w['design'] and r['region']==z)['s_square_mean']) for z in ['원 안','원 밖']]
    count=float(w['n_ge_10cm_mean'])
    vals=[label,f'{count:.2f}',f'{v[0]:.3f}',f'{v[1]:.3f}',f"{float(w['s_square_mean']):.3f}",'기준' if i==1 else f'{100*(1-count/ctl):.1f}%','0.262' if i==4 else '—']
    for cell,value in zip(table.rows[i].cells,vals):update(cell,value)
write(4,'〈표 3-1〉 충돌 위치에 따른 설계별 결과. ¹다트보드의 원 밖 노치 준수도에 실험의 상대 비율을 적용한 경우.')
p=ps[5];p.clear();p.add_run().add_picture('.review_tmp/replace/position-plot.png',width=Mm(152))
write(6,'〈그래프 2〉 표본 충돌점과 다트보드의 위치별 평균 S (실험값은 표 4 기준)')
write(7,'다트보드형의 평균 S는 모형에서 원 안 0.333, 원 밖 0.364였다. 반면 아크릴 실험에서는 원 안에서 0.63(1회), 원 밖에서 평균 0.42(2회)였다. 모형은 충돌점 주위의 분쇄 영역을 제외한 노치선이 모두 갈라진다고 가정하므로, 원 밖에 맞았을 때 균열이 노치를 덜 따르는 실험 경향을 재현하지 못하였다. 실험에서의 원 밖 대 원 안 노치 준수도 비율(0.115/0.35)을 모형에도 적용하면 다트보드형의 면적 가중 S는 0.353에서 0.262로 낮아졌다. 이는 실험 시편 3장에서 얻은 비율을 옮겨 적용한 참고값이다.')
write(8,'10 cm 이상 파편은 면적 가중 결과 삼각격자에서 시행당 14.25개로 가장 적었으며, 대조군 42.67개보다 66.6% 감소하였다. 정사각격자와 다트보드형의 감소율은 각각 57.9%와 48.1%였다. 따라서 파편 수를 줄이는 목적에는 삼각격자가 가장 유리하였다. 다트보드형의 종합 성능은 충돌 위치에 따른 균열 유도 효과를 추가로 검증할 필요가 있다.')
doc.styles['Normal'].paragraph_format.line_spacing=Pt(15.8)
doc.save(out/'보고서_2차_시뮬레이션_충돌위치_반영.docx')
