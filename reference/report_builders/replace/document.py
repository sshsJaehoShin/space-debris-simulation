from pathlib import Path
from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH as Align
from docx.enum.table import WD_TABLE_ALIGNMENT, WD_CELL_VERTICAL_ALIGNMENT
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Mm, Pt, RGBColor

doc=Document()
sec=doc.sections[0]
sec.page_width=Mm(210);sec.page_height=Mm(297)
sec.left_margin=sec.right_margin=Mm(23);sec.top_margin=Mm(23);sec.bottom_margin=Mm(21)
normal=doc.styles['Normal']
def font(obj,name,size):
    obj.font.name=name;obj.font.size=Pt(size)
    obj._element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'),name)
font(normal,'함초롬바탕',10.5)
normal.paragraph_format.line_spacing=Pt(17);normal.paragraph_format.space_after=Pt(5)
def para(t):
    p=doc.add_paragraph(t);p.alignment=Align.JUSTIFY;p.paragraph_format.first_line_indent=Mm(3.6);return p
def cap(t):
    p=doc.add_paragraph();p.alignment=Align.CENTER;p.paragraph_format.space_after=Pt(7)
    r=p.add_run(t);font(r,'맑은 고딕',9);return p
p=doc.add_paragraph();r=p.add_run('2. 2차 시뮬레이션의 결과');font(r,'함초롬바탕',14);r.bold=True;p.paragraph_format.space_after=Pt(10)
para('1차 시뮬레이션에서 10 cm급 충돌체가 2차 파편 형성에 크게 기여한 결과를 바탕으로, 유도균열선의 형태에 따라 충돌 후 생성되는 10 cm 이상 파편의 수를 비교하였다. 2 m × 2 m 알루미늄 판이 완전히 파괴되는 조건에서 접합부 효율을 0.8로 두고, 무노치 대조군과 세 가지 유도균열 구조를 각각 6회씩 시뮬레이션하였다.')
para('판 잔존율 x₂는 실험에서 분리된 영역 전체를 측정한 방식에 맞추어, 가장 큰 조각의 면적을 충돌 전 판 면적으로 나누어 구하였다. x₃은 전체 질량 중 10 cm 이상 파편에 남은 질량의 비율이다. x₄는 각 시행의 10 cm 이상 파편 수 N과 대조군 평균 N₀을 이용하여 1/(1 + N/N₀)으로 계산하였다.')
para('노치 준수도 x₁은 노치를 따른 균열 길이를 전체 균열 길이로 나누어 추정하였다. 분쇄 중심부 밖의 노치선은 모두 갈라진 것으로 보았다. 온전히 분리된 조각의 둘레는 격자에서 측정하고, 자연 파편은 질량이 같은 정사각형 판 조각으로 환산하여 둘레를 추정하였다. 전체 조각의 둘레 합에서 원래 판의 외곽 길이를 빼고 2로 나누어 같은 균열이 두 번 집계되는 것을 보정하였다.')
headers=['유도균열 형태','10 cm 이상 파편 수\n(개/시행)','준수도\nx₁','잔존율\nx₂','질량비\nx₃','개수 점수\nx₄','종합 S\n(추정)']
import csv
records=list(csv.DictReader(open('notch_evaluation/results/orbital_summary.csv',encoding='utf-8-sig')))
rows=[headers]
for label,item in zip(['무노치 대조군','정사각격자 8 cm','삼각격자 선간격 12 cm','다트보드 6·2'],records):
    rows.append([label,f"{float(item['n_ge_10cm_mean']):.2f} ± {float(item['n_ge_10cm_std']):.2f}"]+[f"{float(item[k+'_mean']):.3f}" for k in ('x1_square','x2_retained','x3','x4','s_square')])
t=doc.add_table(rows=0,cols=7);t.autofit=False;t.alignment=WD_TABLE_ALIGNMENT.CENTER
widths=[39,36,17,16,17,20,19]
for col,w in zip(t.columns,widths):col.width=Mm(w)
b=OxmlElement('w:tblBorders')
for edge in ['top','bottom','insideH']:
    e=OxmlElement('w:'+edge);e.set(qn('w:val'),'single');e.set(qn('w:sz'),'5');e.set(qn('w:color'),'8898A2' if edge!='insideH' else 'D4DCE0');b.append(e)
t._tbl.tblPr.append(b)
for i,vals in enumerate(rows):
    for j,(cell,val) in enumerate(zip(t.add_row().cells,vals)):
        cell.width=Mm(widths[j]);cell.vertical_alignment=WD_CELL_VERTICAL_ALIGNMENT.CENTER
        p=cell.paragraphs[0];p.alignment=Align.CENTER if j or not i else Align.LEFT
        p.paragraph_format.space_after=Pt(2);p.paragraph_format.space_before=Pt(2);p.paragraph_format.line_spacing=1.05
        r=p.add_run(val);font(r,'맑은 고딕',8.7);r.bold=i==0
        if i==0:
            e=OxmlElement('w:shd');e.set(qn('w:fill'),'E5EBEF');cell._tc.get_or_add_tcPr().append(e)
cap('〈표 3-1〉 유도균열 형태별 파편화 결과 (파편 수는 평균 ± 표본 표준편차)')
p=doc.add_paragraph();p.alignment=Align.CENTER;p.paragraph_format.space_after=Pt(0);p.paragraph_format.line_spacing=1
p.add_run().add_picture('.review_tmp/replace/plot.png',width=Mm(161))
cap('〈그래프 2〉 유도균열 형태별 10 cm 이상 파편 수와 추정 S (오차 막대는 표본 표준편차)')
para('실험과 같은 가중치(순서대로 0.35, 0.15, 0.30, 0.20)를 적용하여 시행별 가중기하평균을 구하였다. 종합 S의 평균은 다트보드형에서 0.321로 가장 높았다. 이 설계는 노치 준수도가 0.089에 그쳤으나 가장 큰 조각이 원래 판 면적의 38.3%를 차지하였고, 10 cm 이상 파편에 남은 질량 비율도 86.6%로 높았다. 대조군은 노치 길이가 0이므로 점수 정의에 따라 S가 0이었다.')
para('10 cm 이상 파편 수는 삼각격자에서 시행당 14.74개로 대조군보다 65.4% 감소하여 세 설계 중 가장 적었다. 정사각격자와 다트보드형의 감소율은 각각 57.2%, 50.3%였다. 자연 파편의 모양을 정육각형과 가로세로비 4:1인 직사각형으로 각각 바꾸어도 다트보드형의 평균 S가 가장 높았다. 다만 길이 1 mm까지의 파편을 평면에 환산하였으므로 사진에서 식별한 균열 길이와 추정값의 차이를 고려해야 한다.')
out=Path('outputs/2차_시뮬레이션/보고서_2차_시뮬레이션_S지수_반영.docx')
doc.save(out)
