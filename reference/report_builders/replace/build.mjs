import fs from 'node:fs/promises';
import {pathToFileURL} from 'node:url';
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(process.env.ARTIFACT_ENTRY).href);
const out='outputs/2차_시뮬레이션', qa='.review_tmp/replace';
const csv=(await fs.readFile('notch_evaluation/results/orbital_shots.csv','utf8')).trim().replace(/^\uFEFF/,'').split(/\r?\n/);
const mapped=['무노치 대조군','정사각격자 8 cm','삼각격자 12 cm','다트보드 6·2'];
const wb=Workbook.create(), s=wb.worksheets.add('설계별 결과'), d=wb.worksheets.add('시행별 데이터');
const rg=(sh,a)=>sh.getRange(a);
function note(sh,r,last,txt){const range=rg(sh,'A'+r+':'+last+r);range.merge();rg(sh,'A'+r).values=[[txt]];}
function title(sh,last,txt){note(sh,1,last,txt);let f=rg(sh,'A1:'+last+'1').format;f.fill='#193650';f.font.color='#FFFFFF';f.font.bold=true;f.font.size=16;f.rowHeight=36;}
function header(sh,r,arr){let g=sh.getRangeByIndexes(r-1,0,1,arr.length);g.values=[arr];g.format.fill='#D7E8E8';g.format.font.bold=true;g.format.font.color='#173C46';g.format.wrapText=true;g.format.rowHeight=37;g.format.verticalAlignment='center';g.format.horizontalAlignment='center';}
for (const [sh,used] of [[s,'A1:H41'],[d,'A1:R30']]) {sh.showGridLines=false;let f=rg(sh,used).format;f.font.name='Malgun Gothic';f.font.size=10;f.font.color='#203443';f.rowHeight=19;}
const width=(sh,cols)=>cols.forEach((v,i)=>sh.getRangeByIndexes(0,i,1,1).format.columnWidth=v);
width(s,[23,11,17,16,16,17,17,16]);width(d,[23,8,16,16,15,16,16,14,13,17,17,18,18,15,16,15,17,14]);
title(d,'R','완전 파괴 시뮬레이션 시행별 데이터');
note(d,2,'R','출처  |  notch_evaluation/results/orbital_shots.csv    ·    4개 설계 × 6회    ·    파편 수는 크기 분포에서 얻은 시행당 기대 개수');
note(d,3,'R','조건  |  알루미늄 패널 2 m × 2 m, 두께 3 mm, 질량 32.4 kg  ·  접합부 효율 0.8  ·  자연 파편 분포 지수 1.71');
note(d,4,'R','정의  |  삼각격자 12 cm는 평행한 노치선의 간격이다. 다트보드 6·2는 방사선 6개와 동심원 2개로 구성된다.');
header(d,5,['설계','시행','격자 시드','파괴 시드','원래 판 면적\n(m²)','최대 조각 면적\n(m²)','전체 분리 면적\n(m²)','판 잔존율\nx₂','기준 길이\n(mm)','자연 파쇄 질량\n(kg)','온전한 셀 질량\n(kg)','기준 미만 자연 파편\n질량 (kg)','기준 미만 셀\n질량 (kg)','전체 질량\n(kg)','기준 미만 질량\n(kg)','기준 이상 질량비\nx₃','기준 이상 파편 수\n(개/시행)','개수 점수\nx₄']);
const key=new Map([['control',mapped[0]],['정사각 8 cm',mapped[1]],['삼각 선간격 12 cm',mapped[2]],['다트보드 S6R2(기존 ①)',mapped[3]]]);
const columns=csv[0].split(',');
for (let i=1;i<csv.length;i++){let row=csv[i].split(',');const r=5+i;rg(d,'A'+r+':R'+r).values=[[key.get(row[0]),...row.slice(1,17).map(Number),Number(row[columns.indexOf('x4')])]];
for(const [c,v] of Object.entries({G:'E'+r+'-F'+r,H:'F'+r+'/E'+r,N:'J'+r+'+K'+r,O:'L'+r+'+M'+r,P:'1-O'+r+'/N'+r,R:'1/(1+Q'+r+'/AVERAGEIF($A$6:$A$29,"무노치 대조군",$Q$6:$Q$29))'}))rg(d,c+r).formulas=[['='+v]];
if(Math.floor((i-1)/6)%2)rg(d,'A'+r+':R'+r).format.fill='#F1F6F6';}
for(const c of ['E','F','G','J','K','L','M','N','O','Q'])rg(d,c+'6:'+c+'29').setNumberFormat('0.000');
for(const c of ['H','P'])rg(d,c+'6:'+c+'29').setNumberFormat('0.00%');
rg(d,'R6:R29').setNumberFormat('0.0000');d.freezePanes.freezeRows(5);
title(s,'J','유도균열 형태별 2차 파편화 결과');
note(s,2,'H','궤도 완전 파괴 조건에서 얻은 설계별 평균  |  10 cm 이상 파편의 개수와 파괴 후 판 잔존율 비교');
header(s,4,['유도균열 형태','시행 수','10 cm 이상 파편 수\n(개/시행)','파편 수 표준편차\n(개/시행)','대조군 대비\n개수 감소율','판 잔존율\nx₂','10 cm 이상\n질량 비율 x₃','파편 개수 점수\nx₄']);
for(let i=0;i<4;i++){let r=5+i;rg(s,'A'+r).values=[[mapped[i]]];let ref="'시행별 데이터'!", filt=ref+'$A$6:$A$29';const av=c=>'AVERAGEIF('+filt+',A'+r+','+ref+'$'+c+'$6:$'+c+'$29)';
// With the four fixed 6-shot groups, derive variance by label so sorting the raw data is safe.
const eq=['COUNTIF('+filt+',A'+r+')',av('Q'),'SQRT(SUMPRODUCT(('+filt+'=A'+r+')*('+ref+'$Q$6:$Q$29-C'+r+')^2)/(B'+r+'-1))','1-C'+r+'/$C$5',av('H'),av('P'),av('R')];
rg(s,'B'+r+':H'+r).formulas=[eq.map(x=>'='+x)];if(i%2)rg(s,'A'+r+':H'+r).format.fill='#EDF5F5';}
rg(s,'C5:D8').setNumberFormat('0.00');rg(s,'E5:G8').setNumberFormat('0.0%');rg(s,'H5:H8').setNumberFormat('0.000');
note(s,10,'H','x₂ = 최대 조각 면적 / 원래 판 면적.  x₃ = 10 cm 이상 파편의 질량 / 전체 판 질량.');
note(s,11,'H','x₄ = 1 / (1 + N/N₀).  N은 각 시행의 10 cm 이상 파편 기대 개수, N₀는 무노치 대조군의 평균이다.');
note(s,12,'J','x₁과 S는 자연 파편의 둘레를 등가 정사각형으로 가정한 추정값이다. 가중치는 순서대로 0.35, 0.15, 0.30, 0.20이며 점수는 시행별로 계산한 뒤 평균하였다.');
const e=wb.worksheets.add('균열 길이와 S');
e.showGridLines=false;rg(e,'A1:S35').format.font.name='Malgun Gothic';
width(e,[22,8,15,18,18,14,17,13,13,14,14,14,17,13,13,17,13,13,16]);
title(e,'S','균열 길이 추정과 가중기하평균');
note(e,2,'S','노치 유도 길이 = 판 내부 노치 길이 중 분쇄 코어 밖의 길이. 코어 밖 노치선은 모두 갈라졌다고 가정하였다.');
note(e,3,'S','전체 길이 = (온전한 셀 둘레 합 + 자연 파편 등가 둘레 합 − 원래 판 둘레) / 2. 내부 경계를 한 번씩 센다. 최소 파편 크기 1 mm.');
note(e,4,'S','자연 파편의 평면 등가면적은 질량/(밀도 × 판 두께). 둘레는 형상계수 × 면적의 제곱근. 기본 4, 민감도는 정육각형 및 가로세로비 4:1 직사각형.');
header(e,6,['설계','시행','노치 균열\n(m)','온전한 셀 둘레 합\n(m)','자연 파편 √면적 합\n(m)','원래 판 둘레\n(m)','전체 균열 추정\n(m)','준수도\nx₁','종합 S\n정사각형','x₂','x₃','x₄','전체 균열\n정육각형 (m)','x₁\n정육각형','S\n정육각형','전체 균열\n4:1 (m)','x₁\n4:1','S\n4:1','셀 둘레 합\n저해상도 (m)']);
rg(e,'A32:E32').values=[['가중치','w₁','w₂','w₃','w₄']];rg(e,'B33:E33').values=[[.35,.15,.30,.20]];
for(let i=1;i<csv.length;i++){const v=csv[i].split(','),r=6+i,k=5+i;const get=name=>Number(v[columns.indexOf(name)]);
rg(e,'A'+r+':F'+r).values=[[key.get(v[0]),Number(v[1]),get('notch_m'),get('cell_perimeter_m'),get('natural_root_area_sum_m'),get('plate_perimeter_m')]];
rg(e,'S'+r).values=[[get('cell_perimeter_coarse_m')]];
const sc=col=>col+r+'^$B$33*J'+r+'^$C$33*K'+r+'^$D$33*L'+r+'^$E$33';
const total=f=>'(D'+r+'+'+f+'*E'+r+'-F'+r+')/2';
for(const [col,expr] of Object.entries({G:total('4'),H:'C'+r+'/G'+r,I:sc('H'),J:"'시행별 데이터'!H"+k,K:"'시행별 데이터'!P"+k,L:"'시행별 데이터'!R"+k,M:total('2*SQRT(6*TAN(PI()/6))'),N:'C'+r+'/M'+r,O:sc('N'),P:total('5'),Q:'C'+r+'/P'+r,R:sc('Q')}))rg(e,col+r).formulas=[['='+expr]];
if(Math.floor((i-1)/6)%2)rg(e,'A'+r+':S'+r).format.fill='#EDF5F5';}
rg(e,'C7:S30').setNumberFormat('0.000');e.freezePanes.freezeRows(6);
rg(s,'I4:J4').values=[['노치 준수도 x₁\n(추정)','종합 S\n(추정)']];rg(s,'I4:J4').format.fill='#D7E8E8';rg(s,'I4:J4').format.font.bold=true;rg(s,'I4:J4').format.wrapText=true;rg(s,'I4:J4').format.columnWidth=17;
for(let r=5;r<=8;r++){for(const [col,src] of [['I','H'],['J','I']])rg(s,col+r).formulas=[["=AVERAGEIF('균열 길이와 S'!$A$7:$A$30,A"+r+",'균열 길이와 S'!$"+src+"$7:$"+src+"$30)"]];}
rg(s,'I5:J8').setNumberFormat('0.000');
for(const [c,t,p,q,color,num] of [['C','10 cm 이상 평균 파편 수 (개/시행)','A14','E29','#285C77','0'],['J','설계별 종합 S 추정값','F14','J29','#387E75','0.00']]){
let ch=s.charts.add('bar',[rg(s,'A4:A8'),rg(s,c+'4:'+c+'8')]);ch.title=t;ch.hasLegend=false;ch.series.items[0].fill=color;ch.setPosition(p,q);ch.titleTextStyle.typeface='Malgun Gothic';ch.titleTextStyle.fontSize=14;ch.xAxis={axisType:'textAxis',textStyle:{typeface:'Malgun Gothic',fontSize:10}};ch.yAxis={numberFormatCode:num,numberFormatSourceLinked:false,textStyle:{typeface:'Malgun Gothic',fontSize:10}};}
wb.recalculate();
console.log(JSON.stringify(rg(s,'A5:H8').values));
await (await SpreadsheetFile.exportXlsx(wb)).save(out+'/2차_시뮬레이션_S지수_분석.xlsx');
for(const [sh,region,name] of [[s,'A1:J29','summary'],[d,'A1:R10','raw'],[e,'A1:S12','cracks']]){
const blob=await wb.render({sheetName:sh.name,range:region,scale:1,format:'png'});await fs.writeFile(qa+'/'+name+'.png',new Uint8Array(await blob.arrayBuffer()));}
