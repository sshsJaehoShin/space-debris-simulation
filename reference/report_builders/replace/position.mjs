import fs from 'node:fs/promises';
import {pathToFileURL} from 'node:url';
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(process.env.ARTIFACT_ENTRY).href);
const qa='.review_tmp/replace',out='outputs/2차_시뮬레이션';
const input=(await fs.readFile('notch_evaluation/results/position_shots.csv','utf8')).trim().replace(/^\uFEFF/,'').split(/\r?\n/);
const cols=input.shift().split(',');
const names=['무노치 대조군','정사각 8 cm','삼각 선간격 12 cm','다트보드 6·2'];
const patterns=['control','정사각 8 cm','삼각 선간격 12 cm','다트보드 S6R2(기존 ①)'];
const wb=Workbook.create(),s=wb.worksheets.add('위치별 결과'),d=wb.worksheets.add('192회 시행'),ex=wb.worksheets.add('실험 위치 비교');
function rng(sh,a){return sh.getRange(a)}
function val(sh,a,v){rng(sh,a).values=[[v]]}
function formula(sh,a,v){rng(sh,a).formulas=[['='+v]]}
function textLine(sh,row,end,v){rng(sh,'A'+row+':'+end+row).merge();val(sh,'A'+row,v)}
function title(sh,end,v){textLine(sh,1,end,v);const f=rng(sh,'A1:'+end+'1').format;f.fill='#213D54';f.font.color='#FFFFFF';f.font.bold=true;f.font.size=15;f.rowHeight=34}
function headings(sh,n,labels){const r=sh.getRangeByIndexes(n-1,0,1,labels.length);r.values=[labels];r.format.fill='#D6E9E6';r.format.font.bold=true;r.format.wrapText=true;r.format.horizontalAlignment='center';r.format.verticalAlignment='center';r.format.rowHeight=34}
function setup(sh,range,widths){sh.showGridLines=false;const f=rng(sh,range).format;f.font.name='Malgun Gothic';f.font.size=10;f.rowHeight=19;widths.forEach((w,i)=>sh.getRangeByIndexes(0,i,1,1).format.columnWidth=w)}
setup(s,'A1:I34',[23,17,17,18,18,17,17,18,17]);setup(d,'A1:U198',[23,9,9,15,15,15,15,14,15,15,15,15,15,15,15,15,15,15,15,15,15]);setup(ex,'A1:F19',[30,19,19,19,19,22]);
title(d,'U','궤도 완전 파괴 모형 · 충돌 위치별 시행');
textLine(d,2,'U','출처  |  position_shots.csv · 원 안·밖 각 24개 충돌점을 네 설계에서 공통 사용. 실제 계산 좌표는 가장 가까운 같은 구역의 격자점이다.');
textLine(d,3,'U','S는 각 시행에서 먼저 계산한다. 균열 길이는 등가 정사각형, 분쇄 코어 밖 모든 노치선의 분리를 가정한다. N은 10 cm 이상 파편의 기대 개수.');
headings(d,5,['설계','반복','구역','목표 x (mm)','목표 y (mm)','격자 x (mm)','격자 y (mm)','중심 거리\n(mm)','노치 균열\n(m)','전체 균열\n(m)','준수도 x₁','판 잔존율 x₂','질량비 x₃','파편 수 N\n(개/시행)','점수 x₄','기본 S','면적 가중치','격자 시드','파괴 시드','참고 x₁','참고 S']);
const end=5+input.length;
for (let i=0;i<input.length;i++){
 const a=input[i].split(','),get=k=>a[cols.indexOf(k)], num=k=>Number(get(k)),r=i+6;
 const vals=[names[patterns.indexOf(get('design'))],num('rep'),get('region'),...['target_x_mm','target_y_mm','impact_x_mm','impact_y_mm','impact_radius_mm','notch_m','crack_m_square','x1_square','x2_retained','x3','n_ge_10cm','x4','s_square'].map(num),0,num('mesh_seed'),num('fracture_seed')];
 rng(d,'A'+r+':S'+r).values=[vals];
 const f={K:'I'+r+'/J'+r,O:'1/(1+N'+r+'/AVERAGEIF($A$6:$A$'+end+',"무노치 대조군",$N$6:$N$'+end+'))',P:'K'+r+'^0.35*L'+r+'^0.15*M'+r+'^0.30*O'+r+'^0.20',Q:'IF(C'+r+'="원 안",\'위치별 결과\'!$B$3,1-\'위치별 결과\'!$B$3)',T:'IF(AND(A'+r+'="다트보드 6·2",C'+r+'="원 밖"),K'+r+"*'실험 위치 비교'!$B$14,K"+r+')',U:'T'+r+'^0.35*L'+r+'^0.15*M'+r+'^0.30*O'+r+'^0.20'};
 for(const [c,expr] of Object.entries(f))formula(d,c+r,expr);
}
rng(d,'D6:Q'+end).setNumberFormat('0.000');rng(d,'T6:U'+end).setNumberFormat('0.000');d.freezePanes.freezeRows(5);
title(s,'I','충돌 위치를 고려한 유도균열 설계 비교');
textLine(s,2,'I','2 m × 2 m 패널  |  실제 궤도 충돌률은 알려지지 않아, 패널을 맞힌 충돌의 중심이 면적에 균일하게 분포한다고 가정하였다.');
val(s,'A3','원 안 면적 비율');formula(s,'B3','PI()/9');val(s,'C3','원 밖 면적 비율');formula(s,'D3','1-B3');rng(s,'B3:D3').setNumberFormat('0.0%');
headings(s,5,['유도균열 형태','원 안 S','원 밖 S','전체 면적\n가중 S','원 안 N\n(개/시행)','원 밖 N\n(개/시행)','전체 면적 가중 N\n(개/시행)','대조군 대비\n개수 감소율','실험 준수도 비율\n적용 시 참고 S']);
const raw="'192회 시행'!",ra=c=>raw+'$'+c+'$6:$'+c+'$'+end;
const conditional=(c,r,z)=>'AVERAGEIFS('+ra(c)+','+ra('A')+',A'+r+','+ra('C')+',"'+z+'")';
for(let i=0;i<4;i++){const r=i+6;val(s,'A'+r,names[i]);let f={B:conditional('P',r,'원 안'),C:conditional('P',r,'원 밖'),D:'B'+r+'*$B$3+C'+r+'*$D$3',E:conditional('N',r,'원 안'),F:conditional('N',r,'원 밖'),G:'E'+r+'*$B$3+F'+r+'*$D$3',H:'1-G'+r+'/$G$6',I:'$B$3*'+conditional('U',r,'원 안')+'+$D$3*'+conditional('U',r,'원 밖')};for(const [c,e] of Object.entries(f))formula(s,c+r,e);}
rng(s,'B6:D9').setNumberFormat('0.000');rng(s,'E6:G9').setNumberFormat('0.00');rng(s,'H6:H9').setNumberFormat('0.0%');rng(s,'I6:I9').setNumberFormat('0.000');
textLine(s,11,'I','기본 S에는 기존 모형의 노치 분리 가정이 들어간다. 참고 S는 다트보드의 원 밖 준수도만 실험과 같은 상대 비율로 바꾼 민감도 분석이다.');
for(const [series,titleText,pos1,pos2] of [[['B','C'],'바깥 원 안쪽과 바깥쪽의 평균 S','A13','E28'],[['G'],'면적 가중 10 cm 이상 파편 수 (개/시행)','F13','I28']]){
 const ch=s.charts.add('bar',[rng(s,'A5:A9'),...series.map(c=>rng(s,c+'5:'+c+'9'))]);ch.title=titleText;ch.setPosition(pos1,pos2);ch.hasLegend=series.length>1;ch.series.items.forEach((v,i)=>v.fill=i?'#CF8257':'#346D80');ch.titleTextStyle.typeface='Malgun Gothic';ch.titleTextStyle.fontSize=15;ch.yAxis={numberFormatCode:series.length===1?'0':'0.00',numberFormatSourceLinked:false};}
title(ex,'F','다트보드 실험에서 관찰한 위치 효과');
textLine(ex,2,'F','서울과학고 R&E 보고서 표 4의 표시값과 고찰의 탄착 위치. 바깥 원 반경 2.68 cm.');
headings(ex,4,['시편','중심 거리 (cm, 약)','구역','노치 준수도 x₁','표 4의 S']);
rng(ex,'A5:E7').values=[['다트보드 1',3.7,'원 밖',.14,.46],['다트보드 2',3.0,'원 밖',.09,.38],['다트보드 3',2.2,'원 안',.35,.63]];
val(ex,'A9','실험 원 밖 / 원 안 x₁');formula(ex,'B9','AVERAGE(D5:D6)/D7');
val(ex,'A10','실험 원 안 면적 비율');formula(ex,'B10','PI()*2.68^2/100');rng(ex,'B10').setNumberFormat('0.0%');
val(ex,'A11','표 4 기반 면적 가중 S');formula(ex,'B11','B10*E7+(1-B10)*AVERAGE(E5:E6)');
val(ex,'A13','모형 원 밖 / 원 안 x₁');formula(ex,'B13','AVERAGEIFS('+ra('K')+','+ra('A')+',"다트보드 6·2",'+ra('C')+',"원 밖")/AVERAGEIFS('+ra('K')+','+ra('A')+',"다트보드 6·2",'+ra('C')+',"원 안")');
val(ex,'A14','참고용 원 밖 x₁ 배수');formula(ex,'B14','B9/B13');rng(ex,'B13:B14').setNumberFormat('0.000');rng(ex,'B9').setNumberFormat('0.000');rng(ex,'B11').setNumberFormat('0.000');
textLine(ex,16,'F','시편은 원 안 1장, 원 밖 2장이다. 소수의 아크릴 실험에서 얻은 비율이 궤도 조건에서도 성립하는지는 확인되지 않았다.');
textLine(ex,17,'F','실험 시편의 원 안 면적은 약 23%, 시뮬레이션 패널은 약 35%이다. 두 판의 면적 가중치를 각각 사용하였다.');
textLine(ex,18,'F','본문의 S와 표 4의 S가 서로 달라 실험 수치 비교에는 표 4를 일관되게 사용하였다.');
const file=out+'/2차_시뮬레이션_충돌위치_분석.xlsx';
wb.recalculate();console.log(JSON.stringify(rng(s,'A6:I9').values));
await (await SpreadsheetFile.exportXlsx(wb)).save(file);
for (const [sheet,reg,suffix] of [[s,'A1:I28','summary'],[ex,'A1:F18','observed'],[d,'A1:U10','raw']]){
 const preview=await wb.render({sheetName:sheet.name,range:reg,scale:1,format:'png'});await fs.writeFile(qa+'/position-'+suffix+'.png',new Uint8Array(await preview.arrayBuffer()));}
