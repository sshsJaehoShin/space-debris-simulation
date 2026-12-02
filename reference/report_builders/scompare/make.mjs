import fs from 'node:fs/promises';
import {createRequire} from 'node:module';
import {pathToFileURL} from 'node:url';
import path from 'node:path';
const require=createRequire(path.resolve(path.dirname(process.execPath),'..','package.json'));
const {Workbook,SpreadsheetFile}=await import(pathToFileURL(require.resolve('@oai/artifact-tool')).href);
const book=Workbook.create(), summary=book.worksheets.add('형태별 비교'), detail=book.worksheets.add('시행별 계산');
const lines=(await fs.readFile('notch_evaluation/results/position_shots.csv','utf8')).trim().replace(/^\uFEFF/,'').split(/\r?\n/);
const fields=lines.shift().split(',');
const source=lines.map(line=>Object.fromEntries(line.split(',').map((v,i)=>[fields[i],v])));
const control=source.filter(r=>r.design==='control');
const records=source.filter(r=>r.design!=='control');
const names={'다트보드 S6R2(기존 ①)':'다트보드형 6·2','삼각 선간격 12 cm':'정삼각격자형 12 cm','정사각 8 cm':'정사각격자형 8 cm'};
const font='Malgun Gothic', dark='#183E51', teal='#11686B';
function line(sh,row,last,label) {
  sh.getRange('A'+row+':'+last+row).merge();
  sh.getRange('A'+row).values=[[label]];
}
function style(sh,area,widths,title,last){
  sh.showGridLines=false;
  const fmt=sh.getRange(area).format;
  fmt.font.name=font;fmt.font.size=10;fmt.font.color=dark;fmt.rowHeight=22;fmt.verticalAlignment='center';
  widths.forEach((v,i)=>sh.getRangeByIndexes(0,i,1,1).format.columnWidth=v);
  line(sh,2,last,title); const titleFmt=sh.getRange('A2:'+last+'2').format;titleFmt.font.bold=true;titleFmt.font.size=15;titleFmt.rowHeight=31;
}
function header(sh,row,labels){
  const r=sh.getRangeByIndexes(row-1,0,1,labels.length);
  r.values=[labels];r.format.fill=dark;r.format.font.color='#FFFFFF';r.format.font.bold=true;r.format.wrapText=true;r.format.horizontalAlignment='center';r.format.rowHeight=36;
}
style(summary,'A1:J23',[26,12,15,15,15,15,15,15,15,10],'균열 형태별 S지표 비교','J');
style(detail,'A1:O150',[26,11,11,13,13,13,13,15,16,16,17,16,17,16,16],'충돌 시행별 S지표 계산','O');
line(summary,3,'J','2차 시뮬레이션  |  형태별 원 안 24회 · 원 밖 24회  |  각 시행의 S를 같은 비중으로 평균');
header(summary,5,['유도균열 형태','시행 수','평균 x₁','평균 x₂','평균 x₃','평균 x₄','평균 S','원 안 평균 S','원 밖 평균 S','순위']);
header(summary,11,['평가 조건','w₁','w₂','w₃','w₄','합계','입력 상태']);
summary.getRange('A12:E12').values=[['가중치 입력',0.35,0.15,0.30,0.20]];
summary.getRange('B12:E12').format.fill='#D8EFF3';summary.getRange('B12:E12').format.font.color='#005979';
summary.getRange('F12:G12').formulas=[['=SUM(B12:E12)','=IF(AND(COUNT(B12:E12)=4,MIN(B12:E12)>=0,ABS(F12-1)<0.0000001),"정상","가중치 확인")']];
summary.getRange('B12:F12').setNumberFormat('0.00');
line(summary,14,'J','S = x₁ʷ¹ × x₂ʷ² × x₃ʷ³ × x₄ʷ⁴    |    파란 셀에 가중치를 입력하며, 네 가중치의 합은 1이다.');
for(const [i,t] of [
  'x₁   노치 경로를 따른 균열 길이 / 전체 균열 길이. 전체 길이는 자연 파편을 같은 면적의 정사각형으로 보아 추정하였다.',
  'x₂   최대 단일 파편 면적 / 충돌 전 판 전체 면적.',
  'x₃   1 − (10 cm 미만 파편 질량 / 전체 파편 질량). 값이 클수록 작은 파편에 분포한 질량 비율이 낮다.',
  'x₄   1 / (1 + N / N₀). N은 해당 시행의 10 cm 이상 파편 기대 개수이며, N₀는 무노치 대조군의 평균이다.'
].entries())line(summary,16+i,'J',t);
line(detail,3,'O','자료  |  notch_evaluation/results/position_shots.csv  ·  궤도 완전 파괴 모형  ·  원 안과 원 밖은 다트보드 바깥 원을 기준으로 구분');
detail.getRange('A4').values=[['대조군 평균 N₀ (개)']];
detail.getRange('B4').values=[[control.reduce((s,r)=>s+Number(r.n_ge_10cm),0)/control.length]];
detail.getRange('B4').setNumberFormat('0.0000');
detail.getRange('C4:O4').merge();detail.getRange('C4').values=[['무노치 48회에서 구한 10 cm 이상 파편의 평균 기대 개수. 기대 개수는 소수로 표시된다.']];
header(detail,6,['유도균열 형태','충돌 구역','반복 번호','x₁','x₂','x₃','x₄','시행별 S','노치 균열 (m)','전체 균열 (m)','최대 파편 (m²)','판 면적 (m²)','10 cm 미만 (kg)','전체 질량 (kg)','10 cm 이상 N (개)']);
const end=6+records.length, keys=['notch_m','crack_m_square','largest_piece_m2','plate_area_m2','small_kg','recovered_kg','n_ge_10cm'];
detail.getRange('A7:C'+end).values=records.map(r=>[names[r.design],r.region,Number(r.rep)]);
detail.getRange('I7:O'+end).values=records.map(r=>keys.map(k=>Number(r[k])));
const link="'형태별 비교'!";
detail.getRange('D7:H'+end).formulas=records.map((r,i)=>{
 const n=7+i;
 const product=['D','E','F','G'].map((c,k)=>c+n+'^'+link+'$'+'BCDE'[k]+'$12').join('*');
 return ['=I'+n+'/J'+n,'=K'+n+'/L'+n,'=1-M'+n+'/N'+n,'=1/(1+O'+n+'/$B$4)','=IF('+link+'$G$12="정상",'+product+',"")'];
});
detail.getRange('D7:H'+end).setNumberFormat('0.0000');detail.getRange('I7:O'+end).setNumberFormat('0.000');
detail.getRange('H7:H'+end).format.fill='#DDF1EC';detail.freezePanes.freezeRows(6);
const range=c=>"'시행별 계산'!$"+c+'$7:$'+c+'$'+end;
Object.values(names).forEach((name,i)=>{
 const n=6+i;summary.getRange('A'+n).values=[[name]];
 const avg=c=>'AVERAGEIF('+range('A')+',A'+n+','+range(c)+')';
 const region=z=>'AVERAGEIFS('+range('H')+','+range('A')+',A'+n+','+range('B')+',"'+z+'")';
 const gated=f=>'=IF($G$12="정상",'+f+',"")';
 summary.getRange('B'+n+':J'+n).formulas=[['=COUNTIF('+range('A')+',A'+n+')',...['D','E','F','G'].map(c=>'='+avg(c)),gated(avg('H')),gated(region('원 안')),gated(region('원 밖')),gated('RANK(G'+n+',$G$6:$G$8,0)')]];
});
summary.getRange('C6:I8').setNumberFormat('0.0000');summary.getRange('G6:G8').format.fill='#DDF1EC';summary.getRange('G6:G8').format.font.bold=true;
function assert(ok,msg){if(!ok)throw Error(msg)}
function verify(){
  records.forEach((r,i)=>assert(Math.abs(detail.getRange('H'+(i+7)).values[0][0]-Number(r.s_square))<1e-10,'시행 '+i));
  for(const [i,name] of Object.keys(names).entries()){
   const rows=records.filter(r=>r.design===name);
   const rr=summary.getRange('B'+(6+i)+':J'+(6+i)).values[0];assert(rr[0]===48&&rr[8]===i+1,'순위/개수');
   for(const [j,col] of ['x1_square','x2_retained','x3','x4','s_square','s_square','s_square'].entries()){
    const subset=j<5?rows:rows.filter(r=>r.region===(j===5?'원 안':'원 밖'));
    assert(Math.abs(rr[j+1]-subset.reduce((a,r)=>a+Number(r[col]),0)/subset.length)<1e-10,'비교표 '+j);
   }
  }
}
summary.getRange('D12:E12').values=[[0.35,0.15]];book.recalculate();
assert(summary.getRange('J8').values[0][0]===2,'민감도 순위');
summary.getRange('D12:E12').values=[[0.30,0.20]];book.recalculate();verify();
console.log((await book.inspect({kind:'table',range:"'형태별 비교'!A5:J8",tableMaxRows:4,tableMaxCols:10,include:'values,formulas'})).ndjson.slice(0,1400));
const chartSpecs=[
 {cols:['G'],title:'균열 형태별 평균 S',start:'A21',end:'E35',colors:['#176A70']},
 {cols:['H','I'],title:'충돌 위치별 평균 S',start:'F21',end:'J35',colors:['#176A70','#C27B40']},
 {cols:['C','D','E','F'],title:'균열 형태별 세부 지표 평균',start:'A37',end:'J53',colors:['#174F6B','#399B8A','#CB8142','#796A9E']},
];
for(const spec of chartSpecs){
 const ranges=['A',...spec.cols].map(c=>summary.getRange(c+'5:'+c+'8'));
 const chart=summary.charts.add('bar',ranges);
 chart.title=spec.title;chart.setPosition(spec.start,spec.end);
 chart.titleTextStyle.typeface=font;chart.titleTextStyle.fontSize=15;
 chart.legend={position:'top',textStyle:{typeface:font,fontSize:11}};
 chart.hasLegend=spec.cols.length>1;
 chart.xAxis={axisType:'textAxis',textStyle:{typeface:font,fontSize:11}};
 chart.yAxis={min:0,max:1,majorUnit:0.2,numberFormatCode:'0.0',numberFormatSourceLinked:false,textStyle:{typeface:font,fontSize:11}};
 chart.series.items.forEach((s,i)=>{s.fill=spec.colors[i]});
}
book.recalculate();verify();
for(const [sheetName,area,label] of [['형태별 비교','A21:J53','charts']]){
 const png=await book.render({sheetName,range:area,scale:0.9,format:'png'});
 await fs.writeFile('.review_tmp/scompare/'+label+'.png',new Uint8Array(await png.arrayBuffer()));
}
const file=await SpreadsheetFile.exportXlsx(book);
await file.save('.review_tmp/scompare/with-charts.xlsx');
