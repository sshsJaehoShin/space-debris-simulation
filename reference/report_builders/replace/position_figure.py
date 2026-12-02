import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties,fontManager
font=FontProperties(fname="C:/Windows/Fonts/malgun.ttf")
fontManager.addfont(font.get_file())
plt.rcParams.update({"font.family":font.get_name(),"font.size":8,"axes.unicode_minus":False})
data=pd.read_csv('notch_evaluation/results/position_shots.csv')
dart=data[data.design.str.startswith('다트')]; inside=dart.region.eq('원 안')
fig,(a,b)=plt.subplots(1,2,figsize=(6.75,2.40),gridspec_kw={"width_ratios":[1,1.35]})
for r in [1/3,2/3]: a.add_patch(plt.Circle((0,0),r,fill=False,color='#8795a2',lw=.8))
for ang in np.arange(6)*np.pi/3:a.plot([0,np.cos(ang)],[0,np.sin(ang)],color='#8795a2',lw=.65)
for mask,color,label in [(inside,'#376F80','원 안'),(~inside,'#A05A3F','원 밖')]:
 a.scatter(dart.loc[mask,'target_x_mm']/1000,dart.loc[mask,'target_y_mm']/1000,s=10,color=color,label=label,zorder=3)
a.set(xlim=(-1,1),ylim=(-1,1),aspect='equal',xticks=[-1,0,1],yticks=[-1,0,1],xlabel='패널 가로 위치 (m)',ylabel='세로 위치 (m)')
a.set_title('(가) 다트보드와 표본 충돌점 48곳',fontsize=9)
means=[dart[inside].s_square.mean(),dart[~inside].s_square.mean()]
i=np.arange(2)
b.bar(i-.18,[means[0],.63],.36,color='#376F80',label='원 안')
b.bar(i+.18,[means[1],.42],.36,color='#A05A3F',label='원 밖')
for x,y in zip([-.18,.18,.82,1.18],[*means,.63,.42]):b.text(x,y+.018,f'{y:.2f}',ha='center',fontsize=8)
b.set(ylim=(0,.80),xticks=i,xticklabels=['궤도 모형','아크릴 실험'],ylabel='평균 S')
b.set_title('(나) 다트보드의 충돌 위치별 S',fontsize=9)
b.legend(frameon=False,ncol=2,loc='upper left',fontsize=7);b.spines[['top','right']].set_visible(False)
b.set_axisbelow(True);b.grid(axis='y',color='#dce2e4',lw=.5)
fig.subplots_adjust(left=.07,right=.99,bottom=.23,top=.86,wspace=.32)
fig.savefig('.review_tmp/replace/position-plot.png',dpi=220)
