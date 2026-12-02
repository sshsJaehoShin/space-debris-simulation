import csv
from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties, fontManager

font = FontProperties(fname="C:/Windows/Fonts/malgun.ttf")
fontManager.addfont(font.get_file())
plt.rcParams.update({"font.family": font.get_name(), "font.size": 8.5})
data=list(csv.DictReader(open("notch_evaluation/results/orbital_summary.csv", encoding="utf-8-sig")))
fig, axes=plt.subplots(1,2,figsize=(7.1,2.2))
for ax, field, title, unit, scale, color in zip(axes,["n_ge_10cm","s_square"],["(가)  10 cm 이상 파편 수","(나)  균열 길이로 추정한 종합 S"],["개/시행","S"],[1,1],["#335C77","#377C72"]):
    vals=[float(v[field+"_mean"])*scale for v in data]
    dev=[float(v[field+"_std"])*scale for v in data]
    ax.bar(range(4),vals,color=color,width=.59,yerr=dev,capsize=3,error_kw={"lw":.9,"ecolor":"#21323B"})
    ax.set_title(title,loc="left",fontsize=9.4)
    ax.set_ylabel(unit); ax.set_xticks(range(4),["대조군","정사각","삼각","다트보드"])
    top=60 if field=="n_ge_10cm" else .5
    ax.set_ylim(0,top)
    ax.tick_params(length=0,pad=3)
    ax.spines[["top","right","left"]].set_visible(False)
    ax.spines["bottom"].set_color("#A1A7AD");ax.grid(axis="y",linewidth=.5,color="#D6DDE1");ax.set_axisbelow(True)
fig.subplots_adjust(left=.09,right=.99,wspace=.34,top=.82,bottom=.17)
fig.savefig(Path(".review_tmp/replace/plot.png"),dpi=240,facecolor="white")
