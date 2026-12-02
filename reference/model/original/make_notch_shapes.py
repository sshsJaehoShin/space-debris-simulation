# -*- coding: utf-8 -*-
"""
make_notch_shapes.py -- 최종 노치 모양 3종을 도면(SVG, DXF)과 한 장짜리 그림으로 만든다.
  ① 정사각격자 8 cm      효율 최고권, 홈 길이 중간
  ② 삼각격자 선간격 12 cm 동급 효율, 홈 길이가 가장 김
  ③ 다트보드 스포크 6 · 링 2 효율은 낮지만 가공이 가장 단순
실제 패널(2 m x 2 m)과 실험판(80 mm x 80 mm, 모든 치수 / 25) 두 가지 크기를 만든다.
"""
from pathlib import Path
import numpy as np, pandas as pd, ezdxf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle
from fracsim.geometry import build_pattern
from fracsim.kfont import set_korean_font
set_korean_font(plt)
ROOT = Path(__file__).resolve().parent; OUTD = ROOT / "outputs" / "notch_shapes"; OUTD.mkdir(parents=True, exist_ok=True)
G = pd.read_csv(ROOT / "outputs" / "data_real" / "cat_G_efficiency_fine_cells.csv")

DESIGNS = [
    dict(key="01_square_8cm", title="① 정사각격자 8 cm", pat="square_grid", kw=dict(spacing_mm=80.0), gname="정사각 8 cm",
         note="셀 8 cm (10 cm 미만). 효율 최고권. 10 cm를 넘으면 효율이 무너지므로 셀 공차 +10 % 이내."),
    dict(key="02_triangle_12cm", title="② 삼각격자 선간격 12 cm", pat="triangular_grid", kw=dict(spacing_mm=120.0), gname="삼각 선간격 12 cm",
         note="0°·60°·120° 세 방향 평행선, 셀은 정삼각형(한 변 약 14 cm, 환산 크기 약 9 cm). 선간격 14 cm에서는 절벽."),
    dict(key="03_dartboard_6x2", title="③ 다트보드 스포크 6 · 링 2", pat="dartboard", kw=dict(n_spokes=6, n_rings=2), gname="다트보드 S6R2(기존 ①)",
         note="스포크 60° 간격, 링 반경 = 반폭의 1/3, 2/3. 노치가 가장 짧고 단순. 1 m 이상 큰 조각이 일부 남는다."),
]
def clip(seg, half):
    (x1, y1), (x2, y2) = seg; dx, dy = x2 - x1, y2 - y1; t0, t1 = 0.0, 1.0
    for p, q in ((-dx, x1 + half), (dx, half - x1), (-dy, y1 + half), (dy, half - y1)):
        if abs(p) < 1e-12:
            if q < 0: return None
        else:
            r = q / p
            if p < 0: t0 = max(t0, r)
            else: t1 = min(t1, r)
    if t0 >= t1: return None
    return ((x1 + t0 * dx, y1 + t0 * dy), (x1 + t1 * dx, y1 + t1 * dy))
def segments(d, size):
    s = size / 2000.0; kw = {k: (v * s if k.endswith("_mm") else v) for k, v in d["kw"].items()}
    out = [clip(sg, size / 2) for sg in build_pattern(d["pat"], size, **kw)]
    return [sg for sg in out if sg and np.hypot(sg[1][0] - sg[0][0], sg[1][1] - sg[0][1]) > 1e-6]
def total_len(segs): return sum(np.hypot(b[0] - a[0], b[1] - a[1]) for a, b in segs)

def write_dxf(path, segs, size):
    doc = ezdxf.new("R2010"); doc.units = 4; doc.layers.add("NOTCH", color=1); doc.layers.add("OUTLINE", color=7); doc.layers.add("IMPACT", color=5); m = doc.modelspace(); h = size / 2
    m.add_lwpolyline([(-h, -h), (h, -h), (h, h), (-h, h)], close=True, dxfattribs={"layer": "OUTLINE"})
    for a, b in segs: m.add_line(a, b, dxfattribs={"layer": "NOTCH"})
    m.add_circle((0, 0), size * 0.004, dxfattribs={"layer": "IMPACT"}); doc.saveas(path)
def write_svg(path, segs, size):
    h = size / 2; sw = size / 2000 * 1.0 if size > 100 else 0.08
    lines = "\n".join(f'<line x1="{a[0]+h:.3f}" y1="{h-a[1]:.3f}" x2="{b[0]+h:.3f}" y2="{h-b[1]:.3f}"/>' for a, b in segs)
    svg = (f'<svg xmlns="http://www.w3.org/2000/svg" width="{size}mm" height="{size}mm" viewBox="0 0 {size} {size}">\n'
           f'<rect x="0" y="0" width="{size}" height="{size}" fill="white" stroke="black" stroke-width="{sw*2:.3f}"/>\n'
           f'<g stroke="#D62728" stroke-width="{sw:.3f}" stroke-linecap="round" fill="none">\n{lines}\n</g>\n'
           f'<circle cx="{h}" cy="{h}" r="{size*0.004:.3f}" fill="blue"/>\n</svg>\n')
    Path(path).write_text(svg, encoding="utf-8")

rows = []
for d in DESIGNS:
    for size, tag in [(2000.0, "panel_2000mm"), (80.0, "lab_80mm")]:
        segs = segments(d, size); write_dxf(OUTD / f"{d['key']}_{tag}.dxf", segs, size); write_svg(OUTD / f"{d['key']}_{tag}.svg", segs, size)
        d[f"len_{tag}"] = total_len(segs) / 1000.0; d[f"n_{tag}"] = len(segs)
    g8 = G[(G.design == d["gname"]) & (G.eta == 0.8)].iloc[0]; g95 = G[(G.design == d["gname"]) & (G.eta == 0.95)].iloc[0]
    d["eff"] = (g8.N_ge_10cm_vs_ctl_pct, g95.N_ge_10cm_vs_ctl_pct); d["cells"] = g8.cells
    rows.append(dict(design=d["title"], notch_length_panel_m=round(d["len_panel_2000mm"], 1), notch_length_lab_m=round(d["len_lab_80mm"], 3), effect_eta08_pct=round(d["eff"][0]), effect_eta095_pct=round(d["eff"][1])))
pd.DataFrame(rows).to_csv(OUTD / "notch_shapes_summary.csv", index=False, encoding="utf-8-sig")

# ---------------- 한 장짜리 그림 ----------------
fig, ax = plt.subplots(2, 3, figsize=(18, 12.6), gridspec_kw=dict(height_ratios=[1.35, 1]))
for j, d in enumerate(DESIGNS):
    segs = segments(d, 2000.0); a_ = ax[0, j]
    a_.add_collection(LineCollection([[s[0], s[1]] for s in segs], colors="#D62728", linewidths=0.5 if d["pat"] != "dartboard" else 2.0)); a_.add_patch(Rectangle((-1000, -1000), 2000, 2000, fill=False, ec="k", lw=1.6)); a_.plot(0, 0, "b*", ms=13)
    a_.add_patch(Rectangle((0, 0), 400, 400, fill=False, ec="#1f77b4", lw=1.8)); a_.set_xlim(-1060, 1060); a_.set_ylim(-1060, 1060); a_.set_aspect("equal"); a_.set_xticks([-1000, 0, 1000]); a_.set_yticks([-1000, 0, 1000]); a_.tick_params(labelsize=8)
    a_.set_title(f"{d['title']}\n노치 {d['n_panel_2000mm']}개 선분 · 총 {d['len_panel_2000mm']:.0f} m  (실험판 80 mm: 총 {d['len_lab_80mm']*1000:.0f} mm)", fontsize=11.5)
    z = ax[1, j]; z.add_collection(LineCollection([[s[0], s[1]] for s in segs], colors="#D62728", linewidths=2.2)); z.set_xlim(0, 400); z.set_ylim(0, 400); z.set_aspect("equal"); z.tick_params(labelsize=8)
    z.set_title("확대: 파란 사각형 영역 (0–400 mm)", fontsize=10); z.plot(0, 0, "b*", ms=14)
    if d["pat"] == "square_grid": z.annotate("", xy=(240, 330), xytext=(160, 330), arrowprops=dict(arrowstyle="<->")); z.text(200, 340, "80 mm", ha="center", fontsize=11)
    if d["pat"] == "triangular_grid": z.annotate("", xy=(300, 120 + 0), xytext=(300, 0), arrowprops=dict(arrowstyle="<->")); z.text(312, 55, "선간격 120 mm", fontsize=10)
    if d["pat"] == "dartboard": z.text(30, 340, "링 반경 333 mm (실험판 13.3 mm)\n스포크 60° 간격", fontsize=10, color="#7a1010")
    z.set_xlabel(f"효과(10 cm 이상 파편 수, 대조군 대비): η=0.8 {d['eff'][0]:+.0f}%   η=0.95 {d['eff'][1]:+.0f}%\n{d['note']}", fontsize=9)
fig.suptitle("최종 노치 모양 3종 (붉은 선 = 홈, ★ = 충돌 예상점)  ·  홈 깊이 = 판 두께의 80–83 % (3 mm 판 2.4–2.5 mm, 남은 두께 약 0.5 mm)  ·  실험판은 모든 치수 ÷ 25", fontsize=12.5)
plt.tight_layout(rect=[0, 0, 1, 0.965]); plt.savefig(ROOT / "outputs" / "notch_shapes_final.png", dpi=105); plt.close()
print(pd.DataFrame(rows).to_string(index=False)); print(sorted(p.name for p in OUTD.iterdir()))
