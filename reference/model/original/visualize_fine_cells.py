# -*- coding: utf-8 -*-
"""10 cm 미만 셀(촘촘한 정사각격자) 설계의 설계도·파편화 단계·10 cm 절벽·eta 민감도 그림 (파국 영역, 지름 7 cm)."""
from pathlib import Path
import numpy as np, pandas as pd, scipy.sparse as sp_
from scipy.sparse.csgraph import connected_components
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle, Circle, Patch
from fracsim.mesh import build_specimen
from fracsim.geometry import build_pattern
from fracsim.catastrophic import run_catastrophic, natural_count_above
from fracsim.fracture import crush_radius_mm, _pulverize_core
from fracsim.seeding import stable_seed
from fracsim.kfont import set_korean_font
from fracsim import material as mat
set_korean_font(plt)
ROOT = Path(__file__).resolve().parent; FIG = ROOT / "outputs"; OUT = ROOT / "outputs" / "data_real"
AL, C_AL, RHO, RHO_P = mat.AL6061, mat.AL6061_SOUND_SPEED, 2700.0, 7850.0
PANEL, T, B = 2000.0, 3.0, 1.71; PM = (PANEL / 1000) ** 2 * T * 1e-3 * RHO
a = 0.035; KE = 0.5 * RHO_P * 4 / 3 * np.pi * a ** 3 * 1e8; contact = mat.shock_impact(1e4, a, AL, C_AL); R_C = crush_radius_mm(contact, AL.sigma_f, 2.5)
C_SRC, C_TRG, C_SML, C_NAT, C_CORE = "#D62728", "#FF7F0E", "#2CA02C", "#BDBDBD", "#555555"
def mk(pat, kw, mesh, seed):
    rng = np.random.default_rng(stable_seed("fine", pat, repr(kw), seed))
    return build_specimen(pat, size_mm=PANEL, thickness_mm=T, mesh_spacing_mm=mesh, notch_tol_mm=0.15 * mesh, boundary_margin_mm=100.0,
                          impact_offset_mm=tuple(rng.normal(0, 37.5, 2)), rng=rng, pattern_kwargs=kw, notch_mode="cross")
def realize(sp, eta, rng):
    puls = _pulverize_core(sp, R_C); active = ~puls & ~sp.is_notch; e = sp.edges[active]; n = sp.n_nodes
    g = sp_.coo_matrix((np.ones(len(e) * 2), (np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]])), shape=(n, n)); _, lab = connected_components(g, directed=False)
    imp = sp.points_mm[sp.source_node]; core = np.linalg.norm(sp.points_mm - imp, axis=1) <= R_C; apn = PANEL ** 2 / n; comp = {}
    for c in np.unique(lab):
        ids = np.where(lab == c)[0]
        if core[ids].all(): continue
        L = np.sqrt(len(ids) * apn); comp[c] = dict(L=L * 1e-3, ok=bool(L >= 50 and rng.random() < eta))
    return lab, comp, core
def cls(L): return C_SRC if L >= 1.0 else (C_TRG if L >= 0.1 else C_SML)

# ---------- 그림 5: 설계도 (전체 + 확대) ----------
segs = build_pattern("square_grid", PANEL, spacing_mm=80.0)
fig, ax = plt.subplots(1, 2, figsize=(14, 6.6))
ax[0].add_collection(LineCollection([[s[0], s[1]] for s in segs], colors="#D62728", linewidths=0.35)); ax[0].add_patch(Circle((0, 0), R_C, fill=False, ec="#222", ls="--", lw=1.4)); ax[0].plot(0, 0, "k*", ms=12)
ax[0].add_patch(Rectangle((0, 0), 500, 500, fill=False, ec="#1f77b4", lw=2)); ax[0].set_xlim(-1010, 1010); ax[0].set_ylim(-1010, 1010); ax[0].set_aspect("equal"); ax[0].set_title("전체 (2 m × 2 m, 정사각 8 cm 셀, 노치 약 %d m)" % round(sum(np.hypot(s[1][0] - s[0][0], s[1][1] - s[0][1]) for s in segs) / 1000))
ax[1].add_collection(LineCollection([[s[0], s[1]] for s in segs], colors="#D62728", linewidths=1.6)); ax[1].add_patch(Circle((0, 0), R_C, fill=True, fc="#BDBDBD", ec="#222", ls="--", lw=1.4, alpha=.6))
ax[1].plot(0, 0, "k*", ms=16); ax[1].set_xlim(0, 500); ax[1].set_ylim(0, 500); ax[1].set_aspect("equal"); ax[1].set_title("확대 (파란 사각형 영역): 셀 8 cm, 회색 = 분쇄 코어(반경 %.0f mm)" % R_C)
ax[1].annotate("", xy=(400, 120), xytext=(320, 120), arrowprops=dict(arrowstyle="<->", color="k")); ax[1].text(360, 135, "8 cm", ha="center", fontsize=11)
fig.suptitle("미세 셀 설계 — 정사각격자 8 cm (실험판 80 mm에는 3.2 mm 셀), 노치 깊이 2.4–2.5 mm", fontsize=13); plt.tight_layout(); plt.savefig(FIG / "viz5_fine_cell_design.png", dpi=110); plt.close()

# ---------- 그림 6: 파편화 단계 (8 cm vs 절벽 11 cm) ----------
rowsd = [("정사각 8 cm 셀 (권장)", 80.0), ("정사각 11 cm 셀 (절벽 예시)", 110.0)]; stages = ["① 충돌: 분쇄 코어", "② 노치선 균열", "③ 셀 분리 (셀마다 색)", "④ 크기 등급별 지도"]
fig, ax = plt.subplots(2, 4, figsize=(17, 8.8))
for i, (nm, d) in enumerate(rowsd):
    sp = mk("square_grid", {"spacing_mm": d}, 10.0, 1); pts = sp.points_mm; lab, comp, core = realize(sp, 0.8, np.random.default_rng(stable_seed("fs", nm)))
    ne = sp.edges[sp.is_notch]
    for j in range(4):
        a_ = ax[i, j]; a_.set_xlim(-1030, 1030); a_.set_ylim(-1030, 1030); a_.set_aspect("equal"); a_.set_xticks([]); a_.set_yticks([])
        if j == 0:
            c = np.where(core, C_CORE, "#E6E6E6")
        elif j == 1:
            c = np.where(core, C_CORE, "#E6E6E6")
        elif j == 2:
            rs = np.random.default_rng(5); colr = {k: rs.uniform(0.1, 0.9, 3) for k in comp}
            c = np.array([colr[l] if (l in comp and comp[l]["ok"]) else np.array([0.82, 0.82, 0.82]) for l in lab]); c[core] = [0.33, 0.33, 0.33]
        else:
            c = np.array([cls(comp[l]["L"]) if (l in comp and comp[l]["ok"]) else C_NAT for l in lab], dtype=object); c[core] = C_CORE
        a_.scatter(pts[:, 0], pts[:, 1], s=1.1, c=list(c) if j in (0, 1, 3) else c, linewidths=0)
        if j == 1: a_.add_collection(LineCollection([[pts[u], pts[v]] for u, v in ne[::3]], colors="#D62728", linewidths=0.4))
        if i == 0: a_.set_title(stages[j], fontsize=11)
    ok = [v["L"] for v in comp.values() if v["ok"]]; n10 = sum(1 for L in ok if L >= 0.1)
    ax[i, 0].set_ylabel(nm, fontsize=11); ax[i, 3].text(0, -1010, f"온전한 셀 {len(ok)}개 중 10 cm 이상 {n10}개", ha="center", va="bottom", fontsize=9, bbox=dict(fc="white", ec="none", alpha=.85))
fig.legend(handles=[Patch(fc=C_SML, label="10 cm 미만 셀 (10 cm급 아님)"), Patch(fc=C_TRG, label="10 cm–1 m (10 cm급)"), Patch(fc=C_NAT, label="자연 파쇄 영역"), Patch(fc=C_CORE, label="분쇄 코어")], loc="lower center", ncol=4, fontsize=10)
fig.suptitle("미세 셀의 파편화 단계 — 셀이 10 cm를 넘으면 모든 셀이 10 cm급이 된다 (η = 0.8, 지름 7 cm, 10 km/s)", fontsize=13); plt.tight_layout(rect=[0, 0.04, 1, 0.96]); plt.savefig(FIG / "viz6_fine_cell_storyboard.png", dpi=100); plt.close()

# ---------- 그림 7: 10 cm 절벽 + eta 민감도 ----------
ctl_specs = [mk("control", {}, 20.0, r) for r in range(4)]; res = []
def n10(sp, eta, seed):
    r = run_catastrophic(sp, contact=contact, KE_J=KE, panel_mass_kg=PM, eta_joint=eta, b=B, rng=np.random.default_rng(seed)); cl, Lm = r["cells_L"], r["Lmax"]
    return (cl >= 0.1).sum() + natural_count_above(Lm, 0.1)
ctl = {eta: np.mean([n10(sp, eta, stable_seed("c", eta, i)) for i, sp in enumerate(ctl_specs)]) for eta in [0.5, 0.8, 0.95]}
for d in [60, 70, 80, 90, 100, 110, 130, 160, 200]:
    specs = [mk("square_grid", {"spacing_mm": float(d)}, 10.0, r) for r in range(4)]
    for eta in [0.5, 0.8, 0.95]:
        v = np.mean([n10(sp, eta, stable_seed("d", d, eta, i)) for i, sp in enumerate(specs)])
        res.append(dict(cell_mm=d, eta=eta, N_ge_10cm=v, vs_control_pct=(v / ctl[eta] - 1) * 100))
cd = pd.DataFrame(res); cd.round(2).to_csv(OUT / "cat_H_cell_size_cliff.csv", index=False, encoding="utf-8-sig")
G = pd.read_csv(OUT / "cat_G_efficiency_fine_cells.csv")
fig, ax = plt.subplots(1, 2, figsize=(14, 5.4)); cc = {0.5: "#9467BD", 0.8: "#378ADD", 0.95: "#2CA02C"}
for eta in [0.5, 0.8, 0.95]:
    g = cd[cd.eta == eta]; ax[0].semilogy(g.cell_mm / 10, np.maximum(g.N_ge_10cm, 1), "o-", color=cc[eta], label=f"η = {eta}")
    ax[0].axhline(ctl[eta], color=cc[eta], ls=":", lw=1)
ax[0].axvline(10, color="k", ls="--", lw=1); ax[0].text(10.2, 200, "10 cm 절벽", fontsize=10)
ax[0].set_xlabel("정사각격자 셀 크기 [cm]"); ax[0].set_ylabel("10 cm 이상 파편 수 (샷당)"); ax[0].set_title("셀 크기에 따른 10 cm급 파편 수 (점선 = 대조군)"); ax[0].grid(alpha=.3, which="both"); ax[0].legend(fontsize=9)
names = ["다트보드 S6R2(기존 ①)", "정사각 9 cm", "정사각 8 cm", "삼각 선간격 12 cm"]; x = np.arange(len(names)); w = 0.26
for k, eta in enumerate([0.5, 0.8, 0.95]):
    vals = [G[(G.design == n) & (G.eta == eta)].N_ge_10cm_vs_ctl_pct.iloc[0] for n in names]; ax[1].bar(x + (k - 1) * w, vals, w, color=cc[eta], label=f"η = {eta}")
    for xi, v in zip(x, vals): ax[1].text(xi + (k - 1) * w, v - 4, f"{v:.0f}", ha="center", va="top", fontsize=8)
ax[1].axhline(0, color="k", lw=1); ax[1].axhline(-88, color="#555", ls=":", lw=1); ax[1].text(3.45, -86, "이론 하한 −88 %", ha="right", fontsize=8); ax[1].set_ylim(-100, 5)
ax[1].set_xticks(x); ax[1].set_xticklabels(["다트보드 6·2\n(기존 ①)", "정사각 9 cm", "정사각 8 cm", "삼각 12 cm"], fontsize=9); ax[1].set_ylabel("10 cm 이상 파편 수 변화 (대조군 대비 %)"); ax[1].set_title("η가 지배적: 같은 설계에서 η만 올려도 크게 개선"); ax[1].legend(fontsize=9, loc="upper center", bbox_to_anchor=(0.5, -0.16), ncol=3)
plt.tight_layout(); plt.savefig(FIG / "viz7_cliff_and_eta.png", dpi=115); plt.close()
print(cd[cd.eta == 0.8].round(0).to_string(index=False))
