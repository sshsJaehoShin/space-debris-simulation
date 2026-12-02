# -*- coding: utf-8 -*-
"""선택한 노치 설계 3종의 설계도·파편화 단계·크기 비교 그림 (파국 영역, 철 구 지름 7 cm, 10 km/s, 2 m 패널)."""
from pathlib import Path
import numpy as np, scipy.sparse as sp_
from scipy.sparse.csgraph import connected_components
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.collections import LineCollection
from matplotlib.patches import Rectangle, Circle, Patch
from fracsim.mesh import build_specimen
from fracsim.catastrophic import run_catastrophic, natural_count_above, natural_lmax
from fracsim.fracture import crush_radius_mm, _pulverize_core
from fracsim.seeding import stable_seed
from fracsim.kfont import set_korean_font
from fracsim import material as mat
set_korean_font(plt)
ROOT = Path(__file__).resolve().parent; FIG = ROOT / "outputs"
AL, C_AL, RHO, RHO_P = mat.AL6061, mat.AL6061_SOUND_SPEED, 2700.0, 7850.0
PANEL, T, MESH, B, ETA = 2000.0, 3.0, 20.0, 1.71, 0.8
PM = (PANEL / 1000) ** 2 * T * 1e-3 * RHO; tm = T * 1e-3; AREA_M2 = (PANEL / 1000) ** 2
a = 0.035; KE = 0.5 * RHO_P * 4 / 3 * np.pi * a ** 3 * 1e8; contact = mat.shock_impact(1e4, a, AL, C_AL)
R_C = crush_radius_mm(contact, AL.sigma_f, 2.5)
DES = [("① 트리거 최소형", "스포크 6 · 링 2", {"n_spokes": 6, "n_rings": 2}),
       ("② 큰 조각 억제형", "스포크 4 · 링 3", {"n_spokes": 4, "n_rings": 3}),
       ("③ 가정 강건·단순형", "스포크 5 · 링 1", {"n_spokes": 5, "n_rings": 1})]
C_SRC, C_TRG, C_SML, C_NAT, C_CORE = "#D62728", "#FF7F0E", "#2CA02C", "#BDBDBD", "#555555"
def cls_color(L_m): return C_SRC if L_m >= 1.0 else (C_TRG if L_m >= 0.1 else C_SML)

def make_spec(pat, kw, seed=0, offset=(0.0, 0.0)):
    rng = np.random.default_rng(stable_seed("viz", pat, repr(kw), seed))
    return build_specimen(pat, size_mm=PANEL, thickness_mm=T, mesh_spacing_mm=MESH, notch_tol_mm=0.15 * MESH, boundary_margin_mm=100.0,
                          impact_offset_mm=offset, rng=rng, pattern_kwargs=kw, notch_mode="cross")
def realize(sp, eta, rng):
    puls = _pulverize_core(sp, R_C); active = ~puls & ~sp.is_notch; e = sp.edges[active]; n = sp.n_nodes
    g = sp_.coo_matrix((np.ones(len(e) * 2), (np.r_[e[:, 0], e[:, 1]], np.r_[e[:, 1], e[:, 0]])), shape=(n, n)); _, lab = connected_components(g, directed=False)
    impact = sp.points_mm[sp.source_node]; core = np.linalg.norm(sp.points_mm - impact, axis=1) <= R_C; apn = PANEL ** 2 / n
    comp = {}
    for c in np.unique(lab):
        ids = np.where(lab == c)[0]
        if core[ids].all(): continue
        L = np.sqrt(len(ids) * apn)
        comp[c] = dict(L=L * 1e-3, ok=bool(L >= 50 and rng.random() < eta))
    return lab, comp, core

# ======================= 그림 1: 설계도 =======================
fig, ax = plt.subplots(1, 3, figsize=(17, 6.4))
for a_, (name, sub, kw) in zip(ax, DES):
    segs = __import__("fracsim.geometry", fromlist=["x"]).build_pattern("dartboard", PANEL, **kw)
    a_.add_collection(LineCollection([[s[0], s[1]] for s in segs], colors="#D62728", linewidths=2.2))
    a_.add_patch(Rectangle((-1000, -1000), 2000, 2000, fill=False, ec="k", lw=1.5)); a_.add_patch(Circle((0, 0), R_C, fill=True, fc="#BDBDBD", ec="#555", ls="--", alpha=.55))
    a_.plot(0, 0, "k*", ms=16)
    for k in range(1, kw["n_rings"] + 1):
        r = 1000 * k / (kw["n_rings"] + 1); a_.text(r * 0.707 + 25, -r * 0.707 - 25, f"R{r:.0f} mm\n(실험판 {r/25:.1f} mm)", fontsize=8, color="#7a1010", va="top")
    ang = 360 / kw["n_spokes"]; a_.annotate("", xy=(520 * np.cos(np.radians(ang)), 520 * np.sin(np.radians(ang))), xytext=(520, 0), arrowprops=dict(arrowstyle="<->", color="k"))
    a_.text(560, 120, f"{ang:g}°", fontsize=10)
    a_.set_xlim(-1060, 1060); a_.set_ylim(-1130, 1060); a_.set_aspect("equal"); a_.set_xticks([-1000, 0, 1000]); a_.set_yticks([-1000, 0, 1000]); a_.tick_params(labelsize=8)
    a_.set_title(f"{name}  —  다트보드 {sub}", fontsize=12)
    a_.text(0, -1100, "붉은 선 = 노치(깊이 2.4–2.5 mm, 판 3 mm) · 회색 원 = 분쇄 코어(반경 %.0f mm) · ★ 충돌점" % R_C, ha="center", fontsize=8)
fig.suptitle("선택한 노치 설계 3종 — 2 m × 2 m Al 패널 (80 mm 실험판은 모든 치수 ÷ 25)", fontsize=13); plt.tight_layout(); plt.savefig(FIG / "viz1_design_drawings.png", dpi=110); plt.close()

# ======================= 그림 2: 파편화 단계 =======================
stages = ["① 충돌: 분쇄 코어 형성", "② 노치선 균열 전파", "③ 셀 분리 (셀마다 색)", "④ 최종: 크기 등급별 지도"]
fig, ax = plt.subplots(3, 4, figsize=(17, 13)); summary = {}
for i, (name, sub, kw) in enumerate(DES):
    sp = make_spec("dartboard", kw, seed=1); pts = sp.points_mm; rng = np.random.default_rng(stable_seed("viz2", name))
    lab, comp, core = realize(sp, ETA, rng)
    notch_e = sp.edges[sp.is_notch]
    for j in range(4):
        a_ = ax[i, j]; a_.set_xlim(-1030, 1030); a_.set_ylim(-1030, 1030); a_.set_aspect("equal"); a_.set_xticks([]); a_.set_yticks([])
        base = np.full(len(pts), "#E3E3E3", dtype=object)
        if j == 0:
            base[core] = C_CORE; a_.scatter(pts[:, 0], pts[:, 1], s=3.2, c=list(base), linewidths=0)
        elif j == 1:
            a_.scatter(pts[:, 0], pts[:, 1], s=2.5, c=list(base), linewidths=0); a_.scatter(pts[core, 0], pts[core, 1], s=3.2, c=C_CORE, linewidths=0)
            a_.add_collection(LineCollection([[pts[u], pts[v]] for u, v in notch_e], colors="#D62728", linewidths=0.9))
        elif j == 2:
            rs = np.random.default_rng(3); col = {}
            for c in comp: col[c] = rs.uniform(0.15, 0.9, 3)
            cc = np.array([col.get(l, np.array([0.8, 0.8, 0.8])) if comp.get(l, {}).get("ok", False) else np.array([0.82, 0.82, 0.82]) for l in lab]); cc[core] = [0.33, 0.33, 0.33]
            a_.scatter(pts[:, 0], pts[:, 1], s=3.2, c=cc, linewidths=0)
        else:
            cc = np.array([cls_color(comp[l]["L"]) if (l in comp and comp[l]["ok"]) else C_NAT for l in lab], dtype=object); cc[core] = C_CORE
            a_.scatter(pts[:, 0], pts[:, 1], s=3.2, c=list(cc), linewidths=0)
        if i == 0: a_.set_title(stages[j], fontsize=11)
    ok = [v["L"] for v in comp.values() if v["ok"]]; nsrc = sum(1 for L in ok if L >= 1.0); ntrg = sum(1 for L in ok if 0.1 <= L < 1.0)
    r = run_catastrophic(sp, contact=contact, KE_J=KE, panel_mass_kg=PM, eta_joint=ETA, b=B, rng=np.random.default_rng(stable_seed("viz3", name)))
    ax[i, 0].set_ylabel(f"{name}\n{sub}", fontsize=11)
    ax[i, 3].text(0, -1000, f"온전한 셀 {len(ok)}개 (1 m 이상 {nsrc}, 10 cm–1 m {ntrg})  ·  회색 = 자연 파쇄 영역", ha="center", va="bottom", fontsize=8.5, bbox=dict(fc="white", ec="none", alpha=.8))
    summary[name] = r
fig.legend(handles=[Patch(fc=C_SRC, label="1 m 이상 (질량 공급원)"), Patch(fc=C_TRG, label="10 cm–1 m (트리거 구간)"), Patch(fc=C_NAT, label="자연 파쇄 영역 (접합부 실패 셀 + 조각)"), Patch(fc=C_CORE, label="분쇄 코어")],
           loc="lower center", ncol=4, fontsize=10)
fig.suptitle("파편화 과정 (단계 개념도 · 준정적 모델이라 시간 해상은 아님)  —  철 구 지름 7 cm, 10 km/s, η = 0.8", fontsize=13); plt.tight_layout(rect=[0, 0.03, 1, 0.97]); plt.savefig(FIG / "viz2_fragmentation_storyboard.png", dpi=100); plt.close()

# ======================= 그림 3: 파편 크기 비교 (면적 환산 트리맵) =======================
def treemap(ax_, items, title, extra):
    ax_.set_xlim(0, 2); ax_.set_ylim(0, 2); ax_.set_aspect("equal"); ax_.set_xticks([]); ax_.set_yticks([]); ax_.add_patch(Rectangle((0, 0), 2, 2, fc=C_NAT, ec="k", lw=1.2, alpha=0.55))
    x = y = sh = 0.0; placed = 0
    for L in sorted(items, reverse=True):
        if sh == 0: sh = L
        if x + L > 2.0: x, y, sh = 0.0, y + sh, L
        if y + L > 2.0: continue
        ax_.add_patch(Rectangle((x, y), L, L, fc=cls_color(L), ec="white", lw=0.6)); x += L; placed += 1
    ax_.set_title(title, fontsize=11); ax_.text(1, -0.06, extra, ha="center", va="top", fontsize=9)
cases = [("대조군 (노치 없음)", "control", {}, None)] + [(f"{n}\n{s}", "dartboard", kw, n) for n, s, kw in DES]
fig, ax = plt.subplots(1, 4, figsize=(18, 5.6)); curves = {}; Lg = np.logspace(-3, np.log10(2.0), 70); stat = {}
for a_, (title, pat, kw, key) in zip(ax, cases):
    rr = []
    for rep in range(8):
        sp = make_spec(pat, kw, seed=rep, offset=tuple(np.random.default_rng(stable_seed("o", rep)).normal(0, 37.5, 2)))
        rr.append(run_catastrophic(sp, contact=contact, KE_J=KE, panel_mass_kg=PM, eta_joint=ETA, b=B, rng=np.random.default_rng(stable_seed("tm", title, rep))))
    curves[title] = np.mean([[(r["cells_L"] >= L).sum() + natural_count_above(r["Lmax"], L, B) for L in Lg] for r in rr], axis=0)
    r0 = rr[0]; cl = r0["cells_L"]; Lm = r0["Lmax"]; nat_n = int(natural_count_above(Lm, 0.1, B)); nat = [Lm * k ** (-1 / B) for k in range(1, nat_n + 1)]
    items = list(cl) + nat; ntrg = sum(1 for L in items if 0.1 <= L < 1.0); nsrc = sum(1 for L in items if L >= 1.0)
    N1 = np.mean([r["N_ge_1cm"] for r in rr]); stat[title] = (ntrg, nsrc, N1)
    treemap(a_, items, title, f"대표 1샷 — 10 cm–1 m: {ntrg}개 · 1 m 이상: {nsrc}개\n1 cm 이상 총 {N1:,.0f}개 (8회 평균)")
fig.legend(handles=[Patch(fc=C_SRC, label="1 m 이상"), Patch(fc=C_TRG, label="10 cm–1 m (트리거 구간)"), Patch(fc=C_NAT, label="10 cm 미만 파편이 차지하는 면적")], loc="lower center", ncol=3, fontsize=10, bbox_to_anchor=(0.5, 0.0))
fig.suptitle("파편 크기별 면적 지도 — 각 파편을 정사각형(면적 = L²)으로 환산해 2 m 패널 면적에 배치한 개념도", fontsize=13); plt.tight_layout(rect=[0, 0.12, 1, 0.95]); plt.savefig(FIG / "viz3_size_treemap.png", dpi=105); plt.close()

# ======================= 그림 4: 누적 크기분포 =======================
fig, ax = plt.subplots(figsize=(8.6, 6)); cc_ = ["#555555", "#378ADD", "#D4537E", "#639922"]
for (title, *_), col in zip(cases, cc_): ax.loglog(Lg * 100, np.maximum(curves[title], 1e-2), "-", lw=2.2, color=col, label=title.replace("\n", " · "))
ax.axvspan(10, 100, color=C_TRG, alpha=0.12); ax.text(12, 4e4, "트리거 구간\n10 cm–1 m", fontsize=9); ax.axvspan(100, 200, color=C_SRC, alpha=0.10); ax.text(105, 4e4, "1 m 이상", fontsize=9)
ax.set_ylim(0.3, 1e6); ax.set_xlabel("파편 특성길이 L [cm]"); ax.set_ylabel("N(>L)  (샷당)"); ax.set_title("누적 크기분포: 대조군 대 노치 설계 3종 (8회 평균)"); ax.grid(alpha=.3, which="both"); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIG / "viz4_cumulative.png", dpi=120); plt.close()
for k, v in stat.items(): print(k.replace("\n", " "), v)
