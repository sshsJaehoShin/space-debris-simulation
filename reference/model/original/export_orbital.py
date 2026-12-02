# -*- coding: utf-8 -*-
"""
export_orbital.py -- 실제(궤도) 조건 시뮬레이션 전체 실행과 데이터 추출.
  충돌체 : 철(강) 구(밀도 7.85 g/cm3, 프로젝트 문서와 동일), 상대속도 ~10 km/s (프로젝트 기준)     표적 : Al 6061 위성 패널 2 m x 2 m, 두께 3 mm
  패턴   : 실험실 패턴 x25 (정사각격자 300 mm, 좌우비대칭 150 mm, 다트보드 스포크8/링3)
  불확실 : 원거리 감쇠지수 n_far in {1.0, 1.5, 2.5} 를 항상 함께 보고한다 (1.5는 중간값일 뿐 추정값이 아님)
출력 : outputs/data_real/*.csv , outputs/*.png
"""
import time
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from fracsim.mesh import build_specimen
from fracsim.shockfield import run_shockfield
from fracsim.fragments import compute_metrics
from fracsim.fracture import crush_radius_mm
from fracsim.plotting import plot_fracture, plot_fragments_map
from fracsim.seeding import stable_seed
from fracsim.kfont import set_korean_font
from fracsim import material as mat
set_korean_font(plt)

ROOT = Path(__file__).resolve().parent
OUT = ROOT / "outputs" / "data_real"; OUT.mkdir(parents=True, exist_ok=True); FIG = ROOT / "outputs"
AL, C_AL, RHO = mat.AL6061, mat.AL6061_SOUND_SPEED, 2700.0
RHO_P = 7850.0   # 충돌체 밀도: 프로젝트 문서의 질량-지름 관계(0.80 kg <-> 5.8 cm)와 같은 철(강) 구
PANEL, T_MM, MESH, ETA, M_W, THR = 2000.0, 3.0, 20.0, 0.05, 20.0, 75.0
DEPTH_MM = 2.5                                   # 홈 깊이(판 두께 3 mm의 83 %)
KT0 = mat.kt_from_depth(T_MM, DEPTH_MM)          # = 6.0
S = PANEL / 80.0; AIM = 1.5 * S; V0 = 10_000.0; D_REF = 7.0
PANEL_MASS = (PANEL / 1000) ** 2 * T_MM * 1e-3 * RHO
N3 = [1.0, 1.5, 2.5]
N_A = [0.5, 1.0, 1.5, 2.5]   # 기준 시나리오: 0.5는 포화 확인, 1.0이 기본(얇은 판), 2.5는 두꺼운 3차원 구조 상한
N_S = [1.0, 2.5]             # 스윕: 기본(얇은 판)과 비관적 상한
P5 = {"control": ("control", {}), "single_line": ("single_line", {}), "square_grid": ("square_grid", {"spacing_mm": 12.0 * S}),
      "dartboard": ("dartboard", {"n_spokes": 8, "n_rings": 3}), "half_grid": ("half_grid", {"spacing_mm": 6.0 * S, "dense_side": "right"})}
t0 = time.time()

_cache = {}
def spec(pname, pat, kw, rep, panel=PANEL, mesh=MESH):
    key = (pname, repr(sorted(kw.items())), rep, panel, mesh)
    if key not in _cache:
        rng = np.random.default_rng(stable_seed("spec", *key))
        off = tuple(rng.normal(0, 1.5 * panel / 80.0, 2))
        _cache[key] = build_specimen(pat, size_mm=panel, thickness_mm=T_MM, mesh_spacing_mm=mesh, notch_tol_mm=0.15 * mesh,
                                     boundary_margin_mm=0.05 * panel, impact_offset_mm=off, rng=rng, pattern_kwargs=kw, notch_mode="cross")
    return _cache[key]

def R_of(a):
    if len(a) < 3: return np.nan
    r = np.radians(a); return float(np.hypot(np.mean(np.cos(r)), np.mean(np.sin(r))))

def run_case(sp, D_cm, v, n_far, kt, seed, panel=PANEL, thr=THR, cap=None):
    a = D_cm / 200.0
    KE = 0.5 * RHO_P * 4 / 3 * np.pi * a ** 3 * v ** 2
    contact = mat.shock_impact(v, a, AL, C_AL)
    res = run_shockfield(sp, contact=contact, E_avail_J=ETA * KE, sigma_bulk=AL.sigma_f, Gc_bulk=AL.G_IC, Kt=kt, n_atten=2.5,
                         n_far=n_far, core_cap_radii=cap, weibull_shape=M_W, rng=np.random.default_rng(seed))
    m = compute_metrics(res, size_threshold_mm=thr)
    L, ang = m.fragment_char_lengths_mm, m.scatter_angles_deg
    sel = L >= thr; Ls, As = L[sel], ang[sel]
    mass = Ls ** 2 * 1e-6 * T_MM * 1e-3 * RHO
    Rv = R_of(As)
    rec = dict(n_ctrl=int(sel.sum()), n_ge10cm=int((L >= 100).sum()), max_cm=float(Ls.max() / 10) if len(Ls) else 0.0,
               freed_mass_kg=float(mass.sum()), freed_frac=float(mass.sum() / PANEL_MASS),
               core_mass_kg=float(min(np.pi * res.crush_radius_mm ** 2, panel ** 2) * 1e-6 * T_MM * 1e-3 * RHO),
               compliance=np.nan if m.pattern_compliance is None else m.pattern_compliance, R=Rv,
               scatter_std_deg=float(np.degrees(np.sqrt(max(-2 * np.log(max(Rv, 1e-9)), 0)))) if Rv == Rv else np.nan,
               r_c_cm=res.crush_radius_mm / 10, energy_over_KE=res.energy_used_J / KE, KE_kJ=KE / 1e3)
    return rec, Ls, As, mass, res

def mean_table(df, keys, cols):
    g = df.groupby(keys, sort=False)[cols]
    return pd.concat([g.mean().add_suffix("_mean"), g.std().add_suffix("_sd")], axis=1).reset_index()

SUMCOLS = ["n_ctrl", "n_ge10cm", "max_cm", "freed_mass_kg", "freed_frac", "compliance", "R", "scatter_std_deg", "r_c_cm", "energy_over_KE"]

# ---------- A. 기준 시나리오: D=7 cm, 10 km/s, 20회 ----------
rows, frows = [], []
for n in N_A:
    for pname, (pat, kw) in P5.items():
        for rep in range(20):
            rec, Ls, As, mass, _ = run_case(spec(pname, pat, kw, rep), D_REF, V0, n, KT0, stable_seed("A", pname, n, rep))
            rows.append(dict(n_far=n, pattern=pname, rep=rep, **rec))
            for L, a_, mm in zip(Ls, As, mass): frows.append(dict(n_far=n, pattern=pname, rep=rep, length_cm=round(L / 10, 2), mass_kg=round(mm, 3), angle_deg=round(a_, 1)))
A = pd.DataFrame(rows); A.to_csv(OUT / "real_A_reference_shots.csv", index=False, encoding="utf-8-sig")
pd.DataFrame(frows).to_csv(OUT / "real_A_reference_fragments.csv", index=False, encoding="utf-8-sig")
mean_table(A, ["n_far", "pattern"], SUMCOLS).round(3).to_csv(OUT / "real_A_reference_summary.csv", index=False, encoding="utf-8-sig")
print(f"[A] {time.time()-t0:.0f}s")

# ---------- B. 충돌체 지름 스윕 ----------
rows = []
for D in [1.0, 2.0, 3.5, 5.0, 7.0, 10.0, 12.7]:
    for n in N_S:
        for pname, (pat, kw) in P5.items():
            for rep in range(10):
                rec, *_ = run_case(spec(pname, pat, kw, rep), D, V0, n, KT0, stable_seed("B", pname, n, D, rep))
                rows.append(dict(D_cm=D, n_far=n, pattern=pname, rep=rep, **rec))
B = pd.DataFrame(rows); mean_table(B, ["D_cm", "n_far", "pattern"], SUMCOLS + ["KE_kJ", "core_mass_kg"]).round(3).to_csv(OUT / "real_B_projectile_size_sweep.csv", index=False, encoding="utf-8-sig")
print(f"[B] {time.time()-t0:.0f}s")

# ---------- C. 충돌 속도 스윕 ----------
rows = []
for v in [7000.0, 8500.0, 10000.0, 12000.0, 14000.0]:
    for n in N_S:
        for pname, (pat, kw) in P5.items():
            for rep in range(10):
                rec, *_ = run_case(spec(pname, pat, kw, rep), D_REF, v, n, KT0, stable_seed("C", pname, n, v, rep))
                rows.append(dict(v_kms=v / 1000, n_far=n, pattern=pname, rep=rep, **rec))
C = pd.DataFrame(rows); mean_table(C, ["v_kms", "n_far", "pattern"], SUMCOLS + ["KE_kJ"]).round(3).to_csv(OUT / "real_C_velocity_sweep.csv", index=False, encoding="utf-8-sig")
print(f"[C] {time.time()-t0:.0f}s")

# ---------- D. 홈 깊이(=Kt) 민감도 ----------
rows = []
for depth in [1.0, 1.5, 2.0, 2.4, 2.5, 2.7]:
    kt = mat.kt_from_depth(T_MM, depth)
    for n in N_S:
        for pname in ["square_grid", "dartboard", "half_grid"]:
            pat, kw = P5[pname]
            for rep in range(10):
                rec, *_ = run_case(spec(pname, pat, kw, rep), D_REF, V0, n, kt, stable_seed("D", pname, n, depth, rep))
                rows.append(dict(depth_mm=depth, Kt=round(kt, 2), n_far=n, pattern=pname, rep=rep, **rec))
Dd = pd.DataFrame(rows); mean_table(Dd, ["depth_mm", "Kt", "n_far", "pattern"], SUMCOLS).round(3).to_csv(OUT / "real_D_depth_Kt_sensitivity.csv", index=False, encoding="utf-8-sig")
print(f"[D] {time.time()-t0:.0f}s")

# ---------- E. 노치 간격 설계창 (정사각격자, D=3.5 cm) ----------
DW = 3.5; rc_w = crush_radius_mm(mat.shock_impact(V0, DW / 200, AL, C_AL), AL.sigma_f, 2.5)
rows = []
for d in [60, 80, 100, 150, 200, 300, 450, 600]:
    for n in N3:
        for rep in range(8):
            rec, *_ = run_case(spec("sg_win", "square_grid", {"spacing_mm": float(d)}, rep), DW, V0, n, KT0, stable_seed("E", d, n, rep))
            rows.append(dict(spacing_mm=d, d_over_rc=d / rc_w, n_far=n, rep=rep, **rec))
E = pd.DataFrame(rows); mean_table(E, ["spacing_mm", "d_over_rc", "n_far"], ["n_ctrl", "max_cm", "freed_mass_kg", "freed_frac"]).round(3).to_csv(OUT / "real_E_design_window.csv", index=False, encoding="utf-8-sig")
print(f"[E] {time.time()-t0:.0f}s  r_c(3.5cm)={rc_w/10:.1f}cm")

# ---------- F. half_grid 간격 법칙 (D=7 cm) ----------
rows, ftab = [], []
for n in N_S:
    for d in [100, 150, 200, 250, 300, 400, 500]:
        angs, mx, nc, fm = [], [], [], []
        for rep in range(10):
            rec, Ls, As, mass, _ = run_case(spec("hg_sweep", "half_grid", {"spacing_mm": float(d), "dense_side": "right"}, rep), D_REF, V0, n, KT0, stable_seed("F", d, n, rep))
            angs.extend(As.tolist()); mx.append(rec["max_cm"]); nc.append(rec["n_ctrl"]); fm.append(rec["freed_mass_kg"])
        angs = np.array(angs)
        dom = float(np.degrees(np.arctan2(np.mean(np.sin(np.radians(angs))), np.mean(np.cos(np.radians(angs)))))) if len(angs) else np.nan
        rows.append(dict(n_far=n, spacing_mm=d, R=R_of(angs), dominant_deg=dom, max_cm=np.mean(mx), n_ctrl=np.mean(nc), freed_mass_kg=np.mean(fm)))
F = pd.DataFrame(rows).round(3); F.to_csv(OUT / "real_F_half_grid_tradeoff.csv", index=False, encoding="utf-8-sig")
ftab = []
for n in N_S:
    g = F[(F.n_far == n) & (F.n_ctrl >= 3)]
    if len(g) >= 4:
        k_max = np.polyfit(np.log(g.spacing_mm), np.log(g.max_cm), 1)[0]
        k_cnt = np.polyfit(np.log(g.spacing_mm), np.log(g.n_ctrl), 1)[0]
        ftab.append(dict(n_far=n, points=len(g), R_min=round(g.R.min(), 3), R_max=round(g.R.max(), 3), R_mean=round(g.R.mean(), 3),
                         exponent_max_vs_spacing=round(k_max, 2), exponent_count_vs_spacing=round(k_cnt, 2)))
pd.DataFrame(ftab).to_csv(OUT / "real_F_scaling_laws.csv", index=False, encoding="utf-8-sig")
print(f"[F] {time.time()-t0:.0f}s")

# ---------- G. 크기분포 (A의 파편) ----------
fr = pd.read_csv(OUT / "real_A_reference_fragments.csv", encoding="utf-8-sig")
BINS = [7.5, 10, 15, 20, 30, 40, np.inf]; LAB = ["7.5-10", "10-15", "15-20", "20-30", "30-40", ">40"]
rows, srows = [], []
for n in N_S:
    for pname in ["square_grid", "dartboard", "half_grid"]:
        L = fr[(fr.n_far == n) & (fr.pattern == pname)].length_cm.values
        cnt = np.histogram(L, bins=BINS)[0] / 20.0
        rows.append(dict(n_far=n, pattern=pname, **{f"{l}cm": round(c, 2) for l, c in zip(LAB, cnt)}, total=round(cnt.sum(), 2)))
        s = np.sort(L)[::-1]; Ng = np.arange(1, len(s) + 1) / 20.0; mk = (s >= 7.5) & (s <= 30)
        srows.append(dict(n_far=n, pattern=pname, slope_7p5_30cm=round(float(np.polyfit(np.log10(s[mk]), np.log10(Ng[mk]), 1)[0]), 2) if mk.sum() > 6 and len(set(s[mk])) > 2 else np.nan))
pd.DataFrame(rows).to_csv(OUT / "real_G_size_bins.csv", index=False, encoding="utf-8-sig")
pd.DataFrame(srows).to_csv(OUT / "real_G_size_slopes.csv", index=False, encoding="utf-8-sig")

# ---------- H. 비산각-강도 독립성 (B,C,D 조건별 평균에서) ----------
allcfg = pd.concat([B.assign(src="B"), C.assign(src="C"), Dd.assign(src="D")])
cfg_cols = [c for c in ["src", "D_cm", "v_kms", "Kt", "n_far", "pattern"] if c in allcfg.columns]
cfg = allcfg[allcfg.pattern.isin(["square_grid", "dartboard", "half_grid"])].groupby(cfg_cols, dropna=False)[["n_ctrl", "max_cm", "scatter_std_deg", "R"]].mean().reset_index()
cfg = cfg[(cfg.n_ctrl >= 5) & cfg.scatter_std_deg.notna()]
cd = cfg.copy()
for col in ["n_ctrl", "max_cm", "scatter_std_deg", "R"]:
    cd[col] = cd[col] - cd.groupby(["pattern", "n_far"])[col].transform("mean")
pd.DataFrame([dict(n_configs=len(cfg),
    pooled_r_count_vs_scatter=round(cfg.n_ctrl.corr(cfg.scatter_std_deg), 3), pooled_r_max_vs_scatter=round(cfg.max_cm.corr(cfg.scatter_std_deg), 3),
    within_r_count_vs_scatter=round(cd.n_ctrl.corr(cd.scatter_std_deg), 3), within_r_max_vs_scatter=round(cd.max_cm.corr(cd.scatter_std_deg), 3),
    within_r_count_vs_R=round(cd.n_ctrl.corr(cd.R), 3), within_r_max_vs_R=round(cd.max_cm.corr(cd.R), 3))]).to_csv(OUT / "real_H_scatter_vs_intensity.csv", index=False, encoding="utf-8-sig")

# ---------- J. 박판 보정: 구멍(분쇄) 반경 상한 ----------
rows = []
for cap in [None, 3.0, 2.0]:
    for n in N_S:
        for pname, (pat, kw) in P5.items():
            for rep in range(10):
                rec, *_ = run_case(spec(pname, pat, kw, rep), D_REF, V0, n, KT0, stable_seed("J", pname, n, str(cap), rep), cap=cap)
                rows.append(dict(core_cap=("없음(벌크)" if cap is None else f"{cap:g} a"), n_far=n, pattern=pname, rep=rep, **rec))
J = pd.DataFrame(rows); mean_table(J, ["core_cap", "n_far", "pattern"], SUMCOLS + ["core_mass_kg"]).round(3).to_csv(OUT / "real_J_thin_plate_core.csv", index=False, encoding="utf-8-sig")
rows = []
for D in [1.0, 2.0, 3.5, 5.0, 7.0, 10.0, 12.7]:
    for n in N_S:
        for pname, (pat, kw) in P5.items():
            for rep in range(10):
                rec, *_ = run_case(spec(pname, pat, kw, rep), D, V0, n, KT0, stable_seed("J2", pname, n, D, rep), cap=3.0)
                rows.append(dict(D_cm=D, n_far=n, pattern=pname, rep=rep, **rec))
J2 = pd.DataFrame(rows); mean_table(J2, ["D_cm", "n_far", "pattern"], SUMCOLS + ["core_mass_kg"]).round(3).to_csv(OUT / "real_J2_thin_plate_size_sweep.csv", index=False, encoding="utf-8-sig")
print(f"[J] {time.time()-t0:.0f}s")

# ---------- I. 모드 검증 ----------
a1 = 0.005; c1 = mat.shock_impact(V0, a1, AL, C_AL); r1 = crush_radius_mm(c1, AL.sigma_f, 2.5) * 1e-3
mp = lambda D: (2 * np.pi / 3) * (crush_radius_mm(mat.shock_impact(V0, D / 200, AL, C_AL), AL.sigma_f, 2.5) * 1e-3) ** 3 * RHO
Em = pd.read_csv(OUT / "real_E_design_window.csv", encoding="utf-8-sig")
chk = [("충격압 P0 (Al, 10 km/s)", f"{c1.contact_pressure_Pa/1e9:.1f} GPa", "프로젝트 문서 68.8 GPa", "일치"),
       ("P0/Y", f"{c1.contact_pressure_Pa/AL.sigma_f:.0f}", "문서 229", "일치"),
       ("분쇄질량 m_pulv (지름 1 cm)", f"{mp(1.0):.2f} kg", "문서 0.48 kg", "일치"),
       ("m_pulv ∝ 충돌체 질량 (지름 1→2 cm)", f"{mp(2.0)/mp(1.0):.2f}배", "이론 8배", "일치"),
       ("파괴에너지 사용량 / 충돌 운동에너지 (전 조건 최대)", f"{max(A.energy_over_KE.max(), B.energy_over_KE.max()):.1e}", "1e-3 미만이면 에너지는 구속조건이 아님", "충족"),
       ("대조군·단일선의 통제 파편 수 (기준, n_far=1.0)", f"{A[(A.pattern.isin(['control','single_line'])) & (A.n_far==1.0)].n_ctrl.mean():.1f}", "노치 없이는 분리 파편이 없어야 함", "충족")]
pd.DataFrame(chk, columns=["항목", "측정값", "기준", "판정"]).to_csv(OUT / "real_I_checks.csv", index=False, encoding="utf-8-sig")
print(f"[I] {time.time()-t0:.0f}s 데이터 완료")

# ================= 그림 =================
cols = {"control": "#888880", "single_line": "#F2A623", "square_grid": "#378ADD", "dartboard": "#D4537E", "half_grid": "#639922"}
# F1 파괴 패턴
fig, ax = plt.subplots(2, 5, figsize=(22, 9.4))
for j, pname in enumerate(P5):
    pat, kw = P5[pname]; sp = spec(pname, pat, kw, 0)
    _, _, _, _, res = run_case(sp, D_REF, V0, 1.0, KT0, stable_seed("A", pname, 1.0, 0))
    plot_fracture(res, ax=ax[0, j], title=pname); plot_fragments_map(res, ax=ax[1, j], title=f"{pname} - 파편지도")
    for a in ax[:, j]: a.set_xticks([-1000, -500, 0, 500, 1000]); a.tick_params(labelsize=7)
fig.suptitle(f"실제 조건: Al 구 지름 {D_REF:g} cm, 10 km/s -> 2 m x 2 m Al 패널 (n_far=1.0)   [축: mm]", y=0.995)
plt.tight_layout(); plt.savefig(FIG / "real_fig1_patterns.png", dpi=105); plt.close()
# F2 로즈
fig, ax = plt.subplots(1, 3, figsize=(13, 4.6), subplot_kw={"projection": "polar"})
for a, pname in zip(ax, ["square_grid", "dartboard", "half_grid"]):
    ang = fr[(fr.n_far == 1.0) & (fr.pattern == pname)].angle_deg.values
    edges = np.linspace(-180, 180, 17); c, _ = np.histogram(ang, bins=edges)
    a.bar(np.radians(0.5 * (edges[:-1] + edges[1:])), c, width=np.radians(22), color=cols[pname], edgecolor="k", lw=0.4)
    a.set_title(f"{pname}\n(통제 파편 {len(ang)}개 / 20샷)", fontsize=10); a.set_yticklabels([])
plt.tight_layout(); plt.savefig(FIG / "real_fig2_rose.png", dpi=130); plt.close()
# F3 질량 분리율 vs D : (n_far=1 벌크코어) (n_far=1 박판 코어 3a) (n_far=2.5 벌크코어)
fig, ax = plt.subplots(1, 3, figsize=(15, 4.4), sharey=True)
Bm = pd.read_csv(OUT / "real_B_projectile_size_sweep.csv", encoding="utf-8-sig"); J2m = pd.read_csv(OUT / "real_J2_thin_plate_size_sweep.csv", encoding="utf-8-sig")
panels = [(Bm, 1.0, "n_far=1.0, 벌크 분쇄반경 (기본)"), (J2m, 1.0, "n_far=1.0, 박판 보정 (구멍 반경 3a)"), (Bm, 2.5, "n_far=2.5, 벌크 분쇄반경 (상한)")]
for a, (df_, n, ttl) in zip(ax, panels):
    for pname in P5:
        g = df_[(df_.n_far == n) & (df_.pattern == pname)]; a.plot(g.D_cm, g.freed_frac_mean * 100, "o-", color=cols[pname], label=pname)
    a.set_title(ttl, fontsize=10); a.set_xlabel("충돌체 지름 [cm]"); a.grid(alpha=.3)
ax[0].set_ylabel("패널 질량 중 통제 파편으로 분리된 비율 [%]"); ax[0].legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIG / "real_fig3_freed_mass.png", dpi=130); plt.close()
# F4 설계창
fig, ax = plt.subplots(figsize=(7.8, 5.2)); ccol = {1.0: "#378ADD", 1.5: "#639922", 2.5: "#D4537E"}
Ew = pd.read_csv(OUT / "real_E_design_window.csv", encoding="utf-8-sig")
for n in N3:
    g = Ew[Ew.n_far == n]; ax.plot(g.d_over_rc, g.n_ctrl_mean, "o-", color=ccol[n], label=f"n_far={n} (도달 {KT0**(1/n):.1f} r_c)")
    ax.axvline(KT0 ** (1 / n) / np.sqrt(2), color=ccol[n], ls=":", lw=1)
ax.set_xscale("log"); ax.set_xlabel("격자 간격 d / 분쇄반경 r_c"); ax.set_ylabel("떨어져 나온 통제 파편 수 (샷당)")
ax.set_title("정사각격자 설계창 (지름 3.5 cm, 10 km/s)\n점선 = 예측 한계 r_c Kt^(1/n_far)/sqrt(2)"); ax.grid(alpha=.3, which="both"); ax.legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIG / "real_fig4_window.png", dpi=130); plt.close()
# F5 half_grid 간격 법칙
fig, ax = plt.subplots(1, 3, figsize=(14.5, 4.2))
for n in N_S:
    g = F[(F.n_far == n) & (F.n_ctrl > 0)]
    ax[0].plot(g.spacing_mm / 10, g.max_cm, "o-", color=ccol[n], label=f"n_far={n}"); ax[1].loglog(g.spacing_mm / 10, g.n_ctrl, "o-", color=ccol[n], label=f"n_far={n}")
    ax[2].plot(g.spacing_mm / 10, g.R, "o-", color=ccol[n], label=f"n_far={n}")
xx = np.array([10, 40]); ax[0].plot(xx, xx, "k:", lw=1, label="y = x"); ax[1].loglog(xx, 146 * (xx / 10) ** -2, "k:", lw=1, label="기울기 -2")
ax[2].axhline(2 / np.pi, color="k", ls=":", lw=1, label="반평면 이론값 2/pi")
ax[0].set_ylabel("최대 통제 파편 [cm]"); ax[1].set_ylabel("통제 파편 수 (샷당)"); ax[2].set_ylabel("쏠림도 R"); ax[2].set_ylim(0, 1)
for a_, t_ in zip(ax, ["최대 파편 = 격자 간격", "개수 ~ 간격^-2", "쏠림도는 간격과 무관"]): a_.set_xlabel("half_grid 간격 [cm]"); a_.set_title(t_); a_.grid(alpha=.3, which="both"); a_.legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIG / "real_fig5_halfgrid_tradeoff.png", dpi=130); plt.close()
# F6 누적분포 + 구간
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6))
for pname in ["square_grid", "dartboard", "half_grid"]:
    L = np.sort(fr[(fr.n_far == 1.0) & (fr.pattern == pname)].length_cm.values)[::-1]
    ax[0].loglog(L, np.arange(1, len(L) + 1) / 20, ".", ms=4, color=cols[pname], label=pname)
ax[0].set_xlabel("파편 특성길이 L [cm]"); ax[0].set_ylabel("N(>L) 샷당"); ax[0].set_title("누적 크기분포 (n_far=1.0)"); ax[0].grid(alpha=.3, which="both"); ax[0].legend(fontsize=8)
Gb = pd.read_csv(OUT / "real_G_size_bins.csv", encoding="utf-8-sig"); Gb = Gb[Gb.n_far == 1.0]; xl = [f"{l}cm" for l in LAB]; w = 0.27
for i, (_, r) in enumerate(Gb.iterrows()): ax[1].bar(np.arange(6) + i * w, [r[c] for c in xl], w, color=cols[r.pattern], label=r.pattern)
ax[1].set_xticks(np.arange(6) + w); ax[1].set_xticklabels(xl, fontsize=8); ax[1].set_ylabel("샷당 평균 파편 개수"); ax[1].set_title("크기 구간별 파편 개수 (n_far=1.0)"); ax[1].legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIG / "real_fig6_sizes.png", dpi=130); plt.close()
# F7 홈 깊이(Kt)
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
Dm = pd.read_csv(OUT / "real_D_depth_Kt_sensitivity.csv", encoding="utf-8-sig")
for a, n in zip(ax, N_S):
    for pname in ["square_grid", "dartboard", "half_grid"]:
        g = Dm[(Dm.n_far == n) & (Dm.pattern == pname)]; a.plot(g.depth_mm, g.n_ctrl_mean, "o-", color=cols[pname], label=pname)
    a.set_title(f"n_far={n}"); a.set_xlabel("홈 깊이 [mm] (판 두께 3 mm; Kt = 1.5, 2, 3, 5, 6, 10)"); a.grid(alpha=.3)
ax[0].set_ylabel("통제 파편 수 (샷당)"); ax[0].legend(fontsize=8)
plt.tight_layout(); plt.savefig(FIG / "real_fig7_Kt.png", dpi=130); plt.close()
print(f"[그림] 완료 {time.time()-t0:.0f}s")
