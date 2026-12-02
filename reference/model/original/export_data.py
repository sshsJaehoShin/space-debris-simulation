# -*- coding: utf-8 -*-
"""
export_data.py -- 실험실 조건(130 m/s) 시뮬레이션 전체를 실행해 분석용 데이터(CSV)를 뽑는다.
모든 난수는 stable_seed로 고정되어 같은 코드를 다시 돌리면 같은 값이 나온다.
출력: outputs/data/*.csv  (Excel에서 바로 열리도록 utf-8-sig)
"""
import time
from pathlib import Path
import numpy as np
import pandas as pd
from fracsim.mesh import build_specimen
from fracsim.fracture import run_impact
from fracsim.fragments import compute_metrics
from fracsim.seeding import stable_seed
from fracsim import material as mat

OUT = Path(__file__).resolve().parent / "outputs" / "data"; OUT.mkdir(parents=True, exist_ok=True)
contact = mat.hertz_impact(0.00088, 130.0, 0.003, mat.PMMA)
KE = mat.projectile_KE(0.00088, 130.0); E_AVAIL = 0.5 * KE
t0 = time.time()

def R_of(a):
    if len(a) == 0: return np.nan
    r = np.radians(a); return float(np.hypot(np.mean(np.cos(r)), np.mean(np.sin(r))))

def shot(pattern, kw, seed, kt=6.0, sigma_crush=None, aim_std=1.5, v=130.0):
    rng = np.random.default_rng(seed)
    off = tuple(rng.normal(0, aim_std, 2)) if aim_std > 0 else (0.0, 0.0)
    sp = build_specimen(pattern, impact_offset_mm=off, rng=rng, pattern_kwargs=kw)
    c = contact if v == 130.0 else mat.hertz_impact(0.00088, v, 0.003, mat.PMMA)
    res = run_impact(sp, contact=c, E_avail_J=0.5 * mat.projectile_KE(0.00088, v), Kt=kt,
                     sigma_crush=sigma_crush, rng=rng)
    return res, compute_metrics(res)

# ---------- 1. 기준 실험: 4패턴 x 20회 ----------
P4 = [("control", {}), ("single_line", {}), ("square_grid", {"spacing_mm": 12.0}), ("dartboard", {"n_spokes": 8, "n_rings": 3})]
rows, frag_rows = [], []
for pat, kw in P4:
    for rep in range(20):
        res, m = shot(pat, kw, stable_seed("base", pat, rep))
        rows.append(dict(pattern=pat, rep=rep, penetration=m.penetration_class,
                         fragments_ge3mm=m.n_fragments_above_threshold, detached_total=m.n_fragments,
                         max_fragment_mm=round(m.max_fragment_char_length_mm, 2),
                         scatter_circ_std_deg=round(m.scatter_angle_std_deg, 1), R_concentration=round(R_of(m.scatter_angles_deg), 3),
                         pattern_compliance=m.pattern_compliance, crack_length_mm=round(m.crack_total_length_mm, 1),
                         broken_edges=m.n_broken_total, pulverized_edges=m.n_pulverized,
                         crush_radius_mm=round(res.crush_radius_mm, 2), energy_used_J=round(res.energy_used_J, 4)))
        for L, a in zip(m.fragment_char_lengths_mm, m.scatter_angles_deg):
            frag_rows.append(dict(pattern=pat, rep=rep, length_mm=round(float(L), 2), angle_deg=round(float(a), 1)))
base = pd.DataFrame(rows); base.to_csv(OUT / "lab_baseline_shots.csv", index=False, encoding="utf-8-sig")
pd.DataFrame(frag_rows).to_csv(OUT / "lab_fragments_raw.csv", index=False, encoding="utf-8-sig")
summ = base.groupby("pattern", sort=False).agg(
    fragments_ge3mm_mean=("fragments_ge3mm", "mean"), fragments_ge3mm_sd=("fragments_ge3mm", "std"),
    max_fragment_mm_mean=("max_fragment_mm", "mean"), max_fragment_mm_sd=("max_fragment_mm", "std"),
    scatter_std_deg_mean=("scatter_circ_std_deg", "mean"), scatter_std_deg_sd=("scatter_circ_std_deg", "std"),
    R_mean=("R_concentration", "mean"), compliance_mean=("pattern_compliance", "mean"),
    full_penetration_rate=("penetration", lambda s: (s == "완전관통").mean())).round(3)
summ.to_csv(OUT / "lab_baseline_summary.csv", encoding="utf-8-sig")
print(f"[1] 기준 실험 완료 {time.time()-t0:.0f}s")

# ---------- 2. Kt x confinement 민감도 ----------
rows = []
for kt in [2, 4, 6, 8, 12, 20]:
    for conf in [1.5, 3, 5, 8, 15]:
        for pat, kw in P4[1:]:
            c, ml, nf, rc = [], [], [], []
            for rep in range(6):
                res, m = shot(pat, kw, stable_seed("sens", pat, kt, conf, rep), kt=kt, sigma_crush=mat.PMMA.sigma_f * conf)
                c.append(m.pattern_compliance or 0.0); ml.append(m.max_fragment_char_length_mm)
                nf.append(m.n_fragments_above_threshold); rc.append(res.crush_radius_mm)
            rows.append(dict(Kt=kt, confinement=conf, pattern=pat, compliance=round(np.mean(c), 3), max_fragment_mm=round(np.mean(ml), 2),
                             fragments_ge3mm=round(np.mean(nf), 2), crush_radius_mm=round(np.mean(rc), 2)))
sens = pd.DataFrame(rows); sens.to_csv(OUT / "lab_sensitivity_Kt_confinement.csv", index=False, encoding="utf-8-sig")
pv = sens.pivot_table(index=["Kt", "confinement"], columns="pattern", values="compliance")
wins = {"dartboard": int((pv.dartboard - pv.square_grid > 0.02).sum()), "square_grid": int((pv.square_grid - pv.dartboard > 0.02).sum())}
wins["tie"] = int(len(pv) - wins["dartboard"] - wins["square_grid"])
pd.Series(wins).to_csv(OUT / "lab_sensitivity_dartboard_vs_grid_wins.csv", header=["count_of_30"], encoding="utf-8-sig")
print(f"[2] 민감도 완료 {time.time()-t0:.0f}s  승패 {wins}")

# ---------- 3. half_grid 간격 스윕 + 교환계수 ----------
rows = []
for sp_mm in [4, 5, 6, 7, 8, 9, 10, 11, 12, 14, 16, 18, 20]:
    angs, ml, nf, big = [], [], [], []
    for rep in range(20):
        res, m = shot("half_grid", {"spacing_mm": float(sp_mm), "dense_side": "right"}, stable_seed("hg", sp_mm, rep), aim_std=0.0)
        angs.extend(m.scatter_angles_deg.tolist()); ml.append(m.max_fragment_char_length_mm)
        nf.append(m.n_fragments_above_threshold); big.append(int((m.fragment_char_lengths_mm > 10).sum()))
    angs = np.array(angs); dom = float(np.degrees(np.arctan2(np.mean(np.sin(np.radians(angs))), np.mean(np.cos(np.radians(angs))))))
    rows.append(dict(spacing_mm=sp_mm, R_concentration=round(R_of(angs), 3), dominant_direction_deg=round(dom, 0),
                     max_fragment_mm=round(np.mean(ml), 2), fragments_ge3mm=round(np.mean(nf), 2), fragments_gt10mm=round(np.mean(big), 2)))
hg = pd.DataFrame(rows); hg.to_csv(OUT / "lab_half_grid_sweep.csv", index=False, encoding="utf-8-sig")
Rv, Lv = hg.R_concentration.values, hg.max_fragment_mm.values
b, a = np.polyfit(Rv, Lv, 1); r2 = 1 - np.sum((Lv - (a + b * Rv)) ** 2) / np.sum((Lv - Lv.mean()) ** 2)
nk, ak = np.polyfit(np.log(Rv), np.log(Lv), 1); r2l = 1 - np.sum((np.log(Lv) - (ak + nk * np.log(Rv))) ** 2) / np.sum((np.log(Lv) - np.log(Lv).mean()) ** 2)
order = np.argsort(-Rv); par, best = [], -1e9
for i in order:
    if Lv[i] > best: par.append(int(hg.spacing_mm[i])); best = Lv[i]
pd.DataFrame([dict(linear_intercept=round(a, 2), linear_slope=round(b, 2), linear_R2=round(r2, 2),
                   loglog_elasticity_k=round(-nk, 2), loglog_R2=round(r2l, 2), pareto_spacings_mm=" ".join(map(str, sorted(par))))]
             ).to_csv(OUT / "lab_tradeoff_coefficients.csv", index=False, encoding="utf-8-sig")
print(f"[3] half_grid 완료 {time.time()-t0:.0f}s")

# ---------- 4. 크기구간별 파편 개수 + 멱지수 ----------
DES = [("control", "control", {}), ("square_grid", "square_grid", {"spacing_mm": 12.0}), ("dartboard", "dartboard", {"n_spokes": 8, "n_rings": 3}),
       ("half_grid_4mm", "half_grid", {"spacing_mm": 4.0, "dense_side": "right"}), ("half_grid_6mm", "half_grid", {"spacing_mm": 6.0, "dense_side": "right"}),
       ("half_grid_10mm", "half_grid", {"spacing_mm": 10.0, "dense_side": "right"})]
BINS = [3, 5, 8, 12, 18, 25, np.inf]; LAB = ["3-5", "5-8", "8-12", "12-18", "18-25", ">25"]
rows, srows = [], []
for name, pat, kw in DES:
    shots = [shot(pat, kw, stable_seed("bin", name, rep), aim_std=0.0)[1].fragment_char_lengths_mm for rep in range(10)]
    cnt = np.mean([np.histogram(s, bins=BINS)[0] for s in shots], axis=0)
    rows.append(dict(design=name, **{f"{l}mm": round(c, 2) for l, c in zip(LAB, cnt)}, total=round(cnt.sum(), 2)))
    allL = np.sort(np.concatenate(shots))[::-1]; Ng = np.arange(1, len(allL) + 1) / 10
    mk = (allL >= 3) & (allL <= 10)
    srows.append(dict(design=name, loglog_slope_3_10mm=round(float(np.polyfit(np.log10(allL[mk]), np.log10(Ng[mk]), 1)[0]), 2) if mk.sum() > 5 else ""))
pd.DataFrame(rows).to_csv(OUT / "lab_size_bins.csv", index=False, encoding="utf-8-sig")
pd.DataFrame(srows).to_csv(OUT / "lab_size_slopes.csv", index=False, encoding="utf-8-sig")
print(f"[4] 크기분포 완료 {time.time()-t0:.0f}s")

# ---------- 5. 속도 스윕(관통 분류 전이) ----------
rows = []
for v in list(np.round(np.linspace(2, 20, 8), 1)) + list(np.round(np.linspace(25, 150, 10), 1)):
    for pat, kw in [P4[0], P4[2]]:
        cl = [shot(pat, kw, stable_seed("vel", pat, v, rep), v=float(v))[1].penetration_class for rep in range(5)]
        rows.append(dict(velocity_ms=float(v), pattern=pat, KE_J=round(mat.projectile_KE(0.00088, float(v)), 3),
                         no_damage=cl.count("무손상"), cracked_no_penetration=cl.count("미관통균열"), full_penetration=cl.count("완전관통")))
pd.DataFrame(rows).to_csv(OUT / "lab_velocity_sweep.csv", index=False, encoding="utf-8-sig")
print(f"[5] 속도 스윕 완료 {time.time()-t0:.0f}s")

# ---------- 6. 비산각 vs 파편화 강도 독립성 ----------
recs = []
for pat, kw in P4[1:]:
    for kt in [2, 4, 6, 8, 12, 20]:
        nf, ml, sd = [], [], []
        for rep in range(6):
            _, m = shot(pat, kw, stable_seed("rel", pat, kt, rep), kt=kt)
            nf.append(m.n_fragments_above_threshold); ml.append(m.max_fragment_char_length_mm); sd.append(m.scatter_angle_std_deg)
        recs.append(dict(pattern=pat, Kt=kt, fragments_ge3mm=round(np.mean(nf), 2), max_fragment_mm=round(np.mean(ml), 2), scatter_std_deg=round(np.nanmean(sd), 1)))
rel = pd.DataFrame(recs); rel.to_csv(OUT / "lab_scatter_vs_intensity.csv", index=False, encoding="utf-8-sig")
pd.DataFrame([dict(r_count_vs_scatter=round(rel.fragments_ge3mm.corr(rel.scatter_std_deg), 3),
                   r_maxlen_vs_scatter=round(rel.max_fragment_mm.corr(rel.scatter_std_deg), 3), n_points=len(rel))]
             ).to_csv(OUT / "lab_scatter_vs_intensity_corr.csv", index=False, encoding="utf-8-sig")
print(f"[6] 독립성 검증 완료 {time.time()-t0:.0f}s")

# ---------- 7. 발사체·접촉 물리량 ----------
pd.DataFrame([dict(KE_J=round(KE, 3), F_max_N=round(contact.F_max_N), delta_max_mm=round(contact.delta_max_m * 1e3, 3),
                   contact_radius_mm=round(contact.contact_radius_m * 1e3, 3), contact_pressure_GPa=round(contact.contact_pressure_Pa / 1e9, 3),
                   pressure_over_PMMA_strength=round(contact.contact_pressure_Pa / mat.PMMA.sigma_f, 1), G_IC_PMMA_J_m2=mat.PMMA.G_IC)]
             ).to_csv(OUT / "lab_contact_physics.csv", index=False, encoding="utf-8-sig")
print("완료", sorted(p.name for p in OUT.iterdir()))
