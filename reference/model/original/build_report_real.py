# -*- coding: utf-8 -*-
import os, subprocess
from pathlib import Path
import numpy as np, pandas as pd
D = Path("outputs/data_real"); rd = lambda f: pd.read_csv(D / f, encoding="utf-8-sig")

def table(df, cols, hdr, fmt=None):
    fmt = fmt or {}
    out = ["| " + " | ".join(hdr) + " |", "|" + "|".join(["---"] * len(cols)) + "|"]
    for _, r in df.iterrows():
        out.append("| " + " | ".join("" if (isinstance(r[c], float) and r[c] != r[c]) else (fmt[c].format(r[c]) if c in fmt else str(r[c])) for c in cols) + " |")
    return "\n".join(out)

A = rd("real_A_reference_summary.csv"); Bm = rd("real_B_projectile_size_sweep.csv"); Cm = rd("real_C_velocity_sweep.csv"); Dm = rd("real_D_depth_Kt_sensitivity.csv")
Em = rd("real_E_design_window.csv"); Fm = rd("real_F_half_grid_tradeoff.csv"); Fs = rd("real_F_scaling_laws.csv"); Gb = rd("real_G_size_bins.csv"); Gs = rd("real_G_size_slopes.csv")
H = rd("real_H_scatter_vs_intensity.csv").iloc[0]; K = rd("real_K_total_detached.csv"); I = rd("real_I_checks.csv"); J = rd("real_J_thin_plate_core.csv"); J2 = rd("real_J2_thin_plate_size_sweep.csv")
a = lambda n, p, c: A[(A.n_far == n) & (A.pattern == p)][c].iloc[0]
j = lambda cap, n, p, c: J[(J.core_cap == cap) & (J.n_far == n) & (J.pattern == p)][c].iloc[0]
BULK = "없음(벌크)"; PCT = lambda x: f"{x*100:.0f}"

# 6.1
A2 = A[A.n_far.isin([1.0, 2.5])].copy(); A2["cnt"] = A2.apply(lambda r: f"{r.n_ctrl_mean:.1f} ± {r.n_ctrl_sd:.1f}", axis=1); A2["frac"] = A2.freed_frac_mean * 100
tA = table(A2, ["n_far", "pattern", "cnt", "n_ge10cm_mean", "max_cm_mean", "frac", "compliance_mean", "R_mean"], ["n_far", "패턴", "통제 파편 수", "10 cm 이상", "최대(cm)", "분리 질량(%)", "패턴준수도", "쏠림도 R"],
           {"n_far": "{:.1f}", "n_ge10cm_mean": "{:.1f}", "max_cm_mean": "{:.1f}", "frac": "{:.0f}", "compliance_mean": "{:.2f}", "R_mean": "{:.2f}"})
sat = " / ".join(f"{a(n,'square_grid','n_ctrl_mean'):.1f}" for n in [0.5, 1.0, 1.5, 2.5])
# 6.2
rows = []
for Dv, g in Bm[Bm.n_far == 1.0].groupby("D_cm"):
    g = g.set_index("pattern"); h = J2[(J2.n_far == 1.0) & (J2.D_cm == Dv)].set_index("pattern")
    rows.append(dict(D=f"{Dv:g}", KE=f"{g.KE_kJ_mean.iloc[0]:,.0f}", rc=f"{g.r_c_cm_mean.iloc[0]:.0f}", core=f"{g.core_mass_kg_mean.iloc[0]:.1f}",
                     b=" / ".join(PCT(g.loc[p, 'freed_frac_mean']) for p in ["square_grid", "dartboard", "half_grid"]),
                     t=" / ".join(PCT(h.loc[p, 'freed_frac_mean']) for p in ["square_grid", "dartboard", "half_grid"])))
tB = table(pd.DataFrame(rows), ["D", "KE", "rc", "core", "b", "t"], ["지름(cm)", "운동에너지(kJ)", "벌크 분쇄반경(cm)", "벌크 분쇄 질량(kg)", "분리 질량 %: 벌크 코어 (격자/다트/비대칭)", "분리 질량 %: 박판 코어 3a"])
# 6.3
rows = []
for v, g in Cm[Cm.n_far == 1.0].groupby("v_kms"):
    g = g.set_index("pattern")
    rows.append(dict(v=f"{v:g}", rc=f"{g.r_c_cm_mean.iloc[0]:.1f}", **{k: f"{g.loc[p,'n_ctrl_mean']:.1f} ({PCT(g.loc[p,'freed_frac_mean'])}%)" for k, p in [("sq", "square_grid"), ("db", "dartboard"), ("hg", "half_grid")]}))
tC = table(pd.DataFrame(rows), ["v", "rc", "sq", "db", "hg"], ["속도(km/s)", "분쇄반경(cm)", "정사각격자", "다트보드", "비대칭"])
# 6.4
rows = []
for dep, g in Dm.groupby("depth_mm"):
    row = dict(dep=f"{dep:g}", kt=f"{g.Kt.iloc[0]:.1f}")
    for n in [1.0, 2.5]:
        gg = g[g.n_far == n].set_index("pattern")
        row[f"s{n}"] = " / ".join(f"{gg.loc[p,'n_ctrl_mean']:.1f}" for p in ["square_grid", "dartboard", "half_grid"])
    rows.append(row)
tD = table(pd.DataFrame(rows), ["dep", "kt", "s1.0", "s2.5"], ["홈 깊이(mm)", "실효 Kt", "n_far=1.0 (격자/다트/비대칭)", "n_far=2.5 (격자/다트/비대칭)"])
# 6.5
rows = []
for n in [1.0, 1.5, 2.5]:
    g = Em[Em.n_far == n]; ok = g[g.n_ctrl_mean >= 0.5]; nxt = g[g.d_over_rc > ok.d_over_rc.max()].d_over_rc.min()
    rows.append(dict(n=f"{n:g}", reach=f"{6**(1/n):.2f}", pred=f"{6**(1/n)/np.sqrt(2):.2f}", obs=f"{ok.d_over_rc.max():.2f}", nxt=("--" if nxt != nxt else f"{nxt:.2f}")))
tE = table(pd.DataFrame(rows), ["n", "reach", "pred", "obs", "nxt"], ["n_far", "노치 도달(r_c 배)", "예측 한계 d/r_c", "파편이 나온 최대 d/r_c", "파편 0개가 된 첫 d/r_c"])
tF = table(Fs, ["n_far", "R_min", "R_max", "exponent_max_vs_spacing", "exponent_count_vs_spacing"], ["n_far", "R 최소", "R 최대", "최대파편 ~ 간격^k", "개수 ~ 간격^k"], {"n_far": "{:.1f}", "R_min": "{:.2f}", "R_max": "{:.2f}", "exponent_max_vs_spacing": "{:.2f}", "exponent_count_vs_spacing": "{:.2f}"})
gb = Gb[Gb.n_far == 1.0].merge(Gs[Gs.n_far == 1.0][["pattern", "slope_7p5_30cm"]], on="pattern")
tG = table(gb, ["pattern", "7.5-10cm", "10-15cm", "15-20cm", "20-30cm", "30-40cm", ">40cm", "total", "slope_7p5_30cm"], ["패턴", "7.5–10", "10–15", "15–20", "20–30", "30–40", ">40", "합계", "멱지수"],
           {c_: "{:.1f}" for c_ in ["7.5-10cm", "10-15cm", "15-20cm", "20-30cm", "30-40cm", ">40cm", "total"]} | {"slope_7p5_30cm": "{:.2f}"})
tGs = table(Gs.pivot(index="pattern", columns="n_far", values="slope_7p5_30cm").reset_index(), ["pattern", 1.0, 2.5], ["패턴", "n_far=1.0", "n_far=2.5"], {1.0: "{:.2f}", 2.5: "{:.2f}"})
tI = table(I, ["항목", "측정값", "기준", "판정"], ["항목", "측정값", "기준", "판정"])
# 6.9 박판
rows = []
for cap in [BULK, "3 a", "2 a"]:
    for n in [1.0, 2.5]:
        rows.append(dict(cap=("벌크(8.8 a)" if cap == BULK else cap), n=f"{n:g}", rc=f"{j(cap,n,'control','r_c_cm_mean'):.1f}", core=f"{j(cap,n,'control','core_mass_kg_mean'):.2f}",
                         cnt=" / ".join(f"{j(cap,n,p,'n_ctrl_mean'):.1f}" for p in ["square_grid", "dartboard", "half_grid"]),
                         fr=" / ".join(PCT(j(cap, n, p, 'freed_frac_mean')) for p in ["square_grid", "dartboard", "half_grid"])))
tJ = table(pd.DataFrame(rows), ["cap", "n", "rc", "core", "cnt", "fr"], ["구멍 반경", "n_far", "r_c(cm)", "코어 질량(kg)", "통제 파편 수 (격자/다트/비대칭)", "분리 질량 % (격자/다트/비대칭)"])

rowsK = []
for n in [1.0, 2.5]:
    for p in ["control", "single_line", "square_grid", "dartboard", "half_grid"]:
        r = K[(K.n_far == n) & (K.pattern == p)].iloc[0]
        rowsK.append(dict(n=f"{n:g}", p=p, g=f"{r.small_grains:.0f}", L=f"{r.large_ge7p5cm:.1f}", m=f"{r.total_mass_kg:.1f} ({r.total_pct_of_panel:.0f}%)"))
tK = table(pd.DataFrame(rowsK), ["n", "p", "g", "L", "m"], ["n_far", "패턴", "작은 낱알 수(코어)", "큰 파편 수(7.5 cm 이상)", "분리 질량 총량 kg (패널 대비)"])

CG = rd("cat_G_efficiency_fine_cells.csv"); CH = rd("cat_H_cell_size_cliff.csv"); CF = rd("cat_F_design_search.csv"); CE = rd("cat_E_trigger_metric.csv"); CA = rd("cat_A_diameter_sweep.csv"); CB = rd("cat_B_cell_size_sweep.csv"); CC = rd("cat_C_assumption_sensitivity.csv"); CR = rd("cat_regime_table.csv")
ca = lambda D_, p, c: CA[(CA.D_cm == D_) & (CA.pattern == p)][c].iloc[0]
P_ORDER = ["control", "single_line", "square_grid", "dartboard", "half_grid"]
rows = []
for p in P_ORDER:
    rows.append(dict(p=p, c=f"{ca(7.0,p,'n_cells'):.0f}", cm=f"{ca(7.0,p,'cell_mass_kg'):.1f}", n1=f"{ca(7.0,p,'N_ge_1cm'):,.0f}", d1=("--" if p == "control" else f"{ca(7.0,p,'N_ge_1cm_vs_control_pct'):+.0f}%"),
                     n10=f"{ca(7.0,p,'N_ge_10cm'):.0f}", d10=("--" if p == "control" else f"{ca(7.0,p,'N_ge_10cm_vs_control_pct'):+.0f}%"), mx=f"{ca(7.0,p,'max_fragment_cm'):.0f}"))
tCA = table(pd.DataFrame(rows), ["p", "c", "cm", "n1", "d1", "n10", "d10", "mx"], ["패턴", "온전한 셀 수", "셀 질량(kg)", "1 cm 이상 파편 수", "대조군 대비", "10 cm 이상 파편 수", "대조군 대비", "최대 파편(cm)"])
rows = []
for D_ in [2.0, 3.5, 5.0, 7.0, 10.0, 12.7]:
    rows.append(dict(D=f"{D_:g}", **{k: f"{ca(D_,p,'N_ge_1cm_vs_control_pct'):+.0f}% / {ca(D_,p,'N_ge_10cm_vs_control_pct'):+.0f}%" for k, p in [("sq", "square_grid"), ("db", "dartboard"), ("hg", "half_grid"), ("sl", "single_line")]}))
tCD = table(pd.DataFrame(rows), ["D", "sq", "db", "hg", "sl"], ["지름(cm)", "정사각격자", "다트보드", "비대칭", "단일선"])
CBt = CB.copy(); CBt["cell"] = (CBt.spacing_mm / 10).map(lambda x: f"{x:g}")
tCB = table(CBt, ["cell", "n_cells", "N_ge_1cm", "N_ge_1cm_vs_control_pct", "N_ge_10cm", "N_ge_10cm_vs_control_pct"], ["셀 크기(cm)", "온전한 셀 수", "1 cm 이상", "대조군 대비", "10 cm 이상", "대조군 대비"],
            {"n_cells": "{:.0f}", "N_ge_1cm": "{:,.0f}", "N_ge_1cm_vs_control_pct": "{:+.0f}%", "N_ge_10cm": "{:.0f}", "N_ge_10cm_vs_control_pct": "{:+.0f}%"})
rows = []
for b_ in [1.5, 1.71, 2.0]:
    for e_ in [0.5, 0.8, 0.95]:
        g = CC[(CC.b == b_) & (CC.eta == e_)].set_index("pattern")
        rows.append(dict(b=f"{b_:g}", e=f"{e_:g}", sq=f"{g.loc['square_grid','N_ge_1cm_vs_control_pct']:+.0f}% / {g.loc['square_grid','N_ge_10cm_vs_control_pct']:+.0f}%",
                         db=f"{g.loc['dartboard','N_ge_1cm_vs_control_pct']:+.0f}% / {g.loc['dartboard','N_ge_10cm_vs_control_pct']:+.0f}%"))
tCC = table(pd.DataFrame(rows), ["b", "e", "sq", "db"], ["자연 분포 지수 b", "접합부 효율 η", "정사각격자 (1 cm / 10 cm 이상)", "다트보드 (1 cm / 10 cm 이상)"])
CR["minM"] = CR.KE_MJ * 1e6 / 40.0 / 1e6
tCR = table(CR, ["D_cm", "mass_kg", "KE_MJ", "Ep_panel_J_per_g", "Ep_1t_sat_J_per_g", "minM"], ["지름(cm)", "질량(kg)", "운동에너지(MJ)", "Ep: 고립 패널 32 kg (J/g)", "Ep: 1 t 위성 (J/g)", "비파국이 되는 최소 구조 질량(t)"],
            {"D_cm": "{:g}", "mass_kg": "{:.2f}", "KE_MJ": "{:.1f}", "Ep_panel_J_per_g": "{:,.0f}", "Ep_1t_sat_J_per_g": "{:.1f}", "minM": "{:.2f}"})
sq1 = ca(7.0, "square_grid", "N_ge_1cm_vs_control_pct"); db1 = ca(7.0, "dartboard", "N_ge_1cm_vs_control_pct"); hg1 = ca(7.0, "half_grid", "N_ge_1cm_vs_control_pct")
sq10 = ca(7.0, "square_grid", "N_ge_10cm_vs_control_pct"); db10 = ca(7.0, "dartboard", "N_ge_10cm_vs_control_pct"); hg10 = ca(7.0, "half_grid", "N_ge_10cm_vs_control_pct")
ctl1 = ca(7.0, "control", "N_ge_1cm"); ctl10 = ca(7.0, "control", "N_ge_10cm"); ctlL = ca(7.0, "control", "max_fragment_cm")

tCE = table(CE, ["design", "n_cells", "N_ge_1cm_vs_control_pct", "N_trig_10cm_1m", "N_trig_10cm_1m_vs_control_pct", "A_trig_m2", "A_trig_m2_vs_control_pct", "M_src_kg", "max_cm"],
            ["설계", "온전한 셀 수", "1 cm 이상 (대조군 대비)", "10 cm–1 m 파편 수", "대조군 대비", "같은 구간 면적합(m²)", "대조군 대비", "1 m 이상 질량(kg)", "최대 파편(cm)"],
            {"n_cells": "{:.0f}", "N_ge_1cm_vs_control_pct": "{:+.0f}%", "N_trig_10cm_1m": "{:.0f}", "N_trig_10cm_1m_vs_control_pct": "{:+.0f}%", "A_trig_m2": "{:.1f}", "A_trig_m2_vs_control_pct": "{:+.0f}%", "M_src_kg": "{:.0f}", "max_cm": "{:.0f}"})
ce = lambda d_, c: CE[CE.design == d_][c].iloc[0]

pick = [("① 트리거 최소형", "dartboard S6 R2", "스포크 6 (60°), 링 2 (반폭의 1/3, 2/3)"), ("② 큰 조각 억제형", "dartboard S4 R3", "스포크 4 (90°), 링 3 (1/4, 1/2, 3/4)"), ("③ 가정 강건·단순형", "dartboard S5 R1", "스포크 5 (72°), 링 1 (1/2)")]
rowsF = []
for lab, key, geo in pick:
    r = CF[CF.design == key].iloc[0]
    rowsF.append(dict(lab=lab, geo=geo, c=f"{r.cells:.0f}", sm=f"{r.small_vs_ctl:+.0f}%", tr=f"{r.trig_vs_ctl:+.0f}% ({r.trig_worst:+.0f}%)", ar=f"{r.area_vs_ctl:+.0f}% ({r.area_worst:+.0f}%)", ms=f"{r.M_src_kg:.0f}", mx=f"{r.max_cm:.0f}"))
tF3 = table(pd.DataFrame(rowsF), ["lab", "geo", "c", "sm", "tr", "ar", "ms", "mx"], ["설계", "구성(다트보드)", "셀 수", "1 cm 이상", "10 cm–1 m 개수 (최악 가정)", "같은 구간 면적합 (최악 가정)", "1 m 이상 질량(kg)", "최대 파편(cm)"])

g8 = CG[CG.eta == 0.8]; rowsG = []
for nm in ["control", "다트보드 S6R2(기존 ①)", "정사각 30 cm", "정사각 6 cm", "정사각 7 cm", "정사각 8 cm", "정사각 9 cm", "정사각 11 cm", "삼각 선간격 12 cm", "삼각 선간격 14 cm"]:
    r = g8[g8.design == nm].iloc[0]
    rowsG.append(dict(n=nm, c=f"{r.cells:.0f}", a=("--" if nm == "control" else f"{r.N_ge_10cm_vs_ctl_pct:+.0f}%"), b=("--" if nm == "control" else f"{r.N_1to10cm_vs_ctl_pct:+.0f}%"), d=("--" if nm == "control" else f"{r.N_ge_1cm_vs_ctl_pct:+.0f}%"), m=f"{r.notch_m:.0f}"))
tG6 = table(pd.DataFrame(rowsG), ["n", "c", "a", "b", "d", "m"], ["설계 (η = 0.8)", "온전한 셀 수", "10 cm 이상", "1–10 cm", "1 cm 이상", "노치 길이(m)"])
rowsE = []
for nm in ["다트보드 S6R2(기존 ①)", "정사각 9 cm", "정사각 8 cm", "정사각 6 cm", "삼각 선간격 12 cm"]:
    rowsE.append(dict(n=nm, **{f"e{e}": f"{CG[(CG.design == nm) & (CG.eta == e)].N_ge_10cm_vs_ctl_pct.iloc[0]:+.0f}%" for e in [0.5, 0.8, 0.95]}))
tE6 = table(pd.DataFrame(rowsE), ["n", "e0.5", "e0.8", "e0.95"], ["설계", "η = 0.5", "η = 0.8", "η = 0.95"])
ch = CH[CH.eta == 0.8]; tH6 = table(pd.DataFrame([dict(c=f"{r.cell_mm/10:g}", n=f"{r.N_ge_10cm:.0f}", v=f"{r.vs_control_pct:+.0f}%") for _, r in ch.iterrows()]), ["c", "n", "v"], ["셀 크기(cm)", "10 cm 이상 파편 수", "대조군 대비"])

md = f'''---
title: "fracsim — 실제(궤도) 조건 시뮬레이션"
subtitle: "제원·구성·작동방식 및 실행 결과 요약 (개정: 기본 설정 반영)"
date: "2026-10-12"
geometry: margin=2cm
fontsize: 10pt
header-includes:
  - \\usepackage{{etoolbox}}
  - \\AtBeginEnvironment{{longtable}}{{\\small}}
  - \\usepackage{{float}}
  - \\floatplacement{{figure}}{{H}}
---

# 1. 개요

fracsim은 위성 구조 패널에 **노치(홈) 패턴**을 새겨 두었을 때, 고속 파편 충돌 후 2차 파편이 어떤 크기로, 몇 개, 어느 방향으로 떨어져 나오는지를 계산하는 파이썬 시뮬레이터이다. 본 보고서는 실험실 장비의 한계(130 m/s, 80 mm 시편)를 벗어나 **실제 궤도 충돌 조건**으로 돌린 결과이다. 노치 패턴 형태 하나만 바꿔가며 비교하고, 프로젝트 문서(`유도균열 파편화 형태 설계`)와 같은 물성·충격압 식을 쓴다.

**실제 조건.** 충돌체는 철(강) 구(밀도 7.85 g/cm³, 프로젝트 문서의 질량-지름 관계와 같음), 상대속도 10 km/s(7–14 스윕), 표적은 Al 6061 위성 패널 2 m × 2 m, 두께 3 mm이다. 기준 충돌체 지름은 7 cm이다. 결과는 충돌 에너지 크기에 따라 두 영역으로 나뉜다. **파국 영역**은 충돌 에너지가 구조를 산산이 부술 만큼 큰 경우(Ep = KE/M ≥ Q* = 40 J/g, 7장)이고, **비파국 영역**은 국소 손상에 그치는 경우(8장)이다. 지름 7 cm 철 구는 1 t 위성에는 70 J/g(파국), 1.8 t 이상의 구조에는 40 J/g 미만(비파국)이다.

**기본 설정(이번 개정).** (1) 노치 강도 감소 Kt는 임의값이 아니라 **홈 깊이에서 계산**한다(Kt = t/(t−d), 기본 깊이 2.5 mm → Kt = 6). (2) 원거리 응력 감쇠지수 n_far는 3 mm 얇은 판의 면내 응력파 범위인 **0.5–1.0**을 기본으로 하고(결과가 두 값에서 같다), 두꺼운 3차원 구조의 값 2.5는 비관적 상한으로 병기한다. (3) 분쇄 영역 반경은 프로젝트 문서의 벌크 식을 기본으로 하되, 얇은 판에서는 과대평가일 수 있어 **박판 보정**을 별도 민감도로 점검한다.

# 2. 핵심 결론

**가설 \"노치 없음 = 파편 많고 작음, 노치 있음 = 파편 적고 큼\"의 검증 결과 (파국 영역, 지름 7 cm, 10 km/s).**

1. **앞 절반(작은 파편이 줄고 크기가 커진다)은 확인된다.** 노치가 없으면 자연 파쇄 분포로 1 cm 이상 파편이 약 {ctl1:,.0f}개, 최대 파편은 약 {ctlL:.0f} cm이다. 노치가 있으면 1 cm 이상 파편 수가 정사각격자 {sq1:+.0f} %, 다트보드 {db1:+.0f} %, 비대칭 {hg1:+.0f} %로 줄고, 큰 조각은 셀 크기(간격)로 묶인다.
2. **이 감소율은 거의 닫힌 식으로 정해진다.** 작은 파편 수가 자연 분포에 남은 질량 $M_{{pool}}$의 $b/2$제곱에 비례하므로 감소율은 $1-(M_{{pool}}/M)^{{b/2}}$이다. 접합부 효율 η = 0.5, 0.8, 0.95에서 약 {abs(CC[(CC.b==1.71)&(CC.eta==0.5)&(CC.pattern=="square_grid")].N_ge_1cm_vs_control_pct.iloc[0]):.0f} %, {abs(CC[(CC.b==1.71)&(CC.eta==0.8)&(CC.pattern=="square_grid")].N_ge_1cm_vs_control_pct.iloc[0]):.0f} %, {abs(CC[(CC.b==1.71)&(CC.eta==0.95)&(CC.pattern=="square_grid")].N_ge_1cm_vs_control_pct.iloc[0]):.0f} %이다. 즉 효과의 크기는 설계가 아니라 **접합부 효율 η(설계 균열이 실제 충격에서 작동하는 비율)**가 정하며, 이 값이 이 연구의 핵심 실측 대상이다.
3. **뒤 절반은 조건부이다. 추적 가능한 10 cm 이상 파편 수는 줄지 않을 수 있다.** 정사각격자 {sq10:+.0f} %, 비대칭 {hg10:+.0f} %로 오히려 늘고, 다트보드만 {db10:+.0f} %로 준다. 셀이 10 cm 부근이면 10 cm 이상 파편이 대조군의 2–3.5배가 되고, 셀을 45 cm 이상으로 키워야 대조군보다 줄어든다. 셀을 6–8 cm로 작게 하면 1 cm 이상 파편 감소 폭이 29–45 %로 줄어든다(프로젝트 문서의 "셀 ≥ 10 cm" 규칙과 일치).
4. **연쇄 파편화의 주범인 10 cm–1 m급만 보면 다트보드가 유리하다.** 개수는 −29 %(셀을 줄인 변형은 −41 ~ −57 %)로 정사각격자(+38 %)와 대비된다. 다만 같은 구간의 단면적 합은 기본 다트보드에서 오히려 +21 %이고, 셀을 줄인 변형은 1 m가 넘는 조각을 남긴다(7.4절). 개수·면적·큰 조각은 서로 교환관계이며 최적 후보 3종은 7.5절에 있다.
5. **10 cm급 파편 수만 최소화한다면 10 cm 미만 셀이 가장 효율적이다.** 9 cm 정사각격자는 −66 %(다트보드 6·2는 −50 %)이지만 셀이 10 cm를 넘으면 대조군의 3–6배로 폭증하는 절벽이 있고, 개선 폭은 기하(약 15 %p)보다 접합부 효율 η(0.5에서 0.95로 41 %p)가 더 크다(7.6절).
6. **비파국 영역(국소 손상)에서는 노치가 오히려 큰 조각을 만든다.** 대조군은 큰 분리 파편이 없고 분쇄 코어 낱알(약 860개, 2.4 kg, 패널의 7 %)만 나오는데, 노치가 있으면 같은 낱알 위에 큰 조각이 추가로 떨어져 분리 질량이 7 %에서 14–80 %로 늘어난다(8.10절). 노치는 구조가 어차피 부서질 만한 에너지에서만 이득이고, 그보다 약한 충돌에서는 손해이다.
7. **구조적 결론.** 통제 파편의 최대 크기는 셀 간격과 같고(개수는 간격의 −2제곱), 대칭 패턴의 비산은 등방(R 0.06–0.07), 좌우비대칭 패턴은 한쪽으로 쏠린다(R = 0.65, 반평면 이론 상한 2/π). 비산 방향은 패턴의 대칭성이, 파편화 강도는 충돌 조건이 정한다(패턴별 평균을 뺀 상관 {H.within_r_count_vs_scatter:+.2f}, {H.within_r_max_vs_scatter:+.2f}).
8. **한계.** 파국 영역의 결과는 자연 분포(b = 1.71)와 η를 처방한 뒤 격자 셀 기하와 결합한 것이므로 독립적인 입증이 아니라 프로젝트 문서 가설의 정량화이다. 비파국 영역의 절대 분리량은 박판 분쇄 영역 반경에 따라 4–9배 달라진다(8.9절). 두 불확실성 모두 실측으로만 줄일 수 있다.

# 3. 제원

## 3.1 시나리오

| 항목 | 값 |
|---|---|
| 충돌체 | 철(강) 구(7.85 g/cm³), 지름 1–12.7 cm (기준 7 cm, 질량 1.41 kg, 운동에너지 약 {0.5*7850*4/3*np.pi*0.035**3*1e8/1e6:,.0f} MJ) |
| 충돌 속도 | 10 km/s (스윕 7, 8.5, 10, 12, 14) |
| 표적 | Al 6061-T6, 2000 × 2000 mm, 두께 3 mm (질량 32.4 kg), 가장자리 100 mm 클램프 |
| 격자 | 간격 20 mm 불규칙 삼각격자, 노드 약 11,700 · 엣지 약 34,600 |
| 충돌점 | 중심 + 조준오차 N(0, 37.5 mm) |
| 노치 패턴 | 대조군, 단일선, 정사각격자(간격 300 mm), 다트보드(스포크 8 · 링 3), 좌우비대칭격자(간격 150 mm, 오른쪽만) |
| 반복 | 기준 20회, 스윕 8–10회 (모든 시드 고정, 같은 코드는 같은 값) |
| 계산시간 | 1샷 약 0.04 s, 전체 스위트 약 2분 |

## 3.2 재료와 충격압

| 항목 | Al 6061-T6 |
|---|---|
| 밀도 / 음속 | 2700 kg/m³ / 5100 m/s |
| 항복강도 Y / 영률 E | 0.3 GPa / 69 GPa |
| K_IC / G_IC | 29 MPa√m / 약 12,200 J/m² (문헌 대표치, 연성 금속이라 근사) |
| 충격압 P0 = ρ c v / 2 | 68.8 GPa (10 km/s), P0/Y = 230 |

## 3.3 모델 변수와 상태

| 변수 | 기본값 | 상태 |
|---|---|---|
| 홈 깊이 d → 실효 Kt = t/(t−d) | 2.5 mm → 6 (스윕 1.0–2.7 mm) | 설계 변수. 홈 끝 반경 효과 미포함, 3점굽힘시험으로 확인 |
| n (근거리 감쇠지수) | 2.5 | 프로젝트 문서값(벌크), 문헌 범위 2–3 |
| n_far (원거리 감쇠지수) | 1.0 (0.5 동일), 상한 2.5 | 얇은 판 이론 범위 0.5–1, 소산이 있으면 더 큼. 실측 필요 |
| 분쇄 영역 반경 | 벌크 식 r_c = a(P0/Y)^(1/n) = 8.8 a | **박판 보정(3a, 2a)을 민감도로 점검. 실측 필요** |
| Weibull 형상 m / η | 20 / 0.05 | 가정 (η는 결과에 영향 없음) |
| 통제 파편 임계크기 | 7.5 cm | 격자 해상도(약 4 노드) 기준 |
| 파국 문턱 Q* | 40 J/g | 프로젝트 문서 기본값 |
| 자연 파쇄 분포 지수 b / 하한 l_min | 1.71 / 1 mm | NASA 표준 파쇄모형 / 문서값. 민감도 b = 1.5–2.0 |
| 접합부 효율 η | 0.8 (민감도 0.5–0.95) | 문서의 낙관적 가정, **실측 필요** |

# 4. 구성

![데이터 흐름(우측 궤도 모드가 본 보고서의 대상)](outputs/fig_architecture.png){{width=100%}}

| 파일 | 역할 |
|---|---|
| `material.py` | Al 6061 물성, 충격 임피던스 접촉 `shock_impact()`, 홈 깊이→Kt `kt_from_depth()` |
| `geometry.py` | 노치 패턴 선분 생성(11종) |
| `mesh.py` | 불규칙 삼각격자, 노치선과 교차하는 모든 엣지를 노치로 태깅, 클램프·충돌점 지정 |
| `shockfield.py` | **궤도 모드**: 감쇠 충격응력장 파괴 판정, 박판 보정 옵션 `core_cap_radii` |
| `fragments.py` | 연결성분 → 파편, 크기·비산각·패턴준수도 |
| `catastrophic.py` | **파국 모드**: 자연 파쇄 분포 대 노치 셀 분리의 파편 개수·크기 비교 |
| `export_orbital.py`, `export_catastrophic.py` | 본 보고서의 모든 데이터와 그림 생성 |
| `fracture.py`, `energy_sweep.py` 등 | 실험실 모드(130 m/s). 계수 보정용이며 본 보고서 결과에는 쓰지 않음 |

# 5. 작동 방식

1. **격자와 노치.** 육방 배치 점에 지터를 주고 Delaunay 삼각분할한다. 노치 선분과 교차하는 모든 엣지를 노치 엣지로 표시한다. 노치 엣지의 강도는 $Y/K_t$, 파괴에너지는 $G_c/K_t^2$이며 평균 1의 Weibull 산포를 곱한다. $K_t$는 홈 깊이 $d$에서 $K_t=t/(t-d)$로 구한다.
2. **충격압.** $P_0=\\rho_t c_t v/2$, 접촉반경은 충돌체 반지름 $a$로 둔다.
3. **응력장.** 충돌점에서 거리 $r$ 인 엣지 중점의 응력을 근거리($r\\le r_c$)에서 $\\sigma=P_0(a/r)^n$, 원거리에서 $\\sigma=Y(r_c/r)^{{n_{{far}}}}$로 준다. 박판 보정을 쓰면 $r_c$를 $\\kappa a$로 제한하고 구멍 가장자리 응력을 $Y$로 둔다.
4. **파괴 판정.** $\\sigma(r)\\ge$ (엣지 강도)이면 끊는다. 따라서
$$r_c=a\\,(P_0/Y)^{{1/n}},\\qquad r_{{notch}}=r_c\\,K_t^{{1/n_{{far}}}}$$
이고, $r_c$ 안쪽은 패턴과 무관하게 분쇄되며 노치 패턴은 $r_c<r<r_{{notch}}$ 구간에서만 파괴 경로를 지정한다. 파괴에너지는 누적하여 가용량(η·KE)을 넘지 않게 제한한다.
5. **파편 추출.** 남은 결합망의 연결성분이 파편이다. 클램프에 붙은 본체는 제외하고, 임계크기 이상을 **통제 파편**, 분쇄 코어의 낱알을 코어로 구분한다.

6. **파국 모드.** $E_p=KE/M\\ge Q^*$이면 노치 없는 구조는 $N(>L)=(L_{{max}}/L)^b$로 부서진다($L_{{max}}$는 질량 보존으로 결정). 노치 구조는 모든 노치선이 끊어져(파국이면 어디서나 응력이 노치 강도 이상) 격자가 정한 셀로 갈라지고, 셀은 확률 η로 온전히 남으며 나머지 질량과 분쇄 코어 질량은 자연 분포로 돌아간다.

**출력 지표.** 통제 파편 수, 10 cm 이상 파편 수(추적 가능 크기), 최대 파편 특성길이(면적의 제곱근), 분리 질량(면적 × 두께 × 밀도, 패널 질량 대비 %), 패턴준수도, 쏠림도 R(0=등방, 1=한 방향), 비산각 원형 표준편차, 분쇄 반경과 질량.

# 6. 검증

{tI}

공통 모듈은 `verify.py` 자동 검증 10개 항목을 모두 통과하였다. 아래 8.5절의 설계창 실험은 5장의 예측식을 독립적으로 확인하는 검증이기도 하다.

# 7. 파국 영역 실행 결과: 노치 없음 대 노치 있음

충돌 에너지가 구조 전체를 부술 만큼 크면(Ep = KE/M ≥ Q* = 40 J/g) 노치 없는 구조도 국소 손상에 그치지 않고 산산이 부서진다. 아래는 같은 에너지·같은 패널(2 m × 2 m × 3 mm, 32.4 kg)에 대해 두 경우를 비교한 것이다. 충돌체 지름별 Ep는 다음과 같다(고립 패널 기준 지름 2 cm부터 파국).

{tCR}

## 7.1 지름 7 cm, 10 km/s, 20회 (η = 0.8, b = 1.71)

{tCA}

![파국 영역 누적 크기분포(좌)와 지름별 파편 수 변화(우)](outputs/real_cat_fig1.png){{width=100%}}

- 대조군은 1 cm 이상 파편 약 {ctl1:,.0f}개, 최대 약 {ctlL:.0f} cm로 "많고 작은" 쪽이다. 노치 구조는 큰 셀과 줄어든 자연 파쇄 꼬리로 이루어진다. 가장 큰 조각은 정사각격자 약 47 cm, 다트보드 약 96 cm(바깥 링 셀), 비대칭 약 120 cm(노치 없는 쪽 반이 하나의 덩어리로 남음), 단일선 약 157 cm(반쪽 패널)이다. 즉 노치가 성긴 구조는 작은 파편을 줄이는 대신 매우 큰 조각을 남긴다.
- 1 cm 이상 파편은 모든 패턴에서 줄지만(−61 ~ −65 %), 10 cm 이상은 셀 수에 따라 늘거나 준다. 셀이 15개뿐인 다트보드는 줄고, 셀이 45개(정사각격자)·70개(비대칭)인 구조는 대조군보다 많다.
- 감소율은 충돌체 지름에 거의 무관하다. 파국이면 노치선이 모두 끊어진다고 가정했기 때문이며, 지름은 분쇄 코어의 질량만 바꾼다.

충돌체 지름별 대조군 대비 파편 수 변화(1 cm 이상 / 10 cm 이상):

{tCD}

## 7.2 셀 크기 (정사각격자, 지름 7 cm)

{tCB}

![셀 크기에 따른 파편 수 변화](outputs/real_cat_fig2.png){{width=70%}}

셀이 커질수록 1 cm 이상 파편의 감소 폭이 커진다(−29 % → −71 %). 10 cm 이상 파편은 셀이 10–20 cm일 때 대조군의 2–3.5배로 가장 많고, 셀을 45 cm 이상으로 키워야 줄어든다. 셀이 6–8 cm이면 1–10 cm 구간에 셀이 몰려 감소 폭이 작아진다.

## 7.3 가정 민감도 (η, b)

{tCC}

η가 감소율을 사실상 정한다(0.5에서 −37 ~ −55 %, 0.95에서 −77 ~ −86 %). 자연 분포 지수 b의 영향은 작다. 10 cm 이상 파편 수의 부호는 η, b와 무관하게 정사각격자에서는 항상 증가, 다트보드에서는 항상 감소이다.

# 8. 비파국 영역(국소 손상) 실행 결과

이 장의 결과는 충돌 에너지가 구조 전체의 파국 문턱(40 J/g)보다 낮아 대조군이 국소 손상에 그치는 경우에 해당한다. 지름 7 cm 철 구(70.5 MJ)는 질량 1.8 t 이상의 구조에 대해서만 이에 해당하므로, 이 패널은 그런 대형 구조의 일부로 본다. 지름 10 cm와 12.7 cm는 각각 5.1 t, 10.5 t 이상의 구조에 해당한다.

## 7.4 연쇄 파편화 기준: 10 cm–1 m급 파편

프로젝트의 시뮬레이션에서 연쇄 파편화를 일으키는 주범은 10 cm–1 m급 파편이고 1 m 이상은 질량 공급원이다. 그래서 줄여야 할 지표는 1 cm 이상 파편 수가 아니라 이 구간이다. 같은 조건(지름 7 cm, η = 0.8, b = 1.71, 10회)에서 구간별로 다시 비교했다. 면적합은 이 구간 파편의 단면적 합으로 충돌 확률에 비례한다.

{tCE}

- **개수 기준으로는 다트보드가 네 패턴 중 가장 유리하다.** 다트보드(스포크 8, 링 3)는 10 cm–1 m 파편 수가 {ce('dartboard 스포크8 링3','N_trig_10cm_1m_vs_control_pct'):+.0f} %로, 정사각격자(30 cm)의 {ce('square 30cm','N_trig_10cm_1m_vs_control_pct'):+.0f} %와 대조적이다. 이 부호는 η, b에 무관하다(7.3절).
- **그러나 면적합(충돌 확률) 기준으로는 {ce('dartboard 스포크8 링3','A_trig_m2_vs_control_pct'):+.0f} %로 오히려 늘어난다.** 노치 없는 대조군은 10 cm–1 m 구간에 작은 파편이 많고 큰 것이 적어 면적합이 작다. 개수 지표와 면적 지표는 부호가 갈리므로 어느 쪽이 캐스케이드를 더 잘 대변하는지는 프로젝트의 충돌률 모델로 판단해야 한다.
- **셀 수가 적은 다트보드가 두 기준 모두에서 낫다.** 스포크 6, 링 2는 개수 {ce('dartboard 스포크6 링2','N_trig_10cm_1m_vs_control_pct'):+.0f} %, 면적합 {ce('dartboard 스포크6 링2','A_trig_m2_vs_control_pct'):+.0f} %이다. 대신 가장 큰 조각이 약 {ce('dartboard 스포크6 링2','max_cm'):.0f} cm로 1 m를 넘고 그 질량이 {ce('dartboard 스포크6 링2','M_src_kg'):.0f} kg이다(질량 공급원).
- **단일선이 −88 %로 가장 좋아 보이는 것은 착시이다.** 패널이 약 1.5 m 반쪽 둘로 갈라질 뿐이고 그 질량이 {ce('single_line','M_src_kg'):.0f} kg(패널의 대부분)이다.
- 따라서 트리거 구간을 줄이는 것과 1 m 이상 조각을 남기는 것 사이에 교환관계가 있다. 이 둘을 하나의 점수로 합치지 않고 병기한다.

## 7.5 최적 노치 설계 후보 3종

다트보드·방사형·링·정사각격자·삼각격자 25가지를 같은 조건(지름 7 cm, 파국 영역, 8회)에서 η = 0.5–0.95, b = 1.5–2.0의 7가지 가정으로 각각 평가했다. 셀이 1–3개뿐인 설계(링 2개, 방사 6개 등)는 개수가 −75 % 이상 줄어 보이지만 패널이 1.5 m 조각 한두 개로 남을 뿐이라 제외했다. 정사각격자·삼각격자는 면적합이 +50 % 이상 늘어 제외했다. 괄호는 7가지 가정 중 가장 나쁜 경우이다.

{tF3}

- **① 트리거 최소형(스포크 6, 링 2).** 개수와 면적이 모두 줄고 최악 가정에서도 줄어드는 몇 안 되는 설계이다. 대가는 1 m 이상 조각 약 19 kg이다.
- **② 큰 조각 억제형(스포크 4, 링 3).** 가장 큰 조각이 1.1 m 안팎이고 1 m 이상 질량이 약 9 kg으로 작다. 개수는 줄지만 면적은 중립이고 최악 가정에서 늘어난다.
- **③ 가정 강건·단순형(스포크 5, 링 1).** 셀이 6개뿐이라 가공이 단순하고 최악 가정에서도 개수 −25 %, 면적 −27 %이다. 대가는 약 1.6 m 조각 20 kg이다.
- 세 설계 모두 노치는 깊이 2.4 mm 이상(Kt ≥ 5)으로 새겨야 하고, 반복 8회라 약 10 %p 이내의 차이는 구분하지 못한다. 80 mm 실험판에 옮기려면 모든 치수를 1/25로 줄이면 되고(링 반경은 반폭 40 mm의 비율), 이 비교는 η, b, 파국 가정에 의존한다.

## 7.6 10 cm급 최소화 효율 방안: 10 cm 미만 셀

효율을 10 cm 이상 파편 수의 최소화로 정의하면, 셀 크기를 10 cm 아래로 낮추는 방안이 있다. 셀 자체가 10 cm급에 들어가지 않아 10 cm급은 자연 파쇄로 돌아간 질량(분쇄 코어와 접합부 실패 셀)에서만 나온다. 2 m 패널, 지름 7 cm, 6회 평균이다. 10 cm 미만 셀은 격자 간격 10 mm 메시로 계산했다.

{tG6}

- 9 cm 정사각격자는 10 cm 이상 파편이 −66 %로 기존 최선(다트보드 6·2, −50 %)보다 약 15 %p 더 줄고, 1 cm 이상 전체도 대조군보다 적다. 대신 노치 길이가 약 92 m로 다트보드(12 m)의 8배이고, 1–10 cm 파편 감소 폭(−49 %)이 작다.
- **10 cm 절벽.** 셀이 10 cm를 넘으면 모든 셀이 10 cm급이 되어 파편 수가 대조군의 3–6배로 폭증한다(아래 표).

{tH6}

- 셀 한 줄이 끊어지지 않아 두 셀이 붙은 채 분리되면 10 cm를 쉽게 넘으므로, 공칭 7–8 cm 이하로 20–30 % 여유를 둬야 한다.

![정사각격자 8 cm 설계도](outputs/viz5_fine_cell_design.png){{width=95%}}

![미세 셀의 파편화 단계(8 cm 대 11 cm)](outputs/viz6_fine_cell_storyboard.png){{width=88%}}

**η가 지배적이다.** 같은 설계에서 접합부 효율 η만 바꿔도 개선 폭이 기하 변화보다 크다(10 cm 이상 파편 수 변화, 대조군 대비).

{tE6}

![셀 크기에 따른 10 cm급 파편 수(좌)와 η 민감도(우)](outputs/viz7_cliff_and_eta.png){{width=100%}}

분쇄 코어(2.4 kg)가 자연 파쇄로 돌아가는 질량이 하한을 정하며 이론 하한은 약 −88 %이다. η를 0.5에서 0.95로 올리면 같은 9 cm 격자에서 −40 %에서 −81 %로 41 %p 좋아져, 기하를 바꿔 얻는 약 15 %p보다 크다. 따라서 노치 모양을 더 다듬는 것보다 **셀이 온전히 분리되도록 하는 설계와 η의 실측**이 먼저이다. 셀이 작아질수록 접합부가 늘어 η가 낮아질 수 있어 η = 0.8이 유지된다는 가정은 낙관적일 수 있고, 10 cm 미만 파편은 추적되지 않는 사각지대라는 점은 이 모델이 평가하지 못한다.

**권장.** 본 설계는 공칭 7–8 cm 셀의 정사각격자이고(80 mm 실험판에서는 약 3 mm 셀), 먼저 셀을 작게 만들 때 η가 유지되는지 실험으로 확인한다. 유지되면 이 설계가, 그렇지 않으면 7.5절의 다트보드 계열이 더 안전하다.

## 8.1 기준 시나리오: 지름 7 cm, 10 km/s, 20회

{tA}

(n_far=0.5는 1.0과 같고 1.5는 중간이다. 전체는 `real_A_reference_summary.csv`.)

![패턴별 파괴 양상(n_far=1.0)](outputs/real_fig1_patterns.png){{width=100%}}

![비산 방향 로즈 다이어그램(n_far=1.0)](outputs/real_fig2_rose.png){{width=90%}}

- 통제 파편의 최대 크기는 정사각격자 약 30 cm, 다트보드 약 35 cm(바깥 링 셀), 비대칭 약 15.5 cm로 셀 크기와 같고 대부분 10 cm 이상이다.
- 단일선은 패턴준수도 0.58로 선을 따라 갈라지긴 하나 셀을 만들지 못해 큰 분리 파편이 0개이다(코어 낱알은 대조군과 같다).
- 대조군·단일선의 피해는 분쇄 코어(반경 {a(1.0,"control","r_c_cm_mean"):.0f} cm, 약 2.4 kg)와 슬릿뿐이다.

\\clearpage

## 8.2 충돌체 크기 스윕 (n_far=1.0)

{tB}

![분리 질량 비율 대 충돌체 지름](outputs/real_fig3_freed_mass.png){{width=100%}}

지름 1–2 cm에서는 분쇄 반경이 작아 노치 도달 범위 안에 셀이 완성되지 않으므로 큰 통제 파편이 사실상 나오지 않는다(프로젝트 문서의 "파국이 아닌 구멍" 영역). 지름이 커질수록 분리 질량이 늘다가 10 cm 이상에서는 분쇄 코어가 패널을 잠식하여(12.7 cm에서 코어 약 8 kg, 패널의 25 %) 정체하거나 줄어든다. 박판 보정을 넣으면(표 오른쪽, 그림 가운데) 전 구간에서 분리량이 크게 줄고 패턴 순위가 바뀐다.

## 8.3 충돌 속도 스윕 (지름 7 cm, n_far=1.0)

괄호는 분리 질량 비율이다.

{tC}

충격압이 속도에 비례하므로 분쇄반경은 $v^{{0.4}}$로 완만히 늘지만, n_far=1.0에서는 노치 도달 범위가 이미 판 전체를 덮어 분리되는 파편 수가 속도에 거의 둔감하고, 코어가 커지는 만큼 분리 질량이 소폭 줄어든다(정사각격자 75 % → 70 %). 속도에 민감해지는 것은 도달 범위가 제한되는 n_far=2.5 쪽이다.

\\clearpage

## 8.4 홈 깊이(Kt) 민감도 (지름 7 cm, 통제 파편 수)

{tD}

![홈 깊이에 따른 통제 파편 수](outputs/real_fig7_Kt.png){{width=85%}}

n_far=1.0에서는 깊이 2.4 mm(판 두께의 80 %, Kt 5) 이상에서 도달 범위가 판 전체를 덮어 더 늘지 않는다(포화). 깊이 1.5 mm(Kt 2)에서는 정사각격자·비대칭이 포화값의 약 10–17 %(다트보드 44 %), 1.0 mm에서는 5 % 이하로 급감한다. 얇고 연성인 판에서 노치가 효과를 내려면 **남은 두께가 0.6 mm 이하인 깊은 스코어**가 필요하다는 뜻이다. n_far=2.5에서는 깊이를 늘릴수록 계속 개선된다.

## 8.5 노치 간격의 설계창 (정사각격자, 지름 3.5 cm)

격자 간격이 분쇄 반경 대비 너무 크면 노치가 셀의 바깥 변까지 닿지 못해 파편이 나오지 않는다. 예측 한계는 $d_{{max}}\\approx r_c K_t^{{1/n_{{far}}}}/\\sqrt{{2}}$이다.

{tE}

![정사각격자 설계창](outputs/real_fig4_window.png){{width=72%}}

관측된 한계가 예측과 일치한다. 설계 규칙은 **노치 간격 d ≤ r_c Kt^(1/n_far)/√2** 이고, 그 안에서 가능한 한 큰 간격이 큰 파편을 만든다.

## 8.6 비대칭 격자(half_grid)의 간격 법칙 (지름 7 cm)

{tF}

![half_grid 간격에 따른 크기·개수·쏠림도](outputs/real_fig5_halfgrid_tradeoff.png){{width=100%}}

최대 파편이 격자 간격과 같고(지수 약 1), 개수는 간격의 −2제곱으로 줄며(면적 법칙), **쏠림도는 간격과 무관하게 0.64 부근에서 일정하다.** 쏠림도와 파편 크기 사이에 교환관계가 없다는 뜻이다. 130 m/s 실험실 시뮬레이션에서 보였던 교환관계는 노치 없는 쪽의 무작위 균열과의 경쟁에서 생긴 것인데 본 응력장 모델에는 그 경쟁이 없다. 실제로는 노치 없는 영역의 미세 균열이 일부 남을 수 있어 0.64는 상한에 가깝게 읽어야 한다.

\\clearpage

## 8.7 크기 분포 (지름 7 cm, n_far=1.0, 샷당 평균)

{tG}

![누적 크기분포와 구간별 개수](outputs/real_fig6_sizes.png){{width=100%}}

누적분포의 7.5–30 cm 구간 멱지수(N(>L) ~ L^k):

{tGs}

정사각격자와 다트보드는 −0.6~−0.8로 매우 완만하다. 자연 파쇄(NASA 표준 파쇄모형 −1.71)보다 훨씬 큰 파편에 질량이 몰려 있다는 뜻이며 노치 설계가 크기 분포를 셀 크기 부근으로 압축한다는 목표와 일치한다. n_far=2.5에서는 도달 범위가 줄어 분포가 가팔라진다. 비대칭 격자의 −4.7은 셀 크기(15 cm)가 단일하여 20 cm 이상 파편이 없는 데서 오는 값이다.

## 8.8 비산각과 파편화 강도의 관계

{int(H.n_configs)}개 조건(충돌체 크기·속도·홈 깊이·n_far·패턴 조합)의 평균을 모아 상관을 구했다.

| 구분 | 파편 수 대 비산각 SD | 최대파편 대 비산각 SD |
|---|---|---|
| 패턴을 섞어 계산 | {H.pooled_r_count_vs_scatter:+.2f} | {H.pooled_r_max_vs_scatter:+.2f} |
| 패턴·n_far별 평균을 뺀 뒤 계산 | {H.within_r_count_vs_scatter:+.2f} | {H.within_r_max_vs_scatter:+.2f} |

패턴을 섞으면 큰 상관이 나오지만 이는 대칭 패턴(큰 셀, 등방)과 비대칭 패턴(작은 셀, 쏠림)이 서로 다른 값을 갖는 패턴 간 차이 때문이다. 같은 패턴 안에서 조건을 바꿔 강도를 움직이면 상관이 사라진다.

## 8.9 박판 보정 민감도 (지름 7 cm)

프로젝트 문서의 분쇄 영역 식은 두꺼운 구조용이다. 3 mm 박판에서는 구멍이 충돌체 지름의 몇 배 수준으로 작을 수 있어, 구멍 반경을 충돌체 반지름 $a$의 3배 또는 2배로 제한하고 구멍 가장자리 응력을 $Y$로 둔 경우를 비교했다(벌크 식은 8.8 $a$).

{tJ}

구멍을 작게 잡으면 분쇄 코어 질량은 2.4 kg에서 0.3 kg 이하로 줄지만, 노치 도달 반경($r_c K_t^{{1/n_{{far}}}}$)도 함께 줄어 분리되는 질량이 급감한다. 박판 보정(3a)에서 n_far=1.0의 분리 질량은 격자 {PCT(j("3 a",1.0,"square_grid","freed_frac_mean"))} %, 다트보드 {PCT(j("3 a",1.0,"dartboard","freed_frac_mean"))} %, 비대칭 {PCT(j("3 a",1.0,"half_grid","freed_frac_mean"))} %로, 벌크(73, 36, 36 %)의 1/4–1/9이다. 이 보정은 구멍 가장자리 응력을 $Y$로 둔다는 가정에 의존하므로 보수적인 하한이다.

## 8.10 분쇄 코어 낱알까지 포함한 분리량 (지름 7 cm)

통제 파편만 세면 대조군이 "0"으로 보이지만, 분쇄 코어의 낱알은 모든 패턴에서 같다.

{tK}

- 작은 낱알 수(약 860개)는 20 mm 격자 해상도가 정한 값이다. 실제 미세 파편은 훨씬 많고 크기 분포를 따라 mm 이하까지 이어지지만 이 모델은 분해하지 못한다. 패턴과 무관하다는 점은 구조적으로 같다.
- 분리 질량 총량은 대조군 2.4 kg(7 %)에서 정사각격자 26 kg(80 %, n_far=1.0)까지 늘어난다. 노치가 **큰 조각을 위성 본체에서 떼어내기** 때문이다. 이 조각들이 원래는 본체에 붙어 있었을 패널이라면 노치는 큰 파편을 새로 만드는 셈이다.
- 노치가 파편 수를 줄이는 효과는 구조가 어차피 산산이 부서지는 파국 영역에서 생기며 7장에서 비교했다. 이 장의 비파국 영역에서는 노치가 큰 조각을 새로 만들 뿐이다.

# 9. 한계와 실측 연결

- **분쇄 영역(구멍) 반경이 가장 큰 불확실성이다.** 벌크 식과 박판 보정 사이에서 분리 질량이 4–9배 달라지고 패턴 순위가 바뀐다. 박판에서 실제로 어떤 형태로 파괴되는지는 이 모델 밖이다.
- n_far도 불확실하나, 얇은 판 범위(≤1)에서는 결과가 포화되어 영향이 작다. 소산·소성으로 실제 값이 더 크면 2.5 쪽 결과에 가까워진다.
- 응력장은 거리만의 함수인 결정론적 모델이라 균열 선단의 응력 집중, 판의 굽힘 진동, 박리(spall)를 포함하지 않는다. Al은 연성 금속이라 취성 파괴 가정과 Kt = t/(t−d) 근사도 거칠다.
- **파국 영역의 결과는 처방된 가정에 의존한다.** 자연 분포 지수(b=1.71), 가장 큰 파편 규칙(N(>L_max)=1), 접합부 효율 η, "파국이면 모든 노치선이 끊어진다"는 가정을 입력으로 쓴다. 감소율은 사실상 η가 정하므로 η의 실측이 가장 중요하다.
- 파편 속도와 궤도 확산은 계산하지 않았다. 통제 파편의 분리 개수·질량까지만 예측한다.
- 에너지 사용량이 운동에너지의 1e-4 미만이라 η에는 둔감하지만, 실제로는 용융·증발에 대부분의 에너지가 쓰여 응력장 가정 자체가 근사임을 뜻한다.

**실측으로 확정하기.** Kt는 홈 깊이를 정해 만든 시편으로 3점굽힘시험(Kt = P_무노치 / P_노치)을 해서 위의 t/(t−d)와 대조한다. n_far는 130 m/s 실험에서 노치를 따라 균열이 간 최대 거리 $r_{{reach}}$와 크레이터 반경 $r_c$로 $n_{{far}}=\\ln K_t/\\ln(r_{{reach}}/r_c)$로 역산한다. 구멍 반경은 실사격 후 시편의 구멍·분쇄 영역을 충돌체 지름과 비교해 재면 된다.

# 10. 재현 방법과 파일

```
python verify.py            # 공통 모듈 자동 검증 10항목
python export_orbital.py    # 비파국(국소 손상) 영역 전체 실행 (약 2분)
python export_catastrophic.py  # 파국 영역 비교 (약 1분)
python build_report_real.py # 이 PDF 생성
```

데이터(`outputs/data_real/`, Excel에서 바로 열리는 UTF-8 CSV): real_A_reference_summary / shots / fragments, real_B_projectile_size_sweep, real_C_velocity_sweep, real_D_depth_Kt_sensitivity, real_E_design_window, real_F_half_grid_tradeoff / scaling_laws, real_G_size_bins / size_slopes, real_H_scatter_vs_intensity, real_I_checks, real_J_thin_plate_core, real_J2_thin_plate_size_sweep, real_K_total_detached, cat_A_diameter_sweep, cat_B_cell_size_sweep, cat_C_assumption_sensitivity, cat_D_cumulative_N, cat_regime_table.
'''
Path("report_real.md").write_text(md, encoding="utf-8")
r = subprocess.run(["pandoc", "report_real.md", "-o", "fracsim_요약보고서_실제조건.pdf", "--pdf-engine=xelatex", "-V", "mainfont=Noto Sans CJK KR",
                    "-V", "monofont=Noto Sans Mono CJK KR", "--resource-path=."], capture_output=True, text=True, env={**os.environ, "TEXINPUTS": "./texstub:"})
print(r.returncode, "\n".join(l for l in r.stderr.splitlines() if "Missing" in l or "rror" in l)[:1200])
