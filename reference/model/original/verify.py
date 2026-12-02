# -*- coding: utf-8 -*-
"""
verify.py
=========
fracsim 시뮬레이터의 물리적 타당성을 점검하는 자동 검증 스크립트.
leosim 프로젝트의 verify.py와 같은 관례를 따른다 (번호 매긴 항목, 통과/실패 출력).
"""
import numpy as np
from fracsim.mesh import build_specimen
from fracsim.fracture import run_impact, crush_radius_mm
from fracsim.fragments import compute_metrics
from fracsim import material as mat
from fracsim import geometry

PASS, FAIL = [], []


def check(name, cond, detail=""):
    tag = "PASS" if cond else "FAIL"
    (PASS if cond else FAIL).append(name)
    print(f"[{tag}] {name}" + (f" -- {detail}" if detail else ""))


contact = mat.hertz_impact(0.00088, 130.0, 0.003, mat.PMMA)
ke = mat.projectile_KE(0.00088, 130.0)

# [1] 운동에너지가 방법서 목표치(7.44 J)와 일치하는가
check("[1] 발사체 운동에너지 = 방법서 목표 7.44 J",
      abs(ke - 7.44) < 0.02, f"계산값 {ke:.3f} J")

# [2] 접촉압이 PMMA 강도를 넘어 즉시분쇄가 물리적으로 타당한 상황인가
ratio = contact.contact_pressure_Pa / mat.PMMA.sigma_f
check("[2] 접촉압/PMMA강도 비 > 1 (즉시분쇄 영역 존재 근거)",
      ratio > 1.0, f"비율 {ratio:.1f}")

# [3] 분쇄반경은 재료·발사체 물성에서만 나오므로 노치 패턴과 무관하게 동일해야 함
rng = np.random.default_rng(7)
r_list = []
for pat in ["control", "single_line", "square_grid", "dartboard"]:
    sp = build_specimen(pat, rng=np.random.default_rng(7))
    res = run_impact(sp, contact=contact, E_avail_J=0.5 * ke, Kt=6.0, rng=np.random.default_rng(7))
    r_list.append(res.crush_radius_mm)
check("[3] 분쇄반경이 패턴과 무관하게 동일함(재료물성만의 함수)",
      np.allclose(r_list, r_list[0], atol=1e-9), f"반경들={[f'{r:.3f}' for r in r_list]}")

# [4] 에너지예산=0이면 RFM 2차파괴가 전혀 진행되지 않아야 함(즉시분쇄 코어만 남음)
sp = build_specimen("dartboard", rng=np.random.default_rng(3))
res_zero = run_impact(sp, contact=contact, E_avail_J=0.0, Kt=6.0, rng=np.random.default_rng(3))
check("[4] 에너지예산 0 -> RFM 단계에서 끊어진 엣지 0개",
      len(res_zero.broken_order) == 0, f"끊어진 엣지 {len(res_zero.broken_order)}개")

# [5] 에너지 사용량이 항상 예산 이하인가 (여러 패턴·시드에 대해)
ok = True
for pat in ["control", "single_line", "square_grid", "dartboard"]:
    for seed in range(3):
        rng2 = np.random.default_rng(seed)
        sp2 = build_specimen(pat, rng=rng2)
        r2 = run_impact(sp2, contact=contact, E_avail_J=0.5 * ke, Kt=6.0, rng=rng2)
        if r2.energy_used_J > 0.5 * ke + 1e-9:
            ok = False
check("[5] 에너지 사용량이 항상 예산(E_avail) 이하", ok)

# [6] 노치 응력집중계수 Kt가 클수록 패턴준수도(노치를 따라 끊어지는 비율)가 높아져야 함.
# 약한고리(Weibull) 확률산포 때문에 단일 시드로는 계단마다 단조증가가 보장되지
# 않으므로(샘플링 노이즈), 여러 시드 평균으로 추세만 확인한다.
kt_values = [1.5, 3.0, 6.0, 12.0]
compliances = []
for kt in kt_values:
    fracs = []
    for seed in range(6):
        rngk = np.random.default_rng(seed)
        spk = build_specimen("square_grid", rng=rngk)
        rk = run_impact(spk, contact=contact, E_avail_J=0.5 * ke, Kt=kt, rng=rngk)
        fracs.append(np.mean([b[1] for b in rk.broken_order]) if rk.broken_order else 0.0)
    compliances.append(np.mean(fracs))
check("[6] Kt 증가 -> 패턴준수도 평균값이 뚜렷하게 증가(6시드 평균)",
      compliances[-1] > compliances[0] + 0.15,
      f"Kt={kt_values} -> 평균준수도={[f'{c:.2f}' for c in compliances]}")

# [7] 격자 간격이 좁을수록(더 촘촘한 노치) 최대 파편 특성길이가 작아지는 경향
maxlens = []
for spacing in [20.0, 12.0, 6.0]:
    rng4 = np.random.default_rng(23)
    sp4 = build_specimen("square_grid", rng=rng4, pattern_kwargs={"spacing_mm": spacing})
    r4 = run_impact(sp4, contact=contact, E_avail_J=0.5 * ke, Kt=8.0, rng=rng4)
    m4 = compute_metrics(r4)
    maxlens.append(m4.max_fragment_char_length_mm)
check("[7] 격자 간격 축소(20->12->6mm) -> 최대 파편 특성길이 감소 경향",
      maxlens[0] >= maxlens[2],
      f"간격=[20,12,6]mm -> 최대파편={[f'{m:.1f}' for m in maxlens]}mm")

# [8] 대조군은 노치가 없으므로 패턴준수도가 정의되지 않아야 함(None) 혹은 0
rng5 = np.random.default_rng(5)
sp5 = build_specimen("control", rng=rng5)
r5 = run_impact(sp5, contact=contact, E_avail_J=0.5 * ke, Kt=6.0, rng=rng5)
m5 = compute_metrics(r5)
check("[8] 대조군 패턴준수도 = 0 (노치 자체가 없음)",
      m5.pattern_compliance == 0.0 or m5.pattern_compliance is None)

# [9] 10종 패턴 기하 생성이 모두 예외 없이 동작하는가 (스모크 테스트)
ok_geo = True
for name in geometry.PATTERNS:
    try:
        segs = geometry.build_pattern(name, 80.0)
    except Exception as e:
        ok_geo = False
        print("   ", name, "실패:", e)
check("[9] 10종 노치 패턴 기하 생성 스모크 테스트", ok_geo)

# [10] 대칭패턴(정사각격자)+중심충돌 시 비산각이 사방으로 고르게 퍼짐(등방성) 확인
# -- 여러 시드 평균 mean-resultant-length R이 뚜렷하게 1보다 작아야(비등방 아님) 함
angles_all = []
for seed in range(8):
    rng6 = np.random.default_rng(seed)
    sp6 = build_specimen("square_grid", rng=rng6, impact_offset_mm=(0.0, 0.0))
    r6 = run_impact(sp6, contact=contact, E_avail_J=0.5 * ke, Kt=6.0, rng=rng6)
    m6 = compute_metrics(r6)
    angles_all.extend(m6.scatter_angles_deg.tolist())
if angles_all:
    rad = np.radians(angles_all)
    R = np.sqrt(np.mean(np.cos(rad)) ** 2 + np.mean(np.sin(rad)) ** 2)
else:
    R = 1.0
check("[10] 중심충돌+대칭패턴 -> 비산각 평균결과길이 R이 0에 가까움(등방 산란)",
      R < 0.3, f"R={R:.3f} (전체 표본 {len(angles_all)}개)")

print()
print(f"=== 총 {len(PASS)+len(FAIL)}개 항목 중 {len(PASS)}개 통과, {len(FAIL)}개 실패 ===")
if FAIL:
    print("실패 항목:", FAIL)
