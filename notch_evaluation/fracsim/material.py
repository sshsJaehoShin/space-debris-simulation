# -*- coding: utf-8 -*-
"""
material.py
===========
아크릴(PMMA) 시편과 크롬강 발사체의 물성치, 그리고 Hertz 충돌이론에 기반한
접촉력·에너지 계산을 담당한다.

모든 값은 SI 단위(m, kg, s, Pa, J)를 기본으로 하고, 시편 기하는 mm 단위를
쓰는 다른 모듈과의 경계에서만 변환한다.

참고문헌
--------
- PMMA 물성: 일반 캐스트 아크릴판 표준치 종합
  (density ~1180 kg/m^3, E ~3.0-3.3 GPa, tensile/flexural strength
  ~60-80 MPa, K_IC ~0.9-1.6 MPa*sqrt(m))
- 52100 크롬강(베어링볼): density ~7830 kg/m^3, E ~200 GPa, nu ~0.3
- Hertz 충돌이론: Timoshenko, S. & Goodier, J.N., "Theory of Elasticity"
  -- 구 하나가 탄성 반무한체(또는 박판)에 충돌할 때 접촉력-압입량 관계
  F = k_H * delta^(3/2), k_H = (4/3) E* sqrt(R) 로부터
  에너지보존(모든 운동에너지가 접촉 위치에너지로 전환된다고 가정)으로
  최대 접촉력을 유도한다. 이 근사는 delta_max << R 일 때 가장 정확하며,
  본 시나리오처럼 delta_max/R 가 크면(강한 국소파쇄 예상) 상한 추정치로
  읽어야 한다 -- 실측(크로노그래프 + 고속카메라)으로 보정이 필요하다.
"""

from __future__ import annotations
from dataclasses import dataclass
import numpy as np


@dataclass(frozen=True)
class Material:
    name: str
    density: float          # kg/m^3
    E: float                # Pa, 영률
    nu: float                # 포아송비
    sigma_f: float | None = None   # Pa, 인장/굴곡 강도 (파괴시편 재질에만 필요)
    K_IC: float | None = None      # Pa*sqrt(m), 파괴인성 (파괴시편 재질에만 필요)

    @property
    def G_IC(self) -> float:
        """평면응력 가정 하 임계 에너지 해방률 G_IC = K_IC^2 / E [J/m^2].

        박판(두께 << 균열길이)이므로 평면응력이 평면변형률보다 적절한 근사다.
        """
        if self.K_IC is None:
            raise ValueError(f"{self.name}: K_IC가 정의되지 않음")
        return self.K_IC ** 2 / self.E


# 아크릴(PMMA) -- 시편 재질. 범위값 중 대표치를 채택했으며, 실제 구매한
# 판재 로트로 3점 굽힘시험을 해서 sigma_f, K_IC를 실측 대체하는 것을 권장한다.
PMMA = Material(
    name="PMMA(아크릴)",
    density=1180.0,
    E=3.2e9,
    nu=0.37,
    sigma_f=70e6,
    K_IC=1.2e6,
)

# 크롬강(52100) -- 발사체 재질. 강도/인성은 발사체가 거의 변형하지 않는다고
# 보므로 필요 없고, Hertz 접촉계산에 쓰는 E, nu, density만 있으면 된다.
CHROME_STEEL = Material(
    name="크롬강(52100)",
    density=7830.0,
    E=200e9,
    nu=0.30,
)


# 알루미늄 6061-T6 -- 실제 위성 구조 패널 재질(프로젝트 문서 claude_유도균열_파편화형태설계.md의
# 기준 재질과 동일: rho=2700, c=5100 m/s, Y=0.3 GPa). K_IC는 문헌 대표치이며 연성 금속이라
# 취성 파괴 가정(Griffith)은 근사에 불과하다.
AL6061 = Material(
    name="Al 6061-T6",
    density=2700.0,
    E=69e9,
    nu=0.33,
    sigma_f=0.3e9,
    K_IC=29e6,
)
AL6061_SOUND_SPEED = 5100.0  # m/s


def combined_modulus(mat1: Material, mat2: Material) -> float:
    """Hertz 접촉에 쓰는 등가 탄성계수 E* = 1 / [(1-nu1^2)/E1 + (1-nu2^2)/E2]."""
    return 1.0 / ((1 - mat1.nu ** 2) / mat1.E + (1 - mat2.nu ** 2) / mat2.E)


def projectile_KE(mass_kg: float, v_ms: float) -> float:
    return 0.5 * mass_kg * v_ms ** 2


@dataclass(frozen=True)
class ImpactContact:
    """Hertz 충돌 해석 결과 (진단/보고용 + 시뮬레이션 하중 입력)."""
    F_max_N: float          # 최대 접촉력
    delta_max_m: float      # 최대 압입량
    contact_radius_m: float
    contact_pressure_Pa: float
    k_hertz: float           # F = k_hertz * delta^1.5 의 계수
    small_deformation_ok: bool  # delta_max / R < 0.2 인지 (Hertz 근사 유효성)


def hertz_impact(mass_kg: float, v_ms: float, ball_radius_m: float,
                  target: Material, projectile: Material = CHROME_STEEL) -> ImpactContact:
    """구형 발사체가 평판에 수직 충돌할 때의 Hertz 접촉 피크값을 계산한다.

    에너지보존: (1/2) m v^2 = integral_0^delta_max F(delta') d(delta')
                            = (2/5) k_H * delta_max^(5/2)
    로부터 delta_max, F_max = k_H * delta_max^1.5 를 얻는다.
    """
    E_star = combined_modulus(projectile, target)
    k_h = (4.0 / 3.0) * E_star * np.sqrt(ball_radius_m)

    KE = projectile_KE(mass_kg, v_ms)
    delta_max = (5.0 * KE / (2.0 * k_h)) ** 0.4
    F_max = k_h * delta_max ** 1.5
    a_contact = np.sqrt(ball_radius_m * delta_max)
    p_contact = F_max / (np.pi * a_contact ** 2)
    small_def_ok = (delta_max / ball_radius_m) < 0.2

    return ImpactContact(
        F_max_N=F_max,
        delta_max_m=delta_max,
        contact_radius_m=a_contact,
        contact_pressure_Pa=p_contact,
        k_hertz=k_h,
        small_deformation_ok=small_def_ok,
    )


def notch_sigma(sigma_bulk: float, Kt: float) -> float:
    """노치부 유효 강도 = 벌크강도 / 응력집중계수."""
    return sigma_bulk / Kt


def notch_G_c(Gc_bulk: float, Kt: float) -> float:
    """노치부 유효 파괴에너지. sigma ~ sqrt(G*E) 관계에서 G ~ sigma^2 이므로
    응력집중계수 Kt 만큼 강도가 줄면 에너지는 Kt^2 만큼 줄어든다고 근사한다.
    (이미 존재하는 홈을 마저 가르는 데는 새 균열을 여는 것보다 훨씬 적은
    에너지가 든다는 물리적 직관과 부합)
    """
    return Gc_bulk / (Kt ** 2)


def shock_impact(v_ms: float, proj_radius_m: float, target: Material,
                  c_target_ms: float) -> ImpactContact:
    """초고속(km/s급) 충돌의 충격압 근사 -- 프로젝트 문서와 같은 식 P0 = rho_t * c_t * v / 2.

    Hertz 탄성접촉은 km/s 영역에서 성립하지 않으므로 접촉반경=발사체 반지름,
    접촉압=충격 임피던스 근사로 대체한다. F_max = P0 * pi * a^2.
    """
    P0 = target.density * c_target_ms * v_ms / 2.0
    a = proj_radius_m
    return ImpactContact(
        F_max_N=P0 * np.pi * a ** 2, delta_max_m=a, contact_radius_m=a,
        contact_pressure_Pa=P0, k_hertz=float("nan"), small_deformation_ok=False,
    )


def kt_from_depth(thickness_mm: float, depth_mm: float) -> float:
    """연성 금속 판에 판 한쪽에서 판 홈(스코어)을 팠을 때의 실효 Kt = t / (t - d).

    홈이 강도를 깎는 정도가 주로 '남은 두께'로 정해진다는 단면 감소 근사이다.
    홈 끝 반경에 의한 국소 응력집중은 포함하지 않으므로, 실제 값은 3점굽힘시험
    (Kt = P_무노치 / P_노치)으로 확인해야 한다.
    """
    if not 0.0 <= depth_mm < thickness_mm:
        raise ValueError("홈 깊이는 0 이상, 판 두께 미만이어야 한다")
    return thickness_mm / (thickness_mm - depth_mm)
