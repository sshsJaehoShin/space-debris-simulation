# -*- coding: utf-8 -*-
"""
kfont.py
========
matplotlib에서 한글이 네모(□)로 깨지는 문제를 OS에 무관하게 해결한다.

이전 버전은 컨테이너 환경에만 있는 특정 경로
(/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc)를 하드코딩했는데,
로컬 PC(Windows/macOS/사용자 Linux)에는 그 파일이 당연히 없어서
"findfont: Font family 'Noto Sans CJK JP' not found" 경고가 났던 것이다.
이 모듈은 시스템에 이미 설치돼 있는 한글 폰트를 이름으로 자동 탐색해 쓴다.
"""
from __future__ import annotations
import re
import matplotlib.font_manager as fm


# 흔히 쓰이는 한글 폰트 이름들 -- OS 기본폰트를 우선순위로 둔다
_CANDIDATES = [
    "Malgun Gothic",        # Windows 기본 내장
    "Apple SD Gothic Neo",  # macOS 기본 내장
    "AppleGothic",          # macOS 구버전
    "NanumGothic",          # Linux에 흔히 설치됨 (fonts-nanum 패키지)
    "NanumBarunGothic",
    "Noto Sans CJK KR",
    "Noto Sans KR",
    "Noto Sans CJK JP",
    "UnDotum",
    "Batang",
    "Gulim",
]


def set_korean_font(plt) -> str | None:
    """matplotlib rcParams에 사용 가능한 한글 폰트를 설정한다.
    성공하면 폰트 이름을, 못 찾으면 None을 반환하고 콘솔에 안내를 출력한다."""
    plt.rcParams["axes.unicode_minus"] = False  # 폰트와 무관하게 항상 적용

    available = {f.name for f in fm.fontManager.ttflist}

    for name in _CANDIDATES:
        if name in available:
            plt.rcParams["font.family"] = name
            return name

    # 정확한 이름 매칭에 실패하면, 설치된 폰트 중 한글 관련 이름을 폭넓게 재탐색
    pattern = re.compile(r"gothic|nanum|malgun|dotum|batang|gulim|cjk|sans kr", re.I)
    for f in fm.fontManager.ttflist:
        if pattern.search(f.name):
            plt.rcParams["font.family"] = f.name
            return f.name

    print("[경고] 시스템에서 한글 폰트를 찾지 못했습니다 -- 그래프의 한글이 네모(□)로 나올 수 있습니다.")
    print("  · Windows: 보통 '맑은 고딕'이 기본 설치돼 있어야 합니다. 그래도 안 되면")
    print("    아래 캐시 삭제 후 다시 실행해보세요: %LOCALAPPDATA%\\matplotlib 폴더 삭제")
    print("  · macOS: 'Apple SD Gothic Neo'가 기본 내장입니다. 안 되면 아래 캐시 삭제:")
    print("    rm -rf ~/.cache/matplotlib (또는 ~/Library/Caches/matplotlib)")
    print("  · Linux: sudo apt install fonts-nanum  (또는 fonts-noto-cjk) 설치 후")
    print("    rm -rf ~/.cache/matplotlib 로 캐시를 지우고 다시 실행하세요.")
    print("  (그래프 자체의 계산 결과는 폰트와 무관하게 정상입니다 -- 한글 표시만의 문제입니다.)")
    return None
