# -*- coding: utf-8 -*-
"""seeding.py -- 실행마다 같은 결과가 나오도록 키 조합에서 고정 시드를 만든다.
(내장 hash()는 문자열에 대해 프로세스마다 값이 달라져 이전 버전은 실행마다 결과가 조금씩 달랐다.)"""
import zlib

def stable_seed(*keys) -> int:
    return zlib.crc32(repr(keys).encode("utf-8")) % (2**31)
