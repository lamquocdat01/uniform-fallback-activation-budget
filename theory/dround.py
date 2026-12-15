# -*- coding: utf-8 -*-
"""dround.py -- directed decimal rounding for printed bounds (added after the independent proof check).

A printed LOWER bound (exponent ln r, fraction of a barrier, reduction factor) is rounded DOWN; a printed UPPER bound
(ratio C*/lower bound, class-bracket ratio) is rounded UP. Uses the exact decimal expansion of the float (Decimal), so
a value such as 0.344983 prints as 0.344 with d = 3, never 0.345.
"""
from __future__ import annotations

from decimal import Decimal, ROUND_CEILING, ROUND_FLOOR


def down(x, d=3):
    """round towards -inf to d decimals; returns a str."""
    if x is None:
        return "—"
    q = Decimal(1).scaleb(-d)
    return str(Decimal(x).quantize(q, rounding=ROUND_FLOOR))


def up(x, d=3):
    """round towards +inf to d decimals; returns a str."""
    if x is None:
        return "—"
    q = Decimal(1).scaleb(-d)
    return str(Decimal(x).quantize(q, rounding=ROUND_CEILING))


def down_f(x, d=3):
    return None if x is None else float(down(x, d))


def up_f(x, d=3):
    return None if x is None else float(up(x, d))


if __name__ == "__main__":
    assert down(0.344983) == "0.344" and down(0.663633) == "0.663" and down(1.289587) == "1.289"
    assert up(3.78651, 2) == "3.79" and down(1.99090, 2) == "1.99" and down(0.86967) == "0.869"
    print("ok")
