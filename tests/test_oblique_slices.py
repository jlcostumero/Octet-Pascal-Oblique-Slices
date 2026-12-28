#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Exact pytest suite for OP-2026-01F (oblique planar slices of the d-dim GRZ family)."""
from __future__ import annotations

import json
import math
from fractions import Fraction
from pathlib import Path

import sympy as sp

STUDY_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = STUDY_DIR / "data"


def _slice_seq(w: tuple[int, ...], alpha: int | Fraction, max_n: int) -> list[int | Fraction]:
    W = sum(w)
    S: list[int | Fraction] = [0] * (max_n + 1)
    S[0] = 1
    for n in range(1, max_n + 1):
        val: int | Fraction = 0
        for wi in w:
            if n >= wi:
                val += S[n - wi]
        if n >= W:
            val -= alpha * S[n - W]
        S[n] = val
    return S


def test_theorem_b_symbolic_factorization() -> None:
    t, k, m = sp.symbols("t k m", positive=True, integer=True)
    for d in (3, 4, 5, 6):
        c = d - 1
        u = c * t ** k
        ac = c ** c
        P_orig = 1 - c * t ** k - t ** m + ac * t ** (c * k + m)
        P_fact = (1 - u) * (1 - t ** m * sum(u ** j for j in range(c)))
        assert sp.simplify(sp.expand(P_orig - P_fact)) == 0


def test_theorem_b_implicit_derivative_identity() -> None:
    rho, c, x = sp.symbols("rho c x", real=True)
    g0 = rho / (1 - c * rho)
    gphi = (rho * x - c * rho ** 2) / (1 - 2 * c * rho * x + c ** 2 * rho ** 2)
    rhs = rho * (1 - x) * (1 + c * rho) / ((1 - c * rho) * (1 - 2 * c * rho * x + c ** 2 * rho ** 2))
    assert sp.simplify(g0 - gphi - rhs) == 0


def test_theorem_a_one_line_bound() -> None:
    # For m >= 2, Q(1/(d-1)) = (d-1)^(1-m) - 1 < 0 forces s > 1/(d-1).
    for d in range(3, 8):
        for m in range(2, 15):
            assert (d - 1) ** (1 - m) - 1 < 0


def test_exact_225_transition() -> None:
    s4 = _slice_seq((2, 2, 5), 4, 400)
    assert all(v >= 0 for v in s4)
    s401 = _slice_seq((2, 2, 5), Fraction(401, 100), 1480)
    first_neg = next((n for n, v in enumerate(s401) if v < 0), None)
    assert first_neg == 1471


def test_exact_123_rational_resonance() -> None:
    t = sp.Symbol("t")
    Q = 5 * t + 4 * t ** 2 + 3 * t ** 3 - 6
    assert sp.factor(Q) == (3 * t - 2) * (t ** 2 + 2 * t + 3)
    P = 1 - t - t ** 2 - t ** 3 + sp.Rational(297, 64) * t ** 6
    assert P.subs(t, sp.Rational(2, 3)) == 0
    assert sp.diff(P, t).subs(t, sp.Rational(2, 3)) == 0


def test_summary_metrics_ssot() -> None:
    summary = json.loads((OUT_DIR / "summary_metrics.json").read_text(encoding="utf-8"))
    assert summary["theorem_a_cases_passed"] == summary["theorem_a_cases_tested"] == 120
    assert summary["theorem_b_derivative_cases_passed"] == summary["theorem_b_derivative_cases_tested"] == 12
    assert summary["exact_check_225_alpha_4_first_neg"] is None
    assert summary["exact_check_225_alpha_401_first_neg"] == 1471
    assert summary["exact_check_225_alpha_star_first_neg"] == 27
    assert math.isclose(float(summary["boundary_alpha_over_inv_eps_L_at_min"]), 1.0, abs_tol=0.1)
