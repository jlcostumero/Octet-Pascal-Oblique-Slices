#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
OP-2026-01F — Exact Symbolic & Numerical Verification Suite.

Computes and verifies:
  - Lemma 1: Scale invariance, AM-GM lower bound alpha_*(w) >= (d-1)^(d-1)
  - Theorem A: w = (1,...,1,m), d=3..6, m=1..30 -> alpha_pos = alpha_*
  - Theorem B: w = (k,...,k,m), symbolic factorization & implicit derivative proof
  - Simplex phase diagram (primitive d=3 triples)
  - Boundary asymptotics (1,1,eps) as eps -> 0+
  - Rational resonance search (primitive d=3 triples, W <= 40)
  - Exact Fraction sign checks and OEIS candidate exports

Outputs are written strictly to `data/`.
"""
from __future__ import annotations

import csv
import json
import math
from fractions import Fraction
from math import gcd
from pathlib import Path

import numpy as np
import sympy as sp

STUDY_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = STUDY_DIR / "data"
OUT_DIR.mkdir(parents=True, exist_ok=True)


def solve_double_root(weights: tuple[float, ...]) -> tuple[float, float]:
    """Solve Q(t) = sum((W - w_i)*t^w_i) - W = 0 for unique positive root s and alpha_*."""
    W = sum(weights)

    def Q(t: float) -> float:
        return sum((W - wi) * (t ** wi) for wi in weights) - W

    lo, hi = 0.0, 1.0
    for _ in range(110):
        mid = 0.5 * (lo + hi)
        if Q(mid) < 0.0:
            lo = mid
        else:
            hi = mid
    s = 0.5 * (lo + hi)
    alpha_star = (sum(s ** wi for wi in weights) - 1.0) / (s ** W)
    return s, alpha_star


def slice_sequence_exact(weights: tuple[int, ...], alpha: int | Fraction, max_n: int) -> list[int | Fraction]:
    """Compute exact S_{alpha, w}(n) for 0 <= n <= max_n using Python int or Fraction."""
    W = sum(weights)
    S: list[int | Fraction] = [0] * (max_n + 1)
    S[0] = 1
    for n in range(1, max_n + 1):
        val: int | Fraction = 0
        for wi in weights:
            if n >= wi:
                val += S[n - wi]
        if n >= W:
            val -= alpha * S[n - W]
        S[n] = val
    return S


def first_negative_index(seq: list[int | Fraction]) -> int | None:
    for n, v in enumerate(seq):
        if v < 0:
            return n
    return None


def main() -> None:
    # ------------------------------------------------------------------
    # 1. Theorem A verification: d=3..6, m=1..30 (120 cases)
    # ------------------------------------------------------------------
    thm_a_rows = []
    thm_a_pass = 0
    for d in range(3, 7):
        ac = (d - 1) ** (d - 1)
        for m in range(1, 31):
            w = tuple([1] * (d - 1) + [m])
            W = sum(w)
            s, a_star = solve_double_root(tuple(float(x) for x in w))
            q_at_bound = (d - 1) ** (1 - m) - 1.0 if m >= 2 else 0.0
            max_partial_sum = (1.0 - (d - 1) * s) if m >= 2 else (1.0 - d * s)
            # Check D(1) = sum_{n=1}^{W-1} (-c_n) = 1
            d_sum = 0.0
            running = 1.0
            for n in range(1, W):
                if n == 1:
                    running -= (d - 1) * s
                if n == m:
                    running -= s ** m
                d_sum += -running
            ok = (
                s >= 1.0 / (d - 1) - 1e-12
                and max_partial_sum <= 1e-12
                and a_star >= ac * (1.0 - 1e-10)
                and abs(d_sum - 1.0) < 1e-9
            )
            if ok:
                thm_a_pass += 1
            thm_a_rows.append(
                {
                    "d": d,
                    "m": m,
                    "W": W,
                    "s_double_root": f"{s:.12f}",
                    "alpha_star": f"{a_star:.12f}",
                    "q_at_1_over_dm1": f"{q_at_bound:.12e}",
                    "max_partial_sum_cn": f"{max_partial_sum:.12e}",
                    "D_of_1": f"{d_sum:.12f}",
                    "pass": int(ok),
                }
            )

    with (OUT_DIR / "theorem_a_verification.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(thm_a_rows[0].keys()))
        writer.writeheader()
        writer.writerows(thm_a_rows)

    # ------------------------------------------------------------------
    # 2. Theorem B symbolic & implicit-derivative verification
    # ------------------------------------------------------------------
    t, k_sym, m_sym = sp.symbols("t k m", positive=True, integer=True)
    thm_b_symbolic = {}
    for d in [3, 4, 5, 6]:
        c = d - 1
        u = c * t ** k_sym
        ac = c ** c
        P_orig = 1 - c * t ** k_sym - t ** m_sym + ac * t ** (c * k_sym + m_sym)
        P_fact = (1 - u) * (1 - t ** m_sym * sum(u ** j for j in range(c)))
        rem = sp.simplify(sp.expand(P_orig - P_fact))
        assert rem == 0, f"Factorization failed for d={d}"
        thm_b_symbolic[f"d{d}"] = str(rem)

    # Exact derivative identity verification
    rho, c_s, x = sp.symbols("rho c x", real=True)
    g0 = rho / (1 - c_s * rho)
    gphi = (rho * x - c_s * rho ** 2) / (1 - 2 * c_s * rho * x + c_s ** 2 * rho ** 2)
    diff_expected = rho * (1 - x) * (1 + c_s * rho) / ((1 - c_s * rho) * (1 - 2 * c_s * rho * x + c_s ** 2 * rho ** 2))
    assert sp.simplify(g0 - gphi - diff_expected) == 0

    thm_b_cases = [
        (3, 2, 5), (3, 2, 7), (3, 2, 9), (3, 3, 4), (3, 3, 11), (3, 4, 9),
        (4, 2, 5), (4, 3, 7), (5, 2, 5),
        # m < k contrast cases
        (3, 2, 1), (3, 3, 2), (4, 3, 2),
    ]
    thm_b_rows = []
    for d, k_val, m_val in thm_b_cases:
        c = d - 1
        ac = c ** c
        w = tuple([k_val] * c + [m_val])
        s, a_star = solve_double_root(tuple(float(v) for v in w))
        rho_val = c ** (-m_val / k_val)
        phi = 2.0 * math.pi * m_val / k_val
        deriv0 = (1.0 / (ac * k_val)) * (rho_val / (1.0 - c * rho_val))
        denom = 1.0 - 2.0 * c * rho_val * math.cos(phi) + (c * rho_val) ** 2
        deriv1 = (1.0 / (ac * k_val)) * ((rho_val * math.cos(phi) - c * rho_val ** 2) / denom)
        deriv_diff = deriv0 - deriv1
        expected_sign = 1 if m_val > k_val else -1
        assert deriv_diff * expected_sign > 0
        thm_b_rows.append(
            {
                "d": d,
                "k": k_val,
                "m": m_val,
                "regime": "m_gt_k" if m_val > k_val else "m_lt_k",
                "alpha_c": ac,
                "alpha_star": f"{a_star:.10f}",
                "dln_t0_da": f"{deriv0:.10e}",
                "dln_t1_da": f"{deriv1:.10e}",
                "diff_t0_minus_t1": f"{deriv_diff:.10e}",
                "sign_ok": int(deriv_diff * expected_sign > 0),
            }
        )

    with (OUT_DIR / "theorem_b_verification.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(thm_b_rows[0].keys()))
        writer.writeheader()
        writer.writerows(thm_b_rows)

    # Exact Fraction sign checks
    fn_225_at_4 = first_negative_index(slice_sequence_exact((2, 2, 5), 4, 1000))
    fn_225_at_401 = first_negative_index(slice_sequence_exact((2, 2, 5), Fraction(401, 100), 1600))
    fn_225_at_astar = first_negative_index(slice_sequence_exact((2, 2, 5), Fraction(4834994, 10**6), 200))
    assert fn_225_at_4 is None
    assert fn_225_at_401 == 1471
    assert fn_225_at_astar == 27

    fn_227_at_4 = first_negative_index(slice_sequence_exact((2, 2, 7), 4, 600))
    fn_3311_at_4 = first_negative_index(slice_sequence_exact((3, 3, 11), 4, 600))
    assert fn_227_at_4 is None
    assert fn_3311_at_4 is None

    # Exact counterexample for m < k: w = (7, 7, 3)
    s_773, astar_773 = solve_double_root((7.0, 7.0, 3.0))
    a_773_below = Fraction(int(astar_773 * 10**10) - 1, 10**10)
    fn_773_below = first_negative_index(slice_sequence_exact((7, 7, 3), a_773_below, 600))
    assert fn_773_below == 543

    # ------------------------------------------------------------------
    # 3. Simplex phase diagram (primitive d=3 triples, w1<=w2<=w3<=12)
    # ------------------------------------------------------------------
    phase_rows = []
    counts = {"pos_double": 0, "neg_real": 0, "complex": 0}
    for w1 in range(1, 13):
        for w2 in range(w1, 13):
            for w3 in range(w2, 13):
                if gcd(gcd(w1, w2), w3) != 1:
                    continue
                w = (w1, w2, w3)
                W = sum(w)
                s, a_star = solve_double_root(tuple(float(v) for v in w))
                coeffs = np.zeros(W + 1, dtype=np.float64)
                coeffs[0] = a_star
                for wi in w:
                    coeffs[W - wi] -= 1.0
                coeffs[W] += 1.0
                roots = np.roots(coeffs)
                other = [r for r in roots if abs(r - s) > 1e-4]
                if not other:
                    cls = "pos_double"
                    gap = float("inf")
                else:
                    comp = min(other, key=lambda r: abs(r))
                    gap = abs(comp) - s
                    if gap < -1e-7:
                        cls = "neg_real" if (abs(comp.imag) < 1e-7 and comp.real < 0) else "complex"
                    else:
                        cls = "pos_double"
                counts[cls] += 1
                phase_rows.append(
                    {
                        "w1": w1,
                        "w2": w2,
                        "w3": w3,
                        "W": W,
                        "bary1": f"{w1 / W:.8f}",
                        "bary2": f"{w2 / W:.8f}",
                        "bary3": f"{w3 / W:.8f}",
                        "t_star": f"{s:.10f}",
                        "alpha_star": f"{a_star:.10f}",
                        "gap_at_alpha_star": f"{gap:.10e}",
                        "dominant_class": cls,
                    }
                )

    with (OUT_DIR / "simplex_phase_diagram.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(phase_rows[0].keys()))
        writer.writeheader()
        writer.writerows(phase_rows)

    # ------------------------------------------------------------------
    # 4. Boundary asymptotics (1, 1, eps) as eps -> 0+
    # ------------------------------------------------------------------
    asym_rows = []
    for eps in [0.5, 0.25, 0.1, 0.05, 0.02, 0.01, 0.005, 0.002, 0.001, 0.0005, 0.0002, 0.0001]:
        s, a_star = solve_double_root((1.0, 1.0, eps))
        L = math.log(1.0 / s)
        t_pred = eps * (L + 0.5)
        a_pred = 1.0 / (eps * L)
        asym_rows.append(
            {
                "eps": f"{eps:.6g}",
                "t_star": f"{s:.12e}",
                "L_ln_inv_t": f"{L:.10f}",
                "t_over_eps_L_plus_half": f"{s / t_pred:.10f}",
                "alpha_star": f"{a_star:.10f}",
                "alpha_over_inv_eps_L": f"{a_star / a_pred:.10f}",
                "alpha_times_t": f"{a_star * s:.10f}",
            }
        )

    with (OUT_DIR / "boundary_asymptotics.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(asym_rows[0].keys()))
        writer.writeheader()
        writer.writerows(asym_rows)

    # ------------------------------------------------------------------
    # 5. Rational resonance check (primitive d=3, W <= 40, denom <= 30)
    # ------------------------------------------------------------------
    resonances = []
    for w1 in range(1, 12):
        for w2 in range(w1, 18):
            for w3 in range(w2, 26):
                if gcd(gcd(w1, w2), w3) != 1:
                    continue
                W = w1 + w2 + w3
                if W > 40:
                    continue
                s, _ = solve_double_root((float(w1), float(w2), float(w3)))
                fr = Fraction(s).limit_denominator(30)
                if abs(float(fr) - s) < 1e-11:
                    p, q = fr.numerator, fr.denominator
                    val = sum((W - wi) * (p ** wi) * (q ** (W - wi)) for wi in (w1, w2, w3)) - W * (q ** W)
                    if val == 0:
                        a_ex = (Fraction(p, q) ** w1 + Fraction(p, q) ** w2 + Fraction(p, q) ** w3 - 1) / (
                            Fraction(p, q) ** W
                        )
                        resonances.append({"w": [w1, w2, w3], "t_star": str(fr), "alpha_star": str(a_ex)})

    # ------------------------------------------------------------------
    # 6. OEIS candidates export
    # ------------------------------------------------------------------
    oeis_payload = {
        "S_4_111_known_A045883": slice_sequence_exact((1, 1, 1), 4, 15),
        "S_4_112_candidate": slice_sequence_exact((1, 1, 2), 4, 15),
        "S_4_225_candidate": slice_sequence_exact((2, 2, 5), 4, 15),
        "S_4_3311_candidate": slice_sequence_exact((3, 3, 11), 4, 15),
    }
    (OUT_DIR / "oeis_candidates.json").write_text(json.dumps(oeis_payload, indent=2), encoding="utf-8")

    # ------------------------------------------------------------------
    # 7. Exact summary_metrics.json (SSOT)
    # ------------------------------------------------------------------
    summary = {
        "study_id": "OP-2026-01F",
        "theorem_a_cases_tested": len(thm_a_rows),
        "theorem_a_cases_passed": thm_a_pass,
        "theorem_b_symbolic_remainders": thm_b_symbolic,
        "theorem_b_derivative_cases_tested": len(thm_b_rows),
        "theorem_b_derivative_cases_passed": sum(r["sign_ok"] for r in thm_b_rows),
        "exact_check_225_alpha_4_first_neg": fn_225_at_4,
        "exact_check_225_alpha_401_first_neg": fn_225_at_401,
        "exact_check_225_alpha_star_first_neg": fn_225_at_astar,
        "exact_check_773_alpha_star": round(astar_773, 10),
        "exact_check_773_s_star": round(s_773, 8),
        "exact_check_773_below_first_neg": fn_773_below,
        "simplex_total_primitive_triples": len(phase_rows),
        "simplex_counts": counts,
        "rational_resonances_W_le_40": resonances,
        "boundary_eps_min": asym_rows[-1]["eps"],
        "boundary_alpha_over_inv_eps_L_at_min": asym_rows[-1]["alpha_over_inv_eps_L"],
        "boundary_t_over_eps_L_plus_half_at_min": asym_rows[-1]["t_over_eps_L_plus_half"],
        "boundary_alpha_times_t_at_min": asym_rows[-1]["alpha_times_t"],
    }
    (OUT_DIR / "summary_metrics.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
