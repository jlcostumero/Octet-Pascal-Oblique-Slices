#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
OP-2026-01F — Publication-Quality Vector & PNG Figures.

Generates:
  1. data/fig1_simplex_phase_diagram.(pdf|png)
  2. data/fig2_roots_complex_plane.(pdf|png)
  3. data/fig3_boundary_asymptotics.(pdf|png)
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

STUDY_DIR = Path(__file__).resolve().parent.parent
OUT_DIR = STUDY_DIR / "data"

plt.rcParams.update({
    "font.family": "serif",
    "font.size": 10,
    "axes.titlesize": 11,
    "axes.labelsize": 10,
    "legend.fontsize": 9,
    "figure.dpi": 150,
    "savefig.bbox": "tight",
    "pdf.fonttype": 42,
})


def bary_to_xy(b1: float, b2: float, b3: float) -> tuple[float, float]:
    """Map barycentric (b1, b2, b3) with b1+b2+b3=1 to equilateral triangle."""
    x = b2 + 0.5 * b3
    y = (math.sqrt(3) / 2.0) * b3
    return x, y


def make_fig1_simplex() -> None:
    rows = []
    with (OUT_DIR / "simplex_phase_diagram.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    fig, ax = plt.subplots(figsize=(6.8, 5.6))

    # Draw triangle border
    tri = np.array([bary_to_xy(1, 0, 0), bary_to_xy(0, 1, 0), bary_to_xy(0, 0, 1), bary_to_xy(1, 0, 0)])
    ax.plot(tri[:, 0], tri[:, 1], color="#333333", lw=1.1, zorder=1)

    style_map = {
        "pos_double": ("#1f77b4", "o", r"Positive double root dominant ($\alpha_{\rm dom}=\alpha_*$)"),
        "neg_real": ("#d62728", "s", r"Negative real root dominates at $\alpha_*$"),
        "complex": ("#2ca02c", "^", r"Complex pair dominates at $\alpha_*$"),
    }

    # Plot all 6 permutations for full S_3 symmetry
    for cls, (col, mk, label) in style_map.items():
        xs, ys = [], []
        for r in rows:
            if r["dominant_class"] != cls:
                continue
            b = [float(r["bary1"]), float(r["bary2"]), float(r["bary3"])]
            perms = {
                (b[0], b[1], b[2]), (b[0], b[2], b[1]),
                (b[1], b[0], b[2]), (b[1], b[2], b[0]),
                (b[2], b[0], b[1]), (b[2], b[1], b[0]),
            }
            for p in perms:
                x, y = bary_to_xy(*p)
                xs.append(x)
                ys.append(y)
        ax.scatter(xs, ys, s=20, c=col, marker=mk, alpha=0.82, edgecolors="none", label=label, zorder=3)

    # Highlight (1,1,1) and (1,2,3) with clean white callout boxes
    cx, cy = bary_to_xy(1 / 3, 1 / 3, 1 / 3)
    ax.scatter([cx], [cy], s=105, facecolors="none", edgecolors="black", linewidths=1.6, zorder=5)
    ax.annotate(
        r"$(1,1,1),\ \alpha_*=4$",
        (cx, cy),
        xytext=(0.76, 0.34),
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#333333", alpha=0.94, lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#333333", lw=0.8),
        zorder=7,
    )

    rx, ry = bary_to_xy(1 / 6, 2 / 6, 3 / 6)
    ax.scatter([rx], [ry], s=85, facecolors="gold", edgecolors="black", linewidths=0.9, marker="*", zorder=6)
    ax.annotate(
        r"$(1,2,3),\ \alpha_*=297/64$",
        (rx, ry),
        xytext=(0.74, 0.56),
        fontsize=8.2,
        bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="#333333", alpha=0.94, lw=0.7),
        arrowprops=dict(arrowstyle="->", color="#333333", lw=0.8),
        zorder=7,
    )

    ax.text(-0.04, -0.04, r"$w_1$", fontsize=11, ha="center")
    ax.text(1.04, -0.04, r"$w_2$", fontsize=11, ha="center")
    ax.text(0.5, math.sqrt(3) / 2 + 0.03, r"$w_3$", fontsize=11, ha="center")

    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(r"Dominant Singularity at $\alpha_*(\mathbf{w})$ on the Simplex $\Delta_2$ ($d=3$)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.02), frameon=True, ncol=1)

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"fig1_simplex_phase_diagram.{ext}")
    plt.close(fig)


def make_fig2_roots() -> None:
    cases = [
        ((1, 1, 5), 1, r"$\mathbf{w}=(1,1,5),\ k=1$"),
        ((2, 2, 5), 2, r"$\mathbf{w}=(2,2,5),\ k=2$"),
        ((3, 3, 11), 3, r"$\mathbf{w}=(3,3,11),\ k=3$"),
    ]
    fig, axes = plt.subplots(1, 3, figsize=(11.2, 3.8), sharex=True, sharey=True)
    theta = np.linspace(0, 2 * np.pi, 400)

    for ax, (w, k_val, title) in zip(axes, cases):
        W = sum(w)
        r_circle = 2.0 ** (-1.0 / k_val)
        coeffs = np.zeros(W + 1, dtype=np.float64)
        coeffs[0] = 4.0
        for wi in w:
            coeffs[W - wi] -= 1.0
        coeffs[W] += 1.0
        roots = np.roots(coeffs)

        # Distinguish roots of (1 - 2t^k)
        on_circ = [z for z in roots if abs(abs(z) - r_circle) < 1e-5]
        off_circ = [z for z in roots if abs(abs(z) - r_circle) >= 1e-5]

        ax.plot(r_circle * np.cos(theta), r_circle * np.sin(theta), "--", color="#555555", lw=1.0,
                label=rf"$|t|=2^{{-1/{k_val}}}$")
        ax.axhline(0, color="#cccccc", lw=0.7, zorder=0)
        ax.axvline(0, color="#cccccc", lw=0.7, zorder=0)

        if off_circ:
            ax.scatter([z.real for z in off_circ], [z.imag for z in off_circ],
                       s=34, facecolors="white", edgecolors="#1f77b4", linewidths=1.2,
                       label="Quotient roots", zorder=3)
        ax.scatter([z.real for z in on_circ], [z.imag for z in on_circ],
                   s=55, color="#d62728", marker="o", label=r"Factor $(1-2t^k)=0$", zorder=4)

        ax.set_title(title)
        ax.set_xlabel(r"$\operatorname{Re}(t)$")
        ax.set_aspect("equal")
        ax.set_xlim(-1.15, 1.15)
        ax.set_ylim(-1.15, 1.15)

    axes[0].set_ylabel(r"$\operatorname{Im}(t)$")
    handles, labels = axes[2].get_legend_handles_labels()
    labels[0] = r"Critical circle $|t|=2^{-1/k}$"
    fig.legend(handles, labels, loc="upper center", bbox_to_anchor=(0.5, 0.02), ncol=3, frameon=True, fontsize=8.8)
    fig.suptitle(r"Roots of $P_{4,\mathbf{w}}(t) = (1-2t^k)(1-t^m(1+2t^k))$ at $\alpha_c = 4$", y=1.02)

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"fig2_roots_complex_plane.{ext}")
    plt.close(fig)


def make_fig3_boundary() -> None:
    rows = []
    with (OUT_DIR / "boundary_asymptotics.csv").open("r", encoding="utf-8") as f:
        rows = list(csv.DictReader(f))

    eps = np.array([float(r["eps"]) for r in rows])
    a_star = np.array([float(r["alpha_star"]) for r in rows])
    L = np.array([float(r["L_ln_inv_t"]) for r in rows])
    a_pred = 1.0 / (eps * L)
    t_ratio = np.array([float(r["t_over_eps_L_plus_half"]) for r in rows])
    a_ratio = np.array([float(r["alpha_over_inv_eps_L"]) for r in rows])

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(9.6, 3.9))

    ax1.loglog(eps, a_star, "o-", color="#1f77b4", lw=1.6, ms=5, label=r"Exact $\alpha_*(1,1,\varepsilon)$")
    ax1.loglog(eps, a_pred, "--", color="#d62728", lw=1.4, label=r"Asymptotic $1/(\varepsilon L)$")
    ax1.invert_xaxis()
    ax1.set_xlabel(r"$\varepsilon$ (log scale, approaching $0^+$)")
    ax1.set_ylabel(r"$\alpha_*(1,1,\varepsilon)$")
    ax1.set_title(r"Divergence of $\alpha_*(1,1,\varepsilon)$ as $\varepsilon \to 0^+$")
    ax1.grid(True, which="both", alpha=0.25)
    ax1.legend()

    ax2.semilogx(eps, a_ratio, "s-", color="#d62728", lw=1.5, ms=5, label=r"$\alpha_* / [1/(\varepsilon L)]$")
    ax2.semilogx(eps, t_ratio, "o-", color="#1f77b4", lw=1.5, ms=5, label=r"$t_* / [\varepsilon(L + 1/2)]$")
    ax2.axhline(1.0, color="#333333", ls=":", lw=1.0)
    ax2.invert_xaxis()
    ax2.set_xlabel(r"$\varepsilon$ (log scale, approaching $0^+$)")
    ax2.set_ylabel("Ratio to asymptotic formula")
    ax2.set_title(r"Convergence of Ratios ($L = \ln(1/t_*)$)")
    ax2.grid(True, which="both", alpha=0.25)
    ax2.legend()

    for ext in ("pdf", "png"):
        fig.savefig(OUT_DIR / f"fig3_boundary_asymptotics.{ext}")
    plt.close(fig)


def main() -> None:
    make_fig1_simplex()
    make_fig2_roots()
    make_fig3_boundary()
    print("[OK] Generated fig1, fig2, fig3 (PDF + PNG) in", OUT_DIR)


if __name__ == "__main__":
    main()
