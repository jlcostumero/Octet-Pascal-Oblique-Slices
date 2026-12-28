# Exact Positivity Thresholds in Two Infinite Families of Oblique Planar Slices of the $d$-Dimensional GRZ Family

[![License: CC BY 4.0](https://img.shields.io/badge/Paper%20%26%20Data-CC--BY--4.0-lightgrey.svg)](LICENSE)
[![License: MIT](https://img.shields.io/badge/Code-MIT-blue.svg)](LICENSE)

Standalone mathematical preprint (**OP-2026-01F**) studying the Taylor coefficient positivity of univariate oblique planar slices
$$S_{\alpha,\mathbf{w}}(n) = [t^n]\, G_\alpha(t^{w_1},\dots,t^{w_d}), \qquad G_\alpha(x_1,\dots,x_d) = \frac{1}{1 - \sum_{i=1}^d x_i + \alpha \prod_{i=1}^d x_i},$$
for primitive weight vectors $\mathbf{w} = (w_1,\dots,w_d) \in \mathbb{Z}_{>0}^d$ ($d \ge 3$).

- **Preprint PDF:** [`paper/paper_op2026_01f.pdf`](paper/paper_op2026_01f.pdf)
- **Author:** José Luis Costumero Burgos ([ORCID: 0009-0009-6913-6954](https://orcid.org/0009-0009-6913-6954))

## Main Results

1. **Downward monotonicity of positivity (Lemma 2.1):** For any fixed $\mathbf{w} \in \mathbb{Z}_{>0}^d$, the positivity set $\{\alpha \in \mathbb{R} : S_{\alpha,\mathbf{w}}(n) \ge 0\;\forall\,n\ge 0\}$ is a closed downward interval $(-\infty, \alpha_{\mathrm{pos}}(\mathbf{w})]$.
2. **Theorem A ($\mathbf{w} = (1,\dots,1,m)$, $d \ge 3$, $m \ge 1$):** $\alpha_{\mathrm{pos}}(\mathbf{w}) = \alpha_*(\mathbf{w})$ exactly, via an explicit renewal decomposition $P_{\alpha_*,\mathbf{w}}(sz)/(1-z) = 1 - D(z)$ with $D \ge 0$ and $D(1) = 1$.
3. **Theorem B ($\mathbf{w} = (k,\dots,k,m)$, $d \ge 3$, $k \ge 2$, $m > k$, $\gcd(k,m)=1$):** With $u=(d-1)t^k$ and $\alpha_c=(d-1)^{d-1}$, the complete factorization
   $$P_{\alpha_c,\mathbf{w}}(t) = (1-u)\Bigl(1 - t^m\sum_{j=0}^{d-2} u^j\Bigr),$$
   together with implicit differentiation, Pringsheim's theorem, and monotonicity, gives $\alpha_{\mathrm{pos}}(\mathbf{w}) = \alpha_c < \alpha_*(\mathbf{w})$ exactly.
4. **Counterexample for $m < k$ (Proposition 3.3):** For $\mathbf{w}=(7,7,3)$, $4 \le \alpha_{\mathrm{pos}}(\mathbf{w}) < 4.4105366953 < \alpha_*(\mathbf{w}) \approx 4.41054$, with the first negative coefficient at $n=543$.

## Repository Layout

```text
.
├── paper/
│   ├── paper_op2026_01f.pdf     # Compiled preprint (Tectonic)
│   ├── paper_op2026_01f.tex     # LaTeX source
│   ├── metrics_macros.tex       # SSOT macros from data/summary_metrics.json
│   └── references.bib           # Bibliography
├── scripts/
│   ├── run_experiments.py       # Exact verification & dataset generator
│   └── make_figures.py          # Vector PDF & PNG figure generator
├── tests/
│   └── test_oblique_slices.py   # Automated exact/symbolic test suite (6/6)
├── data/                        # Generated JSON/CSV datasets and figures
├── CITATION.cff
├── .zenodo.json
└── LICENSE
```

## Reproducibility

```bash
pip install numpy sympy matplotlib pytest
python scripts/run_experiments.py
python scripts/make_figures.py
pytest tests/test_oblique_slices.py -v
```

To rebuild the PDF with [Tectonic](https://tectonic-typesetting.github.io/):

```bash
cd paper
tectonic paper_op2026_01f.tex
```

## License

- **Paper, figures, and datasets** (`paper/`, `data/`): [CC-BY-4.0](https://creativecommons.org/licenses/by/4.0/).
- **Code** (`scripts/`, `tests/`): [MIT License](LICENSE).
