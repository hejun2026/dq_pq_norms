# Reproducibility package

- **Paper:** *Induced p→q norms of dual quaternion matrices: theory and power iterations*
- **Author:** Jun He (School of Big Data, Zunyi Normal University)

`run_experiments.m` regenerates the numerical content of the paper
(Table 1 and Figures 1–4) from scratch. `lib/` holds the dual quaternion
library it relies on. No toolboxes, no external files, no internet access.

## Contents

```
matlab/
├── run_experiments.m   regenerates Table 1 and Figures 1–4
├── lib/                dual quaternion library (18 functions)
└── README.md
```

## Requirements

- MATLAB R2016b or newer. No toolboxes.
- The computing environment stated in the paper is MATLAB R2018b (9.5.0).
- Runtime is about 10–15 min for all stages, much less for a single stage.

## Usage

Run from this folder:

```matlab
run_experiments            % all stages
run_experiments('table1')  % one stage: table1, fig1, fig2, fig4, fig5
```

Outputs go to `exp/` (Table 1 as text) and `../dq_figs/` (figure PDFs).
Both directories are created if missing, so the package also runs
standalone outside the manuscript tree.

## Outputs and paper mapping

| Output | Paper object |
| --- | --- |
| `exp/table1.txt` | **Table 1.** The first eight rows (diagonal and rank-one, seed 101) are the tabulated values. The remaining rows give power-method values on random Gaussian matrices, for which no closed form exists |
| `../dq_figs/fig1.pdf` | **Figure 1** (power-method convergence) |
| `../dq_figs/fig2.pdf` | **Figure 2** (norm curves against q) |
| `../dq_figs/fig5.pdf` | **Figure 3** (algebraic properties) |
| `../dq_figs/fig4.pdf` | **Figure 4** (SE(3) error propagation) |

The last two file names are swapped relative to the figure numbers because
the stages were written in a different order.

## Reproducibility

- Fixed seed per stage. `table1` uses `rng(101)`, `fig1` `rng(303)`,
  `fig2` `rng(404)`, `fig4` `rng(606)`, `fig5` `rng(707)`.
- Inside the table stage the random Gaussian draws stay in the seeded
  stream, so the diagonal and rank-one rows of every exponent
  configuration reproduce the tabulated values bit for bit.
- Within one MATLAB release runs are deterministic. Across releases
  values can differ by rounding.
- Every stage that needs a maximizer uses the multistart wrapper of the
  power method (10 random starts, lexicographically best certified
  value), mirroring Remark 5.1.

## Library (lib/, 18 functions)

- Core: `dq_pm` (power method for the p→q norm, Algorithm 1)
- Random: `dq_randn`, `dq_dqunitary`
- Products and algebra: `dq_mm`, `dq_mv`, `dq_smul`, `dq_adj`,
  `dq_outer`, `dq_zeros`
- Dual arithmetic and norms: `dq_qmod`, `dq_maxdual`, `dq_phi`,
  `dq_vnorm`, `dq_normalize`, `dq_divreal`, `dq_mulreal`
- Closed formulas: `dqnorm_diag`, `dqnorm_rank1` (Theorems 4.5 and 4.6)

## Citation

If you use this code, please cite the paper:

```bibtex
@article{he2026dqnorms,
  author  = {He, Jun},
  title   = {Induced {$p\to q$} norms of dual quaternion matrices:
             theory and power iterations},
  note    = {submitted},
  year    = {2026}
}
```

> AI生成
