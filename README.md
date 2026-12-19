# GTMA apparel case: computational reproduction

This package reproduces calculations from the aggregate B matrix and v vector reported in the manuscript. It does not contain individual responses or independently establish how the aggregate inputs were obtained.

## Files

- `B_matrix.csv` contains the 8 by 8 comparison matrix with unit diagonal.
- `v_vector.csv` contains the individual-rating summary vector.
- `compute_permanent.R` computes the permanent with Ryser's formula, diagonal contributions, residuals, net scores, Spearman correlation and sensitivity scenarios.
- `sensitivity_results.csv` contains the ranks of the perturbed component in 16 scenarios.

## Run

Install R, open a terminal in this directory and run

```sh
Rscript compute_permanent.R
```

Only base R is required. The script prints the baseline calculations and writes `sensitivity_results.csv` in the current directory. Each scenario changes one diagonal rating by 0.1, bounded to [0,1], while holding other inputs fixed. Ranks are descending, with minimum rank for ties after rounding contributions to 10 decimal places.

The baseline permanent is approximately 179.43347704 and the Spearman correlation is approximately 0.96362411. The sensitivity CSV is calculated from the supplied aggregate inputs.
