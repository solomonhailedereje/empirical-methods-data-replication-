# Replication of Fehr and Goette (2007)

Replication of Fehr, E. and Goette, L. (2007), "Do Workers Work More if Wages Are High? Evidence from a Randomized Field Experiment", *American Economic Review* 97(1), 298–317. Problem Set 3, Empirical Methods, University of Zurich.
Authors: Áslaug Svavarsdóttir, Matteo Lanfranchini, Solomon Haile Dereje.

## Structure

- `Replication Code PS3.R`: single script that runs the whole analysis, from top to bottom
- `Replication data/`: the two data files we used (`tables1to4.dta`, `tables5to6.dta`), taken unchanged from the authors' replication package ([openICPSR 116259](https://www.openicpsr.org/openicpsr/project/116259/version/V1/view)). We do not include the authors' code or output.
- `output/`, `tables/`: figures and LaTeX tables, created by the script

## How to run

Tested with R 4.4.1 and the packages haven 2.5.5, dplyr 1.1.4, sandwich 3.1-1, lmtest 0.9-40, ggplot2 4.0.3 and knitr 1.48 (full list in output/sessionInfo.txt). Install the packages first:

```r
install.packages(c("haven", "dplyr", "sandwich", "lmtest", "ggplot2", "knitr"))
```

Set the working directory to the repository root and run:

```r
source("Replication Code PS3.R")
```

The script runs in one pass, there is no other script and no separate data-cleaning file. The only variable we construct is `exp_nt` (non-treated Veloblitz messengers in the experimental periods). All paths are relative, and `set.seed(1)` makes the randomization inference reproducible.

## Which part of the script produces what

| Script part | Report item |
|---|---|
| Table 1 section | Means by group and period, compared with the paper's Table 1 (numbers cited in the text) |
| Table 3 section (and its LaTeX export `tables/table3_paperstyle.tex`) | Table 1 of the report (replication of the paper's Table 3) |
| Elasticities section | Elasticities cited in Section 3.1 |
| Table 5 and Table 6 sections | Effort-per-shift and loss-aversion results cited in Sections 3.1 and 3.2 |
| Figure 1A section | Figure 1 (`output/figure1a.pdf`) |
| Randomization inference section | Figure 2 (`output/figure_ri.png`) |
| Robustness 1 and 2 (last section of the script) | Table 2 of the report (`tables/table2_robustness.tex`) |
| `ADDED CHECK` blocks | Numbers discussed in Appendix A.3 |
