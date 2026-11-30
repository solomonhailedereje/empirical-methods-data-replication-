# Replication of Fehr and Goette (2007)

Replication of Fehr, E. and Goette, L. (2007), "Do Workers Work More if Wages Are High? Evidence from a Randomized Field Experiment", *American Economic Review* 97(1), 298–317.
Problem Set 3, Empirical Methods, University of Zurich. Authors: Áslaug Svavarsdóttir, Matteo Lanfranchini, Solomon Haile Dereje.

## Structure

- `Replication Code PS3.R`: single script that runs the whole analysis
- `Replication Data/`: the two data files we used (`tables1to4.dta`, `tables5to6.dta`), taken unchanged from the authors' replication package ([openICPSR 116259](https://www.openicpsr.org/openicpsr/project/116259/version/V1/view)). We do not include the authors' code or output.
- `output/`, `tables/`: figures and LaTeX tables, created by the script

## How to run

Requires R 4.4.1 and the packages haven, dplyr, sandwich, lmtest, ggplot2 and knitr (versions in `output/sessionInfo.txt`). Set the working directory to the repository root and run:

```r
source("Replication Code PS3.R")
```

The script reproduces Tables 1, 3, 5 and 6 and Figure 1A of the paper, followed by our extension (randomization inference, `set.seed(1)`) and robustness checks. All paths are relative.
