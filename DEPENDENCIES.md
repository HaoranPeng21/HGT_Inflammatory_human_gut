# Dependencies

The scripts use Python 3.10+ and R 4.5 with Cairo PDF support. Run them from the repository root.

    python -m pip install numpy pandas matplotlib biopython

Install the R packages once.

    install.packages(c("dplyr", "readr", "ggplot2", "ggrepel", "patchwork", "scales", "tibble"))

Set `HGT_DATA_DIR` to the private input root and `HGT_OUTPUT_DIR` to the PDF output directory. Their defaults are `data` and `results`. Each figure has a separate input subdirectory described in [INPUTS.md](INPUTS.md).

    export HGT_DATA_DIR=/path/to/private/figure-inputs
    export HGT_OUTPUT_DIR=results

    python figures/figure02.py
    Rscript figures/figure03.R
    Rscript figures/figure04.R
    python figures/figure05.py
    Rscript figures/figure06.R
    python figures/figure07.py
    for script in figures/extended*.py; do python "$script"; done

Biopython reads the Figure 2 Newick tree. The R scripts use ggplot2 4.0 or later. Fonts and graphics-device versions can affect layout. The scripts use the supplied plotting inputs and fitted results to regenerate the figures.
