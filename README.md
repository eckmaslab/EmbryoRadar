# EmbryoRadar

<!-- badges: start -->
[license]: ./LICENSE.md
[badge-license]: https://img.shields.io/badge/License-GPLv3-blue.svg

[![License: GPL v3][badge-license]][license]

[![Version](https://img.shields.io/badge/version-1.0.1-blue.svg)](https://github.com/eckmaslab/EmbryoRadar/releases)

[![R-CMD-check](https://github.com/eckmaslab/EmbryoRadar/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/eckmaslab/EmbryoRadar/actions/workflows/R-CMD-check.yaml)

<!-- badges: end -->

![EmbryoRadar logo](extras/vignettes/EmbryoRadar_square.png)

EmbryoRadar is an R package to classify bulk RNA-seq datasets
using the k top-score pairs (kTSP) algorithm trained on
pre-implantation embryo expression datasets.

## Install directly from GitHub

Install the current version from GitHub:

```r
install.packages("remotes")
remotes::install_github("eckmaslab/EmbryoRadar",
                        dependencies = NA,
                        build_vignettes = FALSE)
```

Or, with devtools/pak already installed:

```r
devtools::install_github("eckmaslab/EmbryoRadar",
                         dependencies = NA,
                         build_vignettes = FALSE)
pak::pkg_install("eckmaslab/EmbryoRadar",
                 dependencies = NA)
```

## Install from a local source package

From a terminal in its parent directory:

```sh
R CMD build EmbryoRadar-install-fix
R CMD INSTALL EmbryoRadar_1.0.1.tar.gz
```

Or in R, using the delivered archive:

```r
install.packages("EmbryoRadar_1.0.1.tar.gz", repos = NULL, type = "source")
library(EmbryoRadar)
```

No compiler, devtools, pak, Pandoc or vignette builder is needed for the core.
An existing R installation is required.

## Getting started

You can access a rendered version of the [vignette with an example usage case here][vignette].

## Predict

```r
library(EmbryoRadar)

# expr: numeric expression matrix
# Rows: genes
# Columns: samples
# Row names: unique gene identifiers

result <- EmbryoRadar_pred(expr,
                           model = "trimmed",
                           input_gene_annotations = "gene_name")

result$prediction
```

Models: `trimmed` (Default classifier, includes SC), `200`, `30`, `10` (Alternative model configurations).
Gene annotations: `original`, `ensembl`, `gene_name`.
Return elements remain `model`, `prediction`, `features`.

Missing-gene rules are excluded, with remaining weights renormalised.
Some legacy functionality is preserved under extras/ but is not part of the installed package.

See [INSTALLATION_AUDIT.md](INSTALLATION_AUDIT.md) for exact dependency changes,
validation results and scientific compatibility limitations.

## Citation

If you use EmbryoRadar in your research, please cite:

> Wang, T., Hernandez-Rodriguez, B., Seneviratne, J. & Eckersley-Maslin, M. A. (2026). **Pervasive expression of early embryonic programs in cancer has stage-dependent survival impact.** *Preprint*. https://doi.org/10.64898/2026.10.13.758949

[vignette]: https://github.com/eckmaslab/EmbryoRadar/blob/main/extras/docs/getting-started.md