# EmbryoRadar

<!-- badges: start -->
[license]: ./LICENSE
[badge-license]: https://img.shields.io/badge/License-GPLv3-blue.svg

[![License: GPL v3][badge-license]][license]
<!-- badges: end -->

![EmbryoRadar logo](extras/vignettes/EmbryoRadar_square.png)

EmbryoRadar is an R package to classify bulk RNA-seq datasets
using the k top-score pairs (kTSP) algorithm trained on
pre-implantation embryo expression datasets.

## Install directly from GitHub

Install the current version from GitHub:

```r
install.packages("remotes")
remotes::install_github("eckmaslab/EmbryoRadar", dependencies = NA,
                        build_vignettes = FALSE)
```

Or, with devtools or pak already installed:

```r
devtools::install_github("eckmaslab/EmbryoRadar", dependencies = NA,
                         build_vignettes = FALSE)
pak::pkg_install("eckmaslab/EmbryoRadar", dependencies = NA)
```

`dependencies = NA` installs required dependencies only;
`dependencies = TRUE` requests optional
comparison/input packages too. devtools/pak are installers, not runtime requirements.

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
m <- load_models(model = "trimmed", input_gene_annotations = "gene_name")

# expr: numeric matrix, genes in unique row names, samples in unique column names.
# Supply the required model genes whenever possible. Do not change within-sample
# gene ordering through gene-specific preprocessing unless scientifically justified.
result <- EmbryoRadar_pred(expr, model = "trimmed",
  input_gene_annotations = "gene_name", block_size = 1000)
result$prediction
```

Models: `trimmed` (default; includes SC), `200`, `30`, `10`. Annotations:
`original`, `ensembl`, `gene_name`. Return elements remain `model`, `prediction`,
`features`; score columns and loaded classifier names consistently use `EPI`/`Adult`.
Older serialized `ICM`/`Normal` names are mapped in memory; their rules and weights
are unchanged.
Thresholds are the unchanged `default` or `simulation_2.0` tables. `refined` and
`stringent` stop with a resource error because upstream did not bundle those files.
The default table is named for the 30-rule model; applying it to other models
preserves upstream behavior and is not a new calibration claim.

## Compatibility and scope

- Weighted votes match multiclassPairs 0.4.3 and switchBox 1.46.0, including
  zero votes for equal-expression pairs. The upstream `both` label does not
  actually implement half votes. This behavior is deliberately preserved.
- Missing-gene rules are omitted and remaining weights renormalized, with a warning.
  A class with no complete pairs stops rather than producing undefined scores.
- `max_score` and `tie_flag` remain output columns. The `max_score` argument was
  ignored upstream; requests changing it now stop explicitly.
- SC contributes to scores, maximum and ties but has no bundled call threshold;
  it remains absent from the combined `prediction` label, as upstream.
- Blockwise `singscore`, `sumddCT`, `weighted`, `ref`, `tissue_origin` and custom
  `default_threshold` requests previously did nothing. Nondefault values now stop.
- `EmbryoRadar_pred()` is the main blockwise-capable entry point, in
  `R/EmbryoRadar_pred.R`. `EmbryoRadar_pred_blockwise()` remains an identical alias.
  Its former singscore/DeltaDeltaCt modes are outside this core package.
- Optional `Matrix` supports sparse input conversion; optional `Biobase` supports
  ExpressionSet input. Each block is scored independently, but input is still
  densified once, as upstream; this is not a sparse-memory scalability fix.
- Nonessential analysis functions, gene-set workflows, old help and vignettes are
  preserved under `extras/` in this repository, excluded from the installed core.
  They are **not exported or supported by this core build**. See the audit for
  their dependency requirements; they have not been repaired or validated here.

See [INSTALLATION_AUDIT.md](INSTALLATION_AUDIT.md) for exact dependency changes,
validation results and scientific compatibility limitations.

[vignette]: https://github.com/eckmaslab/EmbryoRadar/blob/main/extras/docs/getting-started.md