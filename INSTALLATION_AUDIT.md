# EmbryoRadar installation audit

Local cleanup based on upstream commit `6c9e1cec1f44bfaa7c5846c4d3ed0d6f5d1bc412`.
The initial cleanup was validated locally before publication was authorized.
Package version: 1.0.1. Validation platform: R 4.5.3, macOS arm64.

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

## Dependencies before and after

Before: Depends R >= 3.5.0. Imports (20): data.table, ggplot2, dplyr,
tidyr, magrittr, readxl, multiclassPairs, AUCell, switchBox, Biobase,
singscore, DropletUtils, Matrix, SeuratObject, SingleCellExperiment,
SummarizedExperiment, celda, methods, pROC, viridis.
This is **19 external packages** plus R's methods. The original DESCRIPTION is
saved verbatim in audit/DESCRIPTION.before for exact verification.
Suggests (4): knitr, rmarkdown, tidyverse, tibble.
Remotes: bioc::singscore, bioc::Biobase, bioc::switchBox.
VignetteBuilder: knitr. LazyData: true despite no data/ directory.
NAMESPACE: exportPattern("^[[:alpha:]]+") with no imports; library()/require()
inside functions attached packages and masked missing namespace declarations.

After: Depends R >= 3.5.0; **no Imports and no external mandatory packages**.
Suggests (4): Biobase (ExpressionSet input), Matrix (sparse input),
multiclassPairs and switchBox (original-score regression comparisons).
No Remotes, VignetteBuilder or LazyData. Four explicit exports:
load_models, calculate_tpm, EmbryoRadar_pred, EmbryoRadar_pred_blockwise.
Optional packages are accessed through checked namespaces. Core inference and
TPM use base R; CSV input uses utils::read.csv from the R distribution.

The former nonessential workflows are archived unchanged under extras/R,
alongside their help, documentation and resources. They are excluded from the
source package and no longer part of its installed API. Their dependencies are
not required or suggested by the core because the corresponding functions are
not installed. audit/legacy-dependencies.md enumerates explicit references per
archived file; these workflows have not been repaired or tested.

## Core code paths and fixes

- R/load_models.r: argument validation, exact installed system.file resource
  paths, original four serialized classifiers, optional original/Ensembl/symbol
  mapping from geneAnnPIE.rds. Mapping order is unchanged; the serialized
  data.table annotation is treated as a plain data.frame in memory. No external
  package is needed to deserialize or use its columns. ICM/Normal classifier
  names map to EPI/Adult in memory as requested. Internal rule labels and all
  numerical values remain unchanged. Invalid model/annotation arguments now fail.
- R/EmbryoRadar_pred.R: renamed from the blockwise file as requested.
  EmbryoRadar_pred is the main function and takes block_size. The former
  EmbryoRadar_pred_blockwise name remains an identical alias. Both use the same
  weighted pair engine, input checks, block assembly and threshold code.
- Matrix/data.frame input is converted once; optional sparse matrices are
  densified as upstream. Optional ExpressionSet input uses Biobase::exprs.
  Unique gene/sample names and finite numeric values are required. Invalid block
  sizes fail consistently. Single-sample blocks and class subsets work.
- Base-R pair scores reproduce multiclassPairs 0.4.3 and switchBox 1.46.0:
  compare gene 1 > gene 2 for bundled rules, multiply each comparison by the
  original score weight, sum and divide by the sum of available weights.
  Retain max.col first/last tie handling, class ordering and tie_flag convention.
  No new scientific tie convention was introduced. Upstream switchBox's `both`
  branch assigns strict >; a following standalone expression does not add half
  votes. Equal-expression pairs therefore still score zero.
- Missing genes: omit affected rules, renormalize remaining weights, warn.
  No complete pairs for a requested class now gives an explicit error instead
  of an undefined score. Empty, nonnumeric, nonfinite or duplicated-name input
  now errors instead of proceeding ambiguously.
- Thresholds: exact original default and simulation_2.0 CSVs. Strict > is retained.
  Threshold ICM/Normal labels map to EPI/Adult without editing the CSVs. Combined
  calls retain Maternal,ZGA,Morula,EPI,TE,Adult ordering. Class subsets now work.
  SC scores, maximum and ties remain present, but SC has no bundled threshold
  and remains excluded from combined calls, matching upstream behavior.
- R/calculate_tpm.r: removes unused data.table attachment; preserves division
  by length in kb, column scaling, output shape and dimnames. Missing/zero/negative
  lengths give NA rows. Zero-count libraries preserve original NaN values.
  Adds count/length validation and treats infinite lengths as invalid.

## Explicit compatibility limitations

The upstream blockwise function contained placeholder comments rather than
singscore/sumddCT branches and silently ignored default_threshold, max_score,
singscore, weighted, sumddCT, ref and tissue_origin. Nondefault requests now fail
with an explanation. The former nonblockwise function's singscore and DeltaDeltaCt
modes are archived with the other legacy code and are not supported by this core.
This is an intentional reduction of the installed API, not a claim that all
upstream workflows are preserved. Signatures are retained for clear errors.

The advertised refined_threshold.rds and threshold_ver1.rds are absent upstream;
requests now name the unavailable resource explicitly. No threshold is invented
or substituted. The default table is named for the 30-rule model; use on other
models preserves the old default but is not new scientific calibration.

All 34 upstream extdata files are byte-identical in either inst/extdata
(core) or extras/extdata (archived). SHA-256 and destination inventory:
audit/resource-integrity.json. All four essential models, gene annotations and
two threshold tables remain bundled. Other trained models remain in extras.
Installed resources shrink from about 112 MB to 1.7 MB; the source archive is
about 1.7 MB. No model weights, gene-pair rules or training data were regenerated.
The trimmed model has 197/108/131/170/158/200/200 rules; its tieVote vectors still
have 200 entries. They are all `both`; the original objects are preserved.

## Actual validation

- Original upstream R CMD INSTALL: failed because singscore and DropletUtils
  were unavailable on this machine. Full output: upstream-install.log.
- Patched R CMD build and R CMD INSTALL: passed in a separate library.
- Base R install.packages(local tar.gz, repos=NULL, type="source") from the exact delivered archive, library loading and final API alias check: passed in a second isolated library (tarball-install.log).
- library(EmbryoRadar), all four models x three annotation modes: passed.
- Base-only library test: all third-party packages inaccessible, including
  data.table, multiclassPairs, switchBox, devtools and pak. Core tests passed;
  only EmbryoRadar and R namespaces were loaded. audit/clean-library.R masks
  this machine's default library because it also contains third-party packages.
- TPM: known counts with length-adjusted equal abundances give 333333.3333 TPM
  per gene and columns totaling 1e6. Invalid lengths, zero libraries and dimnames
  tested; original-compatible inputs match the original implementation exactly.
- Synthetic scorer comparisons: 48 cases = four models x three annotation
  formats x continuous, discrete/tied, all-zero and missing-gene inputs.
  All score values, winning class and tie flags match the original scorer
  with tolerance 0, allowing only the requested ICM/Normal -> EPI/Adult names.
- Full original blockwise output: exact equality for trimmed model under both
  available threshold sets. Older original public wrappers had name mismatches;
  their numerical scores were compared directly to the original scorer instead.
- Real bundled GSE232692 ExpressionSet: 321 genes x 8 samples; first five samples,
  all four models, unversioned Ensembl input, two-sample blocks. Numerical scores,
  winning classes and ties match the original scorer exactly. This small dataset
  does not contain all genes for every model; missing-rule behavior is exercised.
- Core block-size invariance, one-sample blocks, class subsets, sparse and
  ExpressionSet equivalence, invalid arguments and missing thresholds: passed.
- R CMD check --no-manual --no-build-vignettes: **Status: OK**, zero errors, warnings or notes. An initial unused-stats import note was resolved by removing that import.
- devtools::install and pak::local_install: local patched-source installation
  passed with dependencies=NA in separate libraries. GitHub download/install
  was not tested during the initial local audit; publication was subsequently
  authorized by the repository owner. README includes install_github/pkg_install
  commands. No global R-library installation was performed.

Validation scripts are in audit/ and tests/core.R. Logs are in the sibling
installation-validation directory. No Windows/Linux execution or minimum-R-version
execution was available. The manual PDF and legacy vignettes were not built.

## Reproduce

From this repository (paths are relative):

```sh
R CMD build --no-build-vignettes --no-manual .
mkdir -p ../installation-validation/clean-library
R CMD INSTALL --library=../installation-validation/clean-library EmbryoRadar_1.0.1.tar.gz
Rscript --vanilla audit/compare-original.R ../installation-validation/clean-library
_R_CHECK_FORCE_SUGGESTS_=false R CMD check --no-manual --no-build-vignettes EmbryoRadar_1.0.1.tar.gz
```

The comparison script requires the optional original scorer dependencies and
Biobase/Matrix. Core tests themselves require only the package and R:

```r
.libPaths(c(normalizePath("../installation-validation/clean-library"), .libPaths()))
source("tests/core.R")
install.packages("EmbryoRadar_1.0.1.tar.gz", repos=NULL, type="source",
                 lib="../installation-validation/clean-library")
```

Installer checks used:

```r
withr::with_libpaths(normalizePath("../installation-validation/devtools-library"),
  action="prefix", devtools::install(".", dependencies=NA, upgrade=FALSE,
  build_vignettes=FALSE, reload=FALSE))
pak::local_install(".", lib=normalizePath("../installation-validation/pak-library"),
  dependencies=NA, upgrade=FALSE, ask=FALSE)
```
