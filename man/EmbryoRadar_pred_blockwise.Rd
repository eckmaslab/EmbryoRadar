\name{EmbryoRadar_pred_blockwise}
\alias{EmbryoRadar_pred_blockwise}
\alias{EmbryoRadar_pred}
\title{Predict with weighted gene-pair rules}
\usage{
EmbryoRadar_pred_blockwise(ExpressionSet = NULL, classes = NULL,
  model = c("trimmed", "200", "30", "10"), default_threshold = .5,
  max_score = FALSE, singscore = FALSE, weighted = FALSE,
  sumddCT = FALSE, ref = NULL,
  input_gene_annotations = c("original", "ensembl", "gene_name"),
  threshold = c("default", "simulation_2.0", "refined", "stringent"),
  tissue_origin = NULL, block_size = 1000)
EmbryoRadar_pred(ExpressionSet = NULL, classes = NULL,
  model = c("trimmed", "200", "30", "10"), default_threshold = .5,
  max_score = FALSE, singscore = FALSE, weighted = FALSE,
  sumddCT = FALSE, ref = NULL,
  input_gene_annotations = c("original", "ensembl", "gene_name"),
  threshold = c("default", "simulation_2.0", "refined", "stringent"),
  tissue_origin = NULL, block_size = 1000)}
\arguments{
\item{ExpressionSet}{Numeric genes-by-samples matrix, data frame, or optional Biobase ExpressionSet.}
\item{classes}{Unique classifier names to score; NULL selects all.}
\item{model}{Bundled model; trimmed is the default.}
\item{default_threshold,max_score,singscore,weighted,sumddCT,ref,tissue_origin}{Legacy arguments retained for compatibility. Nondefault values stop; see details.}
\item{input_gene_annotations}{Original versioned identifiers, unversioned Ensembl identifiers, or gene names.}
\item{threshold}{Bundled default or simulation_2.0 thresholds. Missing refined/stringent resources produce an error.}
\item{block_size}{Positive integer samples per block, or NULL for one block.}
}
\description{Apply unchanged bundled model weights using gene-pair ordering and optional sample blocks.}
\details{Equal-expression pairs score zero, matching multiclassPairs 0.4.3 and switchBox 1.46.0. Missing rules are omitted and weights renormalized; no complete rules is an error. Legacy nondefault mode arguments stop rather than silently doing nothing. Loaded classifier names and score columns map ICM to EPI and Normal to Adult without changing scores. SC is scored but lacks a call threshold and is omitted from combined labels. Input is densified once.}
\value{A list containing model, prediction (scores, max_score, tie_flag and prediction), and features.}
