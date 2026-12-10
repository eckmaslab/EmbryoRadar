# Resolve exact, installed resource names (also on case-sensitive systems).
.resource_path <- function(file) {
  path <- system.file("extdata", "classifier2.0", file, package = "EmbryoRadar")
  if (!nzchar(path) || !file.exists(path))
    stop("Bundled resource is unavailable: ", file, ". Reinstall EmbryoRadar; no substitute resource will be used.")
  path
}

.expression_matrix <- function(x) {
  if (inherits(x, "ExpressionSet")) {
    if (!requireNamespace("Biobase", quietly = TRUE)) stop("ExpressionSet input requires optional package Biobase.")
    x <- Biobase::exprs(x)
  }
  x <- as.matrix(x)
  if (!is.numeric(x) || length(dim(x)) != 2L || any(dim(x) == 0L))
    stop("ExpressionSet must be a nonempty numeric genes-by-samples matrix.")
  if (is.null(rownames(x)) || anyNA(rownames(x)) || anyDuplicated(rownames(x)))
    stop("ExpressionSet requires unique, nonmissing gene row names.")
  if (any(!is.finite(x))) stop("ExpressionSet must contain finite values.")
  if (is.null(colnames(x))) colnames(x) <- paste0("sample_", seq_len(ncol(x)))
  if (anyNA(colnames(x)) || anyDuplicated(colnames(x))) stop("Sample names must be unique and nonmissing.")
  x
}

# Compatibility with multiclassPairs 0.4.3 / switchBox 1.46.0.
# switchBox's `both` branch assigns strict >; its subsequent +0.5 expression
# is a separate statement and does NOT add half a vote. Preserve actual output.
.predict_pairs <- function(classifier, Data, classes) {
  scores <- matrix(NA_real_, ncol(Data), length(classes),
                   dimnames = list(colnames(Data), classes))
  for (cl in classes) {
    z <- classifier$classifiers[[cl]]
    keep <- z$TSPs[, 1] %in% rownames(Data) & z$TSPs[, 2] %in% rownames(Data)
    if (!any(keep)) stop("No complete gene pairs available for class ", cl, ".")
    if (!all(keep)) warning("Ignoring ", sum(!keep), " missing-gene rules for ", cl, ".", call. = FALSE)
    # Upstream subsets TSPs and weights but leaves tieVote unchanged. Retain
    # that behavior too (all bundled tieVote entries currently equal 'both').
    pairs <- z$TSPs[keep, , drop = FALSE]
    weights <- z$score[keep]
    comparisons <- matrix(NA_real_, ncol(Data), nrow(pairs))
    for (i in seq_len(nrow(pairs))) {
      hi <- Data[pairs[i, 1], ]
      lo <- Data[pairs[i, 2], ]
      strict <- is.null(z$tieVote) || z$tieVote[i] == "both" || z$tieVote[i] == z$labels[2]
      comparisons[, i] <- if (strict) hi > lo else hi >= lo
    }
    scores[, cl] <- rowSums(t(t(comparisons) * weights)) / sum(weights)
  }
  # max.col's default tolerance, first/last tie handling, and class order match
  # multiclassPairs. Keep the original NA/character tie_flag column convention.
  first <- classes[max.col(scores, ties.method = "first")]
  last <- classes[max.col(scores, ties.method = "last")]
  out <- as.data.frame(scores, check.names = FALSE)
  out$max_score <- first
  out$tie_flag <- rep(NA, nrow(out))
  out$tie_flag[first != last] <- "score_tie"
  out
}

EmbryoRadar_pred <- function(ExpressionSet = NULL, classes = NULL,
                             model = c("trimmed", "200", "30", "10"),
                             default_threshold = .5,
                             max_score = FALSE, singscore = FALSE,
                             weighted = FALSE, sumddCT = FALSE, ref = NULL,
                             input_gene_annotations = c("original", "ensembl", "gene_name"),
                             threshold = c("default", "simulation_2.0", "refined", "stringent"),
                             tissue_origin = NULL,
                             block_size = 1000) {
  # These options were silently ignored by the upstream blockwise function.
  # Reject requests rather than silently implying a different scientific method.
  if (!identical(default_threshold, .5) || !identical(max_score, FALSE) ||
      !identical(singscore, FALSE) || !identical(weighted, FALSE) ||
      !identical(sumddCT, FALSE) || !is.null(ref) || !is.null(tissue_origin))
    stop("Core blockwise prediction supports weighted k-TSP voting with bundled thresholds only; default_threshold, max_score, singscore, weighted, sumddCT, ref and tissue_origin must retain their defaults. Legacy analysis code is retained under extras/ in the source repository.")
  model <- match.arg(model)
  input_gene_annotations <- match.arg(input_gene_annotations)
  threshold <- match.arg(threshold)
  thr_file <- switch(threshold,
    default = "embryo_threshold_roc_30.csv",
    simulation_2.0 = "simulation_2.0_threshold.csv",
    refined = "refined_threshold.rds", stringent = "threshold_ver1.rds")
  thr_path <- .resource_path(thr_file)
  thr <- if (grepl("\\.rds$", thr_path)) readRDS(thr_path) else utils::read.csv(thr_path, check.names = FALSE)
  loaded <- load_models(model, input_gene_annotations)
  lr <- loaded$model
  if (is.null(classes)) classes <- names(lr$classifiers)
  if (!is.character(classes) || !length(classes) || anyNA(classes) ||
      anyDuplicated(classes) || any(!classes %in% names(lr$classifiers)))
    stop("classes must contain unique names from the selected model: ", paste(names(lr$classifiers), collapse = ", "))
  if (!is.null(block_size) && (!is.numeric(block_size) || length(block_size) != 1L ||
      !is.finite(block_size) || block_size < 1 || block_size != floor(block_size)))
    stop("block_size must be NULL or a positive finite integer.")
  x <- .expression_matrix(ExpressionSet)
  if (is.null(block_size)) block_size <- ncol(x)
  starts <- seq(1, ncol(x), by = min(block_size, ncol(x)))
  blocks <- lapply(starts, function(start) .predict_pairs(lr,
      x[, seq.int(start, min(start + block_size - 1, ncol(x))), drop = FALSE], classes))
  out <- do.call(rbind, blocks)
  rownames(out) <- colnames(x)
  # Upstream threshold labels use ICM/Normal; do not rename the model or score
  # columns. Prediction labels retain the public EPI/Adult vocabulary.
  label_order <- c("Maternal", "ZGA", "Morula", "EPI", "TE", "Adult")
  canonical <- function(n) { n[n == "ICM"] <- "EPI"; n[n == "Normal"] <- "Adult"; n }
  thr_labels <- canonical(thr$class)
  score_labels <- canonical(classes)
  called <- matrix(FALSE, nrow(out), length(label_order), dimnames = list(NULL, label_order))
  for (i in seq_along(classes)) {
    label <- score_labels[i]
    if (!label %in% label_order) next # SC has no bundled threshold; upstream omitted it.
    ind <- which(thr_labels == label)
    if (length(ind) != 1L || !is.finite(thr$threshold[ind])) stop("Missing or ambiguous threshold for ", label)
    called[, label] <- out[[classes[i]]] > thr$threshold[ind]
  }
  out$prediction <- vapply(seq_len(nrow(out)), function(i) {
    labels <- label_order[called[i, ]]
    if (length(labels)) paste(labels, collapse = "&") else "unclassified"
  }, character(1))
  list(model = lr, prediction = out, features = loaded$features)
}

# Backward-compatible name; both entry points use exactly the same code.
EmbryoRadar_pred_blockwise <- EmbryoRadar_pred
