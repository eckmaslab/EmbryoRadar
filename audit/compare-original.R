args <- commandArgs(TRUE)
.libPaths(c(normalizePath(args[1]), .libPaths()))
library(EmbryoRadar)
stopifnot(packageVersion("EmbryoRadar") == "1.0.1")
root <- normalizePath(".")
original <- new.env(parent = globalenv())
original$system.file <- function(..., package) file.path(root, "inst", ...)
sys.source("audit/original-load_models.R", original)
sys.source("audit/original-blockwise.R", original)
sys.source("audit/original-tpm.R", original)
canonical <- function(n) {n[n == "ICM"] <- "EPI"; n[n == "Normal"] <- "Adult"; n}
checks <- 0L
for (model in c("trimmed", "200", "30", "10")) {
 for (ann in c("original", "ensembl", "gene_name")) {
  old <- suppressMessages(original$load_models(model, ann))
  new <- load_models(model, ann)
  names(old$model$classifiers) <- canonical(names(old$model$classifiers))
  # Changing list names changes names prefixed by unlist in features, not values.
  stopifnot(identical(old$model, new$model), identical(unname(old$features), unname(new$features)))
  for (kind in c("continuous", "integer_with_ties", "all_ties", "missing_genes")) {
   set.seed(24)
   x <- matrix(if(kind == "continuous") runif(length(new$features)*9) else sample(0:4, length(new$features)*9, TRUE), length(new$features),
              dimnames = list(new$features, paste0("sample", 1:9)))
   if(kind == "all_ties") x[,] <- 0
   if(kind == "missing_genes") x <- x[-seq_len(5), , drop = FALSE]
   # Use the original, untouched classifier object, then map result column names.
   ref_model <- suppressMessages(original$load_models(model, ann))$model
   reference <- suppressMessages(multiclassPairs::predict_one_vs_rest_TSP(ref_model, x, classes = names(ref_model$classifiers), verbose = FALSE))
   names(reference) <- canonical(names(reference))
   reference$max_score <- canonical(reference$max_score)
   actual <- suppressWarnings(EmbryoRadar_pred_blockwise(x, model = model, input_gene_annotations = ann, block_size = 4))$prediction
   class(reference) <- "data.frame"
   reference <- reference[, setdiff(names(actual), "prediction"), drop = FALSE]
   stopifnot(isTRUE(all.equal(actual[, names(reference)], reference, tolerance = 0)))
   checks <- checks + 1L
  }
 }
}
# Compare the full original public output for the model whose naming already works.
m <- load_models("trimmed")
set.seed(4); x <- matrix(sample(0:100, length(m$features)*11, TRUE), length(m$features), dimnames = list(m$features, paste0("s",1:11)))
for (threshold in c("default", "simulation_2.0")) {
 ref <- suppressMessages(original$EmbryoRadar_pred_blockwise(x, threshold = threshold, block_size = 4))
 new <- EmbryoRadar_pred_blockwise(x, threshold = threshold, block_size = 4)
 stopifnot(isTRUE(all.equal(ref, new, tolerance = 0)))
}
# Meaningful TPM compatibility including invalid lengths and zero libraries.
counts <- matrix(c(100,200,300,0,0,0),3)
for(lengths in list(c(1000,2000,3000),c(1000,0,NA)))
 stopifnot(identical(suppressMessages(original$calculate_tpm(counts,lengths)), calculate_tpm(counts,lengths)))
# Sparse and ExpressionSet inputs use exactly the same matrix values.
stopifnot(isTRUE(all.equal(EmbryoRadar_pred_blockwise(Matrix::Matrix(x, sparse=TRUE)), EmbryoRadar_pred_blockwise(x), tolerance=0)))
stopifnot(isTRUE(all.equal(EmbryoRadar_pred_blockwise(Biobase::ExpressionSet(x)), EmbryoRadar_pred_blockwise(x), tolerance=0)))
# Real bundled bulk-expression samples (no simulated biological labels).
real <- readRDS("extras/extdata/classifier2.0/GSE232692_exprset.rds")
real <- Biobase::exprs(real)
cat("Bundled expression dimensions:",dim(real),"\n")
for (model in c("trimmed", "200", "30", "10")) {
 old <- suppressMessages(original$load_models(model, "ensembl"))$model
 ref <- suppressMessages(multiclassPairs::predict_one_vs_rest_TSP(old, real[,seq_len(min(5,ncol(real))),drop=FALSE], classes=names(old$classifiers), verbose=FALSE))
 names(ref) <- canonical(names(ref)); ref$max_score <- canonical(ref$max_score); class(ref)<-"data.frame"
 new <- suppressWarnings(EmbryoRadar_pred_blockwise(real[,seq_len(min(5,ncol(real))),drop=FALSE],model=model,input_gene_annotations="ensembl",block_size=2))$prediction
 stopifnot(isTRUE(all.equal(new[,names(ref)],ref,tolerance=0)))
}
cat("PASS:",checks,"synthetic original-scorer comparisons (4 models x 3 annotations x 4 cases), exact tolerance 0.\n")
cat("PASS: two full upstream blockwise-output comparisons; TPM compatibility; sparse/ExpressionSet equivalence; four real-data scorer comparisons.\n")
print(sessionInfo())
