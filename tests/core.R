library(EmbryoRadar)
stopifnot(identical(sort(getNamespaceExports("EmbryoRadar")),
  sort(c("load_models", "calculate_tpm", "EmbryoRadar_pred", "EmbryoRadar_pred_blockwise"))))
counts <- matrix(c(100, 200, 300, 50, 100, 150), 3,
                 dimnames = list(c("A", "B", "C"), c("s1", "s2")))
tpm <- calculate_tpm(counts, c(1000, 2000, 3000))
stopifnot(isTRUE(all.equal(unname(tpm), matrix(1e6/3, 3, 2))),
          identical(dimnames(tpm), dimnames(counts)))
invalid <- calculate_tpm(counts, c(1000, 0, NA))
stopifnot(all(invalid[1, ] == 1e6), all(is.na(invalid[2:3, ])))
stopifnot(all(is.nan(calculate_tpm(counts * 0, c(1000, 2000, 3000)))))
fails <- function(expr) stopifnot(inherits(tryCatch({force(expr); NULL}, error = identity), "error"))
fails(calculate_tpm(counts, 1000)); fails(calculate_tpm(-counts, c(1,2,3)))
for (model in c("trimmed", "200", "30", "10")) {
  for (annotation in c("original", "ensembl", "gene_name")) {
    m <- load_models(model, annotation)
    stopifnot(length(m$features) > 0L, !anyNA(m$features))
    set.seed(42)
    x <- matrix(sample(0:10, length(m$features) * 7, TRUE), length(m$features),
                dimnames = list(m$features, paste0("s", 1:7)))
    a <- EmbryoRadar_pred_blockwise(x, model = model, input_gene_annotations = annotation, block_size = 3)
    b <- EmbryoRadar_pred(x, model = model, input_gene_annotations = annotation)
    stopifnot(isTRUE(all.equal(a, b)))
    single <- EmbryoRadar_pred_blockwise(x[, 1, drop = FALSE], model = model, input_gene_annotations = annotation)
    stopifnot(isTRUE(all.equal(single$prediction, b$prediction[1, , drop = FALSE])))
    sub <- EmbryoRadar_pred_blockwise(x, classes = names(m$model$classifiers)[1], model = model, input_gene_annotations = annotation)
    stopifnot(identical(sub$prediction[[1]], b$prediction[[1]]))
  }
}
m <- load_models(); x <- matrix(0, length(m$features), 2, dimnames = list(m$features, c("a", "b")))
a <- EmbryoRadar_pred_blockwise(x)$prediction
stopifnot(all(as.matrix(a[, names(m$model$classifiers)]) == 0), all(a$tie_flag == "score_tie"), all(a$prediction == "unclassified"))
for (size in list(0, -1, NA, Inf, 1.5, c(1,2))) fails(EmbryoRadar_pred_blockwise(x, block_size = size))
fails(EmbryoRadar_pred_blockwise(x, singscore = TRUE))
fails(EmbryoRadar_pred_blockwise(x, threshold = "refined"))
fails(EmbryoRadar_pred_blockwise(x, threshold = "stringent"))
fails(EmbryoRadar_pred_blockwise(x, classes = "missing"))
fails(EmbryoRadar_pred_blockwise(x[1, , drop = FALSE]))
fails(load_models("missing"))
cat("PASS: core tests; all 4 models x 3 annotation modes, block/single/subset cases, TPM and validation.\n")
