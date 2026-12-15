Getting Started with EmbryoRadar
================

``` r
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 4.5,
  message = TRUE,
  warning = TRUE
)
suppressMessages({
  library(EmbryoRadar)
  library(ggplot2)
})
```

This vignette demonstrates the main workflow for using the EmbryoRadar
package:

- Loading a trained multiclass k-TSP model
- Predicting Pre-implantation embryo classes from bulk RNA-seq data
- Visualising predictions

As example, let’s score bulk RNA-seq data for an experiment
differentiating hiPSCs towards the trophoectoderm lineage using retinoic
acid and a Wnt signaling agonist (GEO:
[GSE232692](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE232692),
PMID: [39107470](https://pubmed.ncbi.nlm.nih.gov/39107470/)). The
expectation is that the stem cell (SC) score decreases overtime, while
the trophoectoderm score (TE) increases.

``` r
# ================================
# Full Example Workflow
# ================================

# ---- Load the dataset (Data Frame) ----
# this is a data.frame object containing a subset of genes and TPMs
expr <- readRDS(system.file("extdata/classifier2.0/GSE232692_df_sub.rds",
                            package = "EmbryoRadar"))

# Inspect expression and sample features
dim(expr)
#> [1] 1627    8
head(expr)
#>                 day0_rep1 day0_rep2 day1_rep1 day1_rep2 day3_rep1 day3_rep2
#> ENSG00000198938 16125.221 15439.692 12631.917 13806.849 14745.926  7934.605
#> ENSG00000198886  9688.189  9339.388  9304.715  9908.529  9433.078 11048.679
#> ENSG00000198899 10569.253 10405.018  9183.936 10000.922  8589.441  7778.251
#> ENSG00000212907  8453.495  8315.619  7680.838  9534.227  7760.081  9593.799
#> ENSG00000198727  4347.987  4269.253  3762.167  4115.127  3624.018  3650.861
#> ENSG00000231500  3018.215  3053.089  3574.258  3597.412  4725.457  2765.452
#>                 day5_rep1 day5_rep2
#> ENSG00000198938 11292.257 20317.456
#> ENSG00000198886  5317.774 10490.179
#> ENSG00000198899  4635.484  9062.888
#> ENSG00000212907  4485.196  9238.807
#> ENSG00000198727  3111.558  6153.350
#> ENSG00000231500  5640.752  5500.673

# ---- Run the classifier ----
pred <- EmbryoRadar_pred(ExpressionSet = expr,
                         input_gene_annotations = "ensembl",
                         threshold = "simulation_2.0",
                         model = "trimmed",
                         max_score = FALSE)
#> Warning: Ignoring 2 missing-gene rules for Maternal.
#> Warning: Ignoring 1 missing-gene rules for Morula.
#> Warning: Ignoring 1 missing-gene rules for EPI.
#> Warning: Ignoring 2 missing-gene rules for Adult.
head(pred$prediction)
#>             Maternal        ZGA    Morula        TE       EPI     Adult
#> day0_rep1 0.05497394 0.09402041 0.1483665 0.3476845 0.4093996 0.2186715
#> day0_rep2 0.05012406 0.10236566 0.1551470 0.3421837 0.4032873 0.1883967
#> day1_rep1 0.04039930 0.06610907 0.1207080 0.3857510 0.4448996 0.2081898
#> day1_rep2 0.04551584 0.05776387 0.1363801 0.3735884 0.4069058 0.1934909
#> day3_rep1 0.02509934 0.07556793 0.1619756 0.3537341 0.4408218 0.1991582
#> day3_rep2 0.04545190 0.10543202 0.1641899 0.3903049 0.4275935 0.2100717
#>                  SC max_score tie_flag prediction
#> day0_rep1 0.8403833        SC     <NA>     EPI&TE
#> day0_rep2 0.7755118        SC     <NA>     EPI&TE
#> day1_rep1 0.6395281        SC     <NA>     EPI&TE
#> day1_rep2 0.6199561        SC     <NA>     EPI&TE
#> day3_rep1 0.6107620        SC     <NA>     EPI&TE
#> day3_rep2 0.5701348        SC     <NA>     EPI&TE
```

``` r
# ---- Visualize prediction results ----
plot_df <- pred$prediction |>
  tibble::rownames_to_column("Sample") |>
  tidyr::separate(Sample, into = c("Day", "Rep"), "_") |>
  tidyr::pivot_longer(
    cols = c(Maternal, ZGA, Morula, EPI, TE, Adult, SC),
    names_to = "class",
    values_to = "probability"
  ) |>
  dplyr::mutate(class = factor(class,
                               levels = c("Maternal", "ZGA", "Morula",
                                          "EPI", "TE", "Adult", "SC")))

ggplot(plot_df, aes(x = Day, y = probability)) +
  geom_boxplot(outlier.alpha = 0) +
  geom_jitter(width = 0.1, height = 0, alpha = 0.6) +
  labs(title = "EmbryoRadar class probabilities", x = NULL, y = "Probability") +
  facet_wrap(~class) +
  theme_bw()
```

![](getting-started_files/figure-gfm/plot_embryo_radar_score-1.png)<!-- -->

The SC score decreases from day 1 of differentiation, while the TE score
increases from day 5.

``` r
# ---- Reproducibility info ----
sessionInfo()
#> R version 4.5.2 (2025-10-31)
#> Platform: aarch64-apple-darwin24.6.0
#> Running under: macOS 27.2.1
#> 
#> Matrix products: default
#> BLAS:   /opt/homebrew/Cellar/openblas/0.3.31_1/lib/libopenblasp-r0.3.31.dylib 
#> LAPACK: /opt/homebrew/Cellar/r/4.5.2_1/lib/R/lib/libRlapack.dylib;  LAPACK version 3.12.1
#> 
#> locale:
#> [1] C.UTF-8/C.UTF-8/C.UTF-8/C/C.UTF-8/C.UTF-8
#> 
#> time zone: Australia/Melbourne
#> tzcode source: internal
#> 
#> attached base packages:
#> [1] stats     graphics  grDevices utils     datasets  methods   base     
#> 
#> other attached packages:
#> [1] ggplot2_4.0.5     EmbryoRadar_1.0.1
#> 
#> loaded via a namespace (and not attached):
#>  [1] vctrs_0.7.3        cli_3.6.6          knitr_1.52         rlang_1.3.0       
#>  [5] xfun_0.63          otel_0.3.0         purrr_1.2.2        generics_0.1.4    
#>  [9] S7_1.0.0           labeling_0.4.3     glue_1.8.1         htmltools_0.5.9   
#> [13] scales_1.4.0       rmarkdown_2.32     grid_4.5.2         tibble_3.3.1      
#> [17] evaluate_1.0.5     fastmap_1.2.0      yaml_2.3.12        lifecycle_1.0.5   
#> [21] compiler_4.5.2     dplyr_1.2.1        RColorBrewer_1.1-3 pkgconfig_2.0.3   
#> [25] tidyr_1.3.2        farver_2.1.2       digest_0.6.39      R6_2.6.1          
#> [29] tidyselect_1.2.1   dichromat_2.0-1    pillar_1.11.1      magrittr_2.0.5    
#> [33] withr_3.0.3        tools_4.5.2        gtable_0.3.6
```
