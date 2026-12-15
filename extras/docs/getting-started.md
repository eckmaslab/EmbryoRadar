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

Getting Started with EmbryoRadar

This vignette demonstrates the main workflow for using the EmbryoRadar
package:

- Loading a trained multiclass k-TSP model
- Predicting Pre-implantation embryo classes from bulk RNA-seq data
- Visualising predictions

``` r
# ================================
# Full Example Workflow
# ================================

# ---- Load the dataset (ExpressionSet) ----
# this is a Biobase::ExpressionSet object
skcm <- readRDS(system.file("extdata/classifier2.0/GSE232692_exprset.rds",
                            package = "EmbryoRadar"))
skcm
#> Loading required namespace: Biobase
#> ExpressionSet (storageMode: lockedEnvironment)
#> assayData: 321 features, 8 samples 
#>   element names: exprs 
#> protocolData: none
#> phenoData
#>   sampleNames: day0_rep1 day0_rep2 ... day5_rep2 (8 total)
#>   varLabels: iid Status ... Relation_2 (18 total)
#>   varMetadata: labelDescription
#> featureData: none
#> experimentData: use 'experimentData(object)'
#> Annotation:

# Inspect expression and sample features
Biobase::exprs(skcm)[1:3, 1:3]
#>                   day0_rep1   day0_rep2   day1_rep1
#> ENSG00000146038  0.52247683  1.33898510  2.05963956
#> ENSG00000156273 18.32533455 17.23301001 14.76847017
#> ENSG00000115896  0.01451423  0.05463269  0.01462146

# ---- Run the classifier ----
pred <- EmbryoRadar_pred(ExpressionSet = skcm,
                         input_gene_annotations = "ensembl",
                         threshold = "simulation_2.0",
                         model = "trimmed",
                         max_score = FALSE)
#> Warning: Ignoring 165 missing-gene rules for Maternal.
#> Warning: Ignoring 79 missing-gene rules for ZGA.
#> Warning: Ignoring 97 missing-gene rules for Morula.
#> Warning: Ignoring 138 missing-gene rules for TE.
#> Warning: Ignoring 124 missing-gene rules for EPI.
#> Warning: Ignoring 168 missing-gene rules for Adult.
#> Warning: Ignoring 194 missing-gene rules for SC.
head(pred$prediction)
#>             Maternal        ZGA     Morula        TE       EPI     Adult
#> day0_rep1 0.02786308 0.00000000 0.11238476 0.1803271 0.3401315 0.3166057
#> day0_rep2 0.02786308 0.00000000 0.11238476 0.1803271 0.3401315 0.3166057
#> day1_rep1 0.02786308 0.00000000 0.08269503 0.2793331 0.4024617 0.3166057
#> day1_rep2 0.02786308 0.00000000 0.08269503 0.2795988 0.3104947 0.3164038
#> day3_rep1 0.02786308 0.00000000 0.11238476 0.2161144 0.3206012 0.3164038
#> day3_rep2 0.02786308 0.09794585 0.14519239 0.3084280 0.2926962 0.4097516
#>                  SC max_score tie_flag prediction
#> day0_rep1 0.8339269        SC     <NA>        EPI
#> day0_rep2 0.8339269        SC     <NA>        EPI
#> day1_rep1 0.4944882        SC     <NA>        EPI
#> day1_rep2 0.4944882        SC     <NA>        EPI
#> day3_rep1 0.6686660        SC     <NA>        EPI
#> day3_rep2 0.4944882        SC     <NA>     EPI&TE
```

``` r
# ---- Check sample alignment ----
all(pred$prediction$sample == Biobase::sampleNames(skcm))
#> [1] TRUE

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
#>  [1] vctrs_0.7.3         cli_3.6.6           knitr_1.52         
#>  [4] rlang_1.3.0         xfun_0.63           otel_0.3.0         
#>  [7] purrr_1.2.2         generics_0.1.4      S7_1.0.0           
#> [10] labeling_0.4.3      glue_1.8.1          htmltools_0.5.9    
#> [13] Biobase_2.68.0      scales_1.4.0        rmarkdown_2.32     
#> [16] grid_4.5.2          tibble_3.3.1        evaluate_1.0.5     
#> [19] fastmap_1.2.0       yaml_2.3.12         lifecycle_1.0.5    
#> [22] compiler_4.5.2      dplyr_1.2.1         RColorBrewer_1.1-3 
#> [25] pkgconfig_2.0.3     tidyr_1.3.2         farver_2.1.2       
#> [28] digest_0.6.39       R6_2.6.1            tidyselect_1.2.1   
#> [31] dichromat_2.0-1     pillar_1.11.1       magrittr_2.0.5     
#> [34] withr_3.0.3         tools_4.5.2         gtable_0.3.6       
#> [37] BiocGenerics_0.54.1
```
