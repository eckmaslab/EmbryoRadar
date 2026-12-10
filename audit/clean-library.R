# Exclude the machine's globally installed third-party packages, including
# packages installed directly into R's default library.
args <- commandArgs(TRUE)
base_only <- normalizePath(args[1])
core_lib <- normalizePath(args[2])
unlockBinding(".Library", baseenv())
assign(".Library", base_only, envir = baseenv())
lockBinding(".Library", baseenv())
.libPaths(c(core_lib, base_only), include.site = FALSE)
stopifnot(!requireNamespace("data.table", quietly=TRUE),
          !requireNamespace("multiclassPairs", quietly=TRUE),
          !requireNamespace("switchBox", quietly=TRUE),
          !requireNamespace("devtools", quietly=TRUE),
          !requireNamespace("pak", quietly=TRUE))
print(.libPaths())
source("tests/core.R")
stopifnot(all(loadedNamespaces() %in% c("EmbryoRadar", "base", "compiler", "utils", "stats", "graphics", "grDevices", "methods", "datasets")))
cat("PASS: all third-party packages inaccessible; only R namespaces plus EmbryoRadar loaded.\n")
print(loadedNamespaces())
