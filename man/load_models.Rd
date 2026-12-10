\name{load_models}
\alias{load_models}
\title{Load original bundled classifier models}
\usage{load_models(model = c("trimmed", "200", "30", "10"),
  input_gene_annotations = c("original", "ensembl", "gene_name"))}
\arguments{\item{model}{Bundled model name.}\item{input_gene_annotations}{Gene identifier representation.}}
\description{Loads original serialized weights and optionally maps gene IDs. The default is trimmed. No model class names or weights are changed.}
\value{A list containing model and unique features.}
