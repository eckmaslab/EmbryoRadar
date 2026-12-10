\name{calculate_tpm}
\alias{calculate_tpm}
\title{Calculate transcripts per million}
\usage{calculate_tpm(raw_counts, gene_lengths)}
\arguments{\item{raw_counts}{Numeric genes-by-samples count matrix.}\item{gene_lengths}{Numeric gene lengths in base pairs, in row order.}}
\description{Counts divided by gene lengths in kilobases are scaled to one million per column. Invalid lengths give NA rows. Zero-count libraries retain NaN for valid-length rows, matching the original implementation.}
\value{A numeric matrix with the input dimensions and dimnames.}
