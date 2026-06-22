\name{predict_sepsis_mi}
\alias{predict_sepsis_mi}
\title{Predict sepsis metabolism-immune subtype}
\usage{
predict_sepsis_mi(expr, output_csv = "MI_prediction.csv", log2_transform = TRUE,
  pseudocount = 1, use_combat = TRUE, include_prob = FALSE,
  input_orientation = c("genes_by_samples", "samples_by_genes", "auto"))
}
\arguments{
\item{expr}{Expression matrix or path to csv/tsv/txt/rds. Genes should be rows and samples columns.}
\item{output_csv}{Output CSV path. If NULL, no file is written.}
\item{log2_transform}{Whether to apply log2(expr + pseudocount).}
\item{pseudocount}{Pseudocount for log2 transformation.}
\item{use_combat}{Whether to perform ComBat adjustment.}
\item{include_prob}{Whether to include class probabilities.}
\item{input_orientation}{Input matrix orientation.}
}
\value{A data frame with Sample and Predicted_Subtype columns.}
\description{Predicts sepsis metabolism-immune subtype using an embedded transcriptomic classifier.}
