`sepsisMIpredict` is an R package developed to predict metabolism–immune (MI) subtypes in sepsis from transcriptomic expression data. The package implements a pre-trained support vector machine classifier derived from subtype-specific gene expression features. Given an input expression matrix with gene symbols as row names and samples as columns, `sepsisMIpredict` automatically checks the presence of model genes, aligns the input matrix to the model gene order, performs optional log2 transformation and ComBat adjustment using the embedded reference expression matrix, applies the training-derived scaling parameters, and outputs the predicted MI subtype for each sample. The package currently classifies samples into three MI subtypes, MI1, MI2, and MI3, representing distinct metabolism–immune profiles associated with sepsis heterogeneity and clinical risk. The output is provided as a CSV file containing sample identifiers and predicted subtype labels, with optional prediction probabilities for each MI subtype.


```r
library(sepsisMIpredict)

pred <- predict_sepsis_mi(
  expr = "expression_matrix.csv",
  output_csv = "MI_prediction.csv",
  log2_transform = FALSE
)
```

Input matrix should have gene symbols as row names and samples as columns.
