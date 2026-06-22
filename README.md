## Install

```r
remotes::install_local("sepsisMIpredict")
```

## Predict

```r
library(sepsisMIpredict)

pred <- predict_sepsis_mi(
  expr = "expression_matrix.csv",
  output_csv = "MI_prediction.csv",
  log2_transform = FALSE
)
```

Input matrix should have gene symbols as row names and samples as columns.
