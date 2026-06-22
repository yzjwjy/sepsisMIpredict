## sepsisMIpredict
## function: predict_sepsis_mi()

.get_model <- function() {
  model_rds <- system.file("extdata", "sepsisMI_model_bundle.rds", package = "sepsisMIpredict")
  model <- readRDS(model_rds)
  model$final_genes <- trimws(as.character(model$final_genes))
  model$final_genes <- model$final_genes[!is.na(model$final_genes) & model$final_genes != ""]
  if (is.null(model$subtypes)) {
    model$subtypes <- c("MI1", "MI2", "MI3")
  }
  model
}

.as_numeric_matrix <- function(x) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  x
}

.read_expr <- function(expr) {
  if (is.character(expr) && length(expr) == 1) {
    if (!file.exists(expr)) {
      stop("Expression file does not exist: ", expr, call. = FALSE)
    }
    ext <- tolower(tools::file_ext(expr))
    if (ext == "rds") {
      x <- readRDS(expr)
    } else if (ext == "csv") {
      x <- utils::read.csv(expr, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
    } else if (ext %in% c("txt", "tsv")) {
      x <- utils::read.delim(expr, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
    } else {
      stop("Unsupported expression file type. Use csv, tsv, txt, or rds.", call. = FALSE)
    }
  } else {
    x <- expr
  }
  .as_numeric_matrix(x)
}

.collapse_duplicate_genes <- function(expr) {
  expr <- .as_numeric_matrix(expr)
  genes <- trimws(as.character(rownames(expr)))
  if (any(is.na(genes) | genes == "")) {
    stop("Gene symbols must be provided as row names.", call. = FALSE)
  }
  rownames(expr) <- genes

  if (!anyDuplicated(genes)) {
    return(expr)
  }

  idx <- split(seq_len(nrow(expr)), genes)
  out <- do.call(
    rbind,
    lapply(idx, function(i) colMeans(expr[i, , drop = FALSE], na.rm = TRUE))
  )
  rownames(out) <- names(idx)
  .as_numeric_matrix(out)
}

.sanitize_prob <- function(prob, classes, n_expected) {
  prob <- as.data.frame(prob, check.names = FALSE)
  out <- matrix(0, nrow = n_expected, ncol = length(classes))
  colnames(out) <- classes

  common <- intersect(colnames(prob), classes)
  if (length(common) > 0) {
    out[, common] <- as.matrix(prob[, common, drop = FALSE])
  }

  rs <- rowSums(out, na.rm = TRUE)
  bad <- is.na(rs) | rs <= 0
  if (any(!bad)) {
    out[!bad, ] <- out[!bad, , drop = FALSE] / rs[!bad]
  }
  if (any(bad)) {
    out[bad, ] <- 1 / length(classes)
  }

  as.data.frame(out, check.names = FALSE)
}

.scale_by_model <- function(x, model, genes) {
  center <- model$final_scaling_parameters$center[genes]
  scale <- model$final_scaling_parameters$scale[genes]
  scale[is.na(scale) | scale == 0] <- 1
  sweep(sweep(x, 2, center, "-"), 2, scale, "/")
}

.predict_model <- function(model, x) {
  classes <- model$subtypes
  
  if (!requireNamespace("e1071", quietly = TRUE)) {
    stop("Package 'e1071' is required for SVM prediction.", call. = FALSE)
  }
  
  pred <- predict(
    model$final_model,
    newdata = as.data.frame(x),
    probability = TRUE
  )
  
  prob <- attr(pred, "probabilities")
  
  list(
    pred = factor(as.character(pred), levels = classes),
    prob = .sanitize_prob(prob, classes, n_expected = nrow(x))
  )
}

#' Predict sepsis metabolism-immune subtype
#'
#' @param expr Expression matrix or path to csv/tsv/txt/rds. Genes should be rows and samples should be columns.
#' @param output_csv Output CSV path. If NULL, no file is written.
#' @param log2_transform Whether to apply log2(expr + pseudocount) before ComBat.
#' @param pseudocount Pseudocount for log2 transformation.
#' @param use_combat Whether to perform ComBat adjustment against the embedded model reference.
#' @param include_prob Whether to include MI1/MI2/MI3 prediction probabilities.
#' @param input_orientation Matrix orientation: genes_by_samples, samples_by_genes, or auto.
#' @return A data frame containing Sample and Predicted_Subtype.
#' @export
predict_sepsis_mi <- function(
    expr,
    output_csv = "MI_prediction.csv",
    log2_transform = TRUE,
    pseudocount = 1,
    use_combat = TRUE,
    include_prob = FALSE,
    input_orientation = c("genes_by_samples", "samples_by_genes", "auto")
) {
  input_orientation <- match.arg(input_orientation)
  model <- .get_model()
  genes <- model$final_genes

  expr <- .read_expr(expr)

  if (input_orientation == "samples_by_genes") {
    expr <- t(expr)
  } else if (input_orientation == "auto") {
    row_hits <- sum(genes %in% trimws(as.character(rownames(expr))))
    col_hits <- sum(genes %in% trimws(as.character(colnames(expr))))
    if (col_hits > row_hits) {
      expr <- t(expr)
    }
  }

  if (is.null(rownames(expr)) || is.null(colnames(expr))) {
    stop("Expression matrix must have gene symbols as row names and sample IDs as column names.", call. = FALSE)
  }

  expr <- .collapse_duplicate_genes(expr)
  expr <- expr[apply(expr, 1, function(z) all(is.finite(z))), , drop = FALSE]

  missing_genes <- setdiff(genes, rownames(expr))
  if (length(missing_genes) > 0) {
    stop(
      "Input expression matrix is missing ", length(missing_genes),
      " required model genes: ", paste(missing_genes, collapse = ", "),
      call. = FALSE
    )
  }

  expr <- expr[genes, , drop = FALSE]

  if (log2_transform) {
    if (any(expr < 0, na.rm = TRUE)) {
      stop("Negative values found. Cannot apply log2 transformation. Set log2_transform = FALSE if data are already transformed.", call. = FALSE)
    }
    expr <- log2(expr + pseudocount)
  }

  if (use_combat) {
    if (!requireNamespace("sva", quietly = TRUE)) {
      stop("Package 'sva' is required for ComBat. Install it or set use_combat = FALSE.", call. = FALSE)
    }

    ref <- .as_numeric_matrix(model$reference_expr_for_combat)
    if (all(genes %in% colnames(ref)) && !all(genes %in% rownames(ref))) {
      ref <- t(ref)
    }
    ref <- ref[genes, , drop = FALSE]
    merged <- cbind(ref, expr)
    batch <- factor(c(rep("ModelReference", ncol(ref)), rep("NewData", ncol(expr))))
    mean_only <- any(table(batch) < 2)

    combat <- sva::ComBat(
      dat = merged,
      batch = batch,
      mod = NULL,
      par.prior = TRUE,
      prior.plots = FALSE,
      mean.only = mean_only
    )

    expr <- combat[genes, colnames(expr), drop = FALSE]
  }

  x <- t(expr)
  x <- .scale_by_model(x, model, genes)
  x <- .as_numeric_matrix(x)

  pred <- .predict_model(model, x)

  out <- data.frame(
    Sample = rownames(x),
    Predicted_Subtype = as.character(pred$pred),
    stringsAsFactors = FALSE
  )

  if (include_prob) {
    prob <- pred$prob
    colnames(prob) <- paste0("Prob_", colnames(prob))
    out <- cbind(out, prob)
  }

  if (!is.null(output_csv)) {
    utils::write.csv(out, output_csv, row.names = FALSE)
  }

  out
}
