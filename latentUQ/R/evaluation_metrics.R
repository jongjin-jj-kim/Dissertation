# =========================================================
# Evaluation helpers
# =========================================================

#' Evaluate fitted performance on training data
#'
#' @param data Data object containing true latent and output values
#' @param latent_fit Fitted results from layer 1 (X -> Z)
#' @param output_fit Fitted results from layer 2 (Z -> W)
#' @param metrics Character vector of metrics to compute
#'
#' @return A list with latent and output performance metrics
#' @export
evaluate_train_fitted <- function(data,
                                  latent_fit,
                                  output_fit,
                                  metrics = c("RMSE", "KL_kde", "KD")) {

  out <- list()

  # -------------------------------------------------------
  # [latent performance]
  # truth: data$Z$train[[z]]$latent
  # pred : latent_fit$train[[z]]
  # -------------------------------------------------------
  latent_metrics <- list()

  if (!is.null(data$Z$train)) {
    for (z in names(data$Z$train)) {

      truth_z <- data$Z$train[[z]]$latent
      pred_z  <- latent_fit$train[[z]]

      if (!is.null(truth_z) && !is.null(pred_z)) {
        latent_metrics[[z]] <- evaluate_all_metrics(
          truth   = truth_z,
          pred    = pred_z,
          metrics = metrics
        )
      } else {
        latent_metrics[[z]] <- NULL
      }
    }
  }

  # -------------------------------------------------------
  # [output performance]
  # truth: prefer true, fallback to observed
  # pred : output_fit$train
  # -------------------------------------------------------
  truth_w <- NULL

  if (!is.null(data$W$train$true)) {
    truth_w <- data$W$train$true
  } else if (!is.null(data$W$train$obs)) {
    truth_w <- data$W$train$obs
  }

  output_metrics <- NULL

  if (!is.null(truth_w) && !is.null(output_fit$train)) {
    output_metrics <- evaluate_all_metrics(
      truth   = truth_w,
      pred    = output_fit$train,
      metrics = metrics
    )
  }

  # -------------------------------------------------------
  # assemble output
  # -------------------------------------------------------
  out$latent <- latent_metrics
  out$output <- output_metrics

  return(out)
}




#' Compute a single evaluation metric
#'
#' @param metric Character string specifying the metric name.
#' @param truth Numeric vector of true values.
#' @param pred Numeric vector of estimated or predicted values.
#'
#' @return A numeric scalar.
#' @export
compute_metric <- function(metric, truth, pred) {

  truth <- as.numeric(truth)
  pred  <- as.numeric(pred)

  if (length(truth) != length(pred)) {
    stop("`truth` and `pred` must have the same length.")
  }

  metric_fun <- .metric_registry[[metric]]

  if (is.null(metric_fun)) {
    stop(sprintf(
      "Unsupported metric: %s. Available metrics are: %s",
      metric,
      paste(names(.metric_registry), collapse = ", ")
    ))
  }

  return(metric_fun(truth, pred))
}


#' Evaluate multiple metrics at once
#'
#' @param truth Numeric vector of true values.
#' @param pred Numeric vector of estimated or predicted values.
#' @param metrics Character vector of metric names.
#'
#' @return A named list of metric values.
#' @export
evaluate_all_metrics <- function(truth, pred,
                                 metrics = c("RMSE", "KL_kde", "KD")) {

  truth <- as.numeric(truth)
  pred  <- as.numeric(pred)

  if (length(truth) != length(pred)) {
    stop("`truth` and `pred` must have the same length.")
  }

  out <- setNames(vector("list", length(metrics)), metrics)

  for (m in metrics) {
    out[[m]] <- compute_metric(
      metric = m,
      truth  = truth,
      pred   = pred
    )
  }

  return(out)
}


#' Histogram-based KL divergence
#'
#' @param x Numeric vector.
#' @param y Numeric vector.
#' @param breaks Number of histogram breaks.
#'
#' @return A numeric scalar.
KL_hist <- function(x, y, breaks = 30) {
  h_x <- hist(x, breaks = breaks, plot = FALSE)
  h_y <- hist(y, breaks = h_x$breaks, plot = FALSE)

  p <- h_x$density + 1e-10
  q <- h_y$density + 1e-10

  dx <- diff(h_x$breaks)
  kl <- sum(p * log(p / q) * dx)

  return(kl)
}


#' Empirical KL divergence using ECDF-based approximation
#'
#' @param x Numeric vector.
#' @param y Numeric vector.
#'
#' @return A numeric scalar.
KL_empirical <- function(x, y) {

  x <- as.numeric(x)
  y <- as.numeric(y)

  dx <- diff(sort(unique(x)))
  dy <- diff(sort(unique(y)))

  if (length(dx) == 0 || length(dy) == 0) {
    return(NA_real_)
  }

  e <- min(min(dx), min(dy)) / 2
  n <- length(x)

  P <- my_ecdf(x)
  Q <- my_ecdf(y)

  kl <- sum(log((P(x) - P(x - e) + 1e-10) /
                  (Q(x) - Q(x - e) + 1e-10))) / n

  return(kl)
}


#' Construct empirical CDF with interpolation
#'
#' @param x Numeric vector.
#'
#' @return A function.
my_ecdf <- function(x) {
  x <- sort(x)
  x_u <- unique(x)
  n <- length(x)

  x_rle <- rle(x)$lengths
  y <- (cumsum(x_rle) - 0.5) / n

  stats::approxfun(
    x = x_u,
    y = y,
    method = "linear",
    yleft = 0,
    yright = 1,
    rule = 2
  )
}


#' KDE-based KL divergence
#'
#' @param x Numeric vector.
#' @param y Numeric vector.
#' @param bw Bandwidth rule.
#'
#' @return A numeric scalar.
KL_kde <- function(x, y, bw = "nrd0") {

  dx <- stats::density(x, bw = bw, n = 512)
  dy <- stats::density(y, bw = bw, n = 512)

  eps <- 1e-10

  px <- dx$y + eps
  qx <- stats::approx(dy$x, dy$y, xout = dx$x, rule = 2)$y + eps

  kl <- sum(px * log(px / qx)) * mean(diff(dx$x))
  return(kl)
}


#' Kolmogorov distance between two empirical distributions
#'
#' @param x Numeric vector.
#' @param y Numeric vector.
#'
#' @return A numeric scalar.
kolmogorov_dist <- function(x, y) {
  ecdf_x <- stats::ecdf(x)
  ecdf_y <- stats::ecdf(y)

  z <- sort(unique(c(x, y)))
  max(abs(ecdf_x(z) - ecdf_y(z)))
}


#' L2 distance between kernel density estimates
#'
#' @param x Numeric vector.
#' @param y Numeric vector.
#' @param bw Bandwidth rule.
#'
#' @return A numeric scalar.
l2_dist <- function(x, y, bw = "nrd0") {
  dx <- stats::density(x, bw = bw, n = 512)
  dy <- stats::density(y, bw = bw, n = 512)

  p <- dx$y
  q <- stats::approx(dy$x, dy$y, xout = dx$x, rule = 2)$y

  l2 <- sum((p - q)^2) * mean(diff(dx$x))
  return(l2)
}


#' Compare latent metrics and print a brief summary
#'
#' @param truth Numeric vector of true values.
#' @param pred Numeric vector of estimated values.
#' @param label Label for the estimate.
#'
#' @return A named list of summary metrics.
compare_latent_metrics <- function(truth, pred, label = "Z_est") {

  res <- compute_metrics(
    truth = truth,
    pred = pred,
    metrics = c("KL_empirical", "KL_kde", "KD", "L2")
  )

  cat("===== Comparison between True and", label, "=====\n")
  cat("Empirical KL Divergence (ECDF): ", round(res$KL_empirical, 4), "\n")
  cat("KL Divergence (KDE): ", round(res$KL_kde, 4), "\n")
  cat("Kolmogorov Distance: ", round(res$KD, 4), "\n")
  cat("L2 Distance (KDE): ", round(res$L2, 4), "\n\n")

  return(res)
}

# metric registry ---------------------------------------------------------

.metric_registry <- list(
  RMSE = function(truth, pred) {
    sqrt(mean((pred - truth)^2))
  },
  KL_empirical = KL_empirical,
  KL_kde = KL_kde,
  KD = kolmogorov_dist,
  L2 = l2_dist
)
