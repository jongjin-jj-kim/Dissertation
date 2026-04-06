# =========================================================
# Generic
# =========================================================

#' Fit a model object
#'
#' @param x An object.
#' @param ... Additional arguments.
#' @export
fit <- function(x, ...) {
  UseMethod("fit")
}


# =========================================================
# S3 method for latentUQ
# =========================================================

#' Fit a latentUQ object
#'
#' @param x A latentUQ object.
#' @param ... Additional arguments passed to internal fitting functions.
#'
#' @return An updated latentUQ object with fitted results stored in `x$fit`.
#' @export
fit.latentUQ <- function(x, ...) {

  # -------------------------------------------------------
  # basic validation
  # -------------------------------------------------------
  if (!inherits(x, "latentUQ")) {
    stop("`x` must be a latentUQ object.")
  }

  if (is.null(x$data)) {
    stop("`x$data` is missing.")
  }

  if (is.null(x$config)) {
    stop("`x$config` is missing.")
  }

  if (is.null(x$data$X$train)) {
    stop("Training input data `x$data$X$train` is missing.")
  }

  if (is.null(x$data$Z$train)) {
    stop("Training latent data `x$data$Z$train` is missing.")
  }

  if (is.null(x$data$W$train)) {
    stop("Training output data `x$data$W$train` is missing.")
  }

  # -------------------------------------------------------
  # run end-to-end fitting
  # -------------------------------------------------------
  fit_res <- run_fitting_pipeline(
    data = x$data,
    config = x$config,
    ...
  )

  # -------------------------------------------------------
  # store results in object
  # -------------------------------------------------------
  x$fit <- fit_res

  return(x)
}


# =========================================================
# Pipeline orchestrator
# =========================================================

#' Run full fitting pipeline
#'
#' @param data Data list from a latentUQ object.
#' @param config Configuration list.
#' @param ... Additional arguments.
#'
#' @return A list containing layer-specific models and train/test fitted values.
run_fitting_pipeline <- function(data, config, ...) {

  fit1 <- fit_layer1(
    X = data$X$train,
    Z = data$Z$train,
    config = config,
    ...
  )

  fit2 <- fit_layer2(
    W = data$W$train,
    fit_Z = fit1$model,
    config = config,
    ...
  )

  metrics_train <- evaluate_train_fit(
    data = data,
    fit1 = fit1,
    fit2 = fit2
  )

  list(
    layer1 = fit1,
    layer2 = fit2,
    train = list(
      Z = fit1$train,
      W = fit2$train
    ),
    metrics = list(
      train = metrics_train
    )
  )
}

