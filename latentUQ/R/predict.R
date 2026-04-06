#' Predict from a fitted latentUQ object
#'
#' @param object A fitted latentUQ object.
#' @param newdata Optional new data for prediction. Can be:
#'   (1) NULL, in which case object$data[[split]] is used,
#'   (2) a list with components like X and optionally Z,
#'   (3) a raw X_test object.
#' @param target Prediction target: "both", "latent", or "output".
#' @param split Data split to use when newdata is NULL. Default is "test".
#' @param use_calibration Logical; whether to use calibrated latent prediction
#'   when target includes output.
#' @param latent_source Which latent source to use for output prediction.
#'   One of "predicted", "calibrated", or "observed".
#' @param include_uncalibrated Logical; passed to predict_layer1_core().
#' @param include_calibrated Logical; passed to predict_layer1_core().
#' @param include_obs_only Logical; passed to predict_layer1_core().
#' @param ... Additional arguments passed to lower-level prediction functions.
#'
#' @return An object of class "latentUQ_prediction".
#' @export
predict.latentUQ <- function(object,
                             newdata = NULL,
                             target = c("both", "latent", "output"),
                             split = "test",
                             use_calibration = FALSE,
                             latent_source = c("predicted", "calibrated", "observed"),
                             include_uncalibrated = TRUE,
                             include_calibrated = TRUE,
                             include_obs_only = TRUE,
                             ...) {

  target <- match.arg(target)
  latent_source <- match.arg(latent_source)

  # ------------------------------------------------------------
  # 0. Validate object
  # ------------------------------------------------------------
  if (is.null(object)) {
    stop("`object` must be provided.")
  }

  if (!inherits(object, "latentUQ")) {
    warning("`object` does not inherit from class 'latentUQ'. Proceeding anyway.")
  }

  if (is.null(object$fit)) {
    stop("`object$fit` is missing.")
  }

  if (is.null(object$data)) {
    stop("`object$data` is missing.")
  }

  if (is.null(object$config)) {
    stop("`object$config` is missing.")
  }

  config <- object$config

  # ------------------------------------------------------------
  # 1. Resolve model components
  # ------------------------------------------------------------
  fit_layer1 <- NULL
  fit_layer2 <- NULL

  if (!is.null(object$fit$layer1)) {
    fit_layer1 <- object$fit$layer1
  } else if (!is.null(object$fit_Z)) {
    fit_layer1 <- object$fit_Z
  }

  if (!is.null(object$fit$layer2)) {
    fit_layer2 <- object$fit$layer2
  } else if (!is.null(object$fit_W)) {
    fit_layer2 <- object$fit_W
  }

  if (target %in% c("both", "latent", "output") && is.null(fit_layer1)) {
    stop("Layer 1 fit not found in `object`.")
  }

  # ------------------------------------------------------------
  # 2. Resolve X_test and Z_test
  # ------------------------------------------------------------
  X_test <- NULL
  Z_test <- NULL
  W_test <- NULL
  data_origin <- NULL

  if (is.null(newdata)) {
    data_origin <- paste0("object$data$", split)

    # Try object$data$X[[split]]
    if (!is.null(object$data$X[[split]])) {
      X_test <- object$data$X[[split]]
    }

    # Try object$data$Z[[split]]
    if (!is.null(object$data$Z[[split]])) {
      Z_test <- object$data$Z[[split]]
    }

    # Try object$data$W[[split]]
    if (!is.null(object$data$W[[split]])) {
      W_test <- object$data$W[[split]]
    }

    if (is.null(X_test)) {
      stop(sprintf("X data for split '%s' not found in `object$data$X`.", split))
    }

  } else {
    data_origin <- "newdata"

    # Case 1: newdata is a full list like list(X=..., Z=..., W=...)
    if (is.list(newdata) && !is.null(newdata$X)) {
      X_test <- newdata$X

      if (!is.null(newdata$Z)) {
        Z_test <- newdata$Z
      }
      if (!is.null(newdata$W)) {
        W_test <- newdata$W
      }

    # Case 2: newdata is already an X_test-like object
    } else {
      X_test <- newdata
    }
  }

  # ------------------------------------------------------------
  # 3. Layer 1 prediction
  # ------------------------------------------------------------
  pred_layer1 <- NULL

  if (target %in% c("both", "latent", "output")) {
    pred_layer1 <- predict_layer1_core(
      model = fit_layer1,
      X_test = X_test,
      Z_test = Z_test,
      config = config,
      include_uncalibrated = include_uncalibrated,
      include_calibrated = include_calibrated,
      include_obs_only = include_obs_only
    )
  }

  # ------------------------------------------------------------
  # 4. Select latent input for layer 2
  # ------------------------------------------------------------
  latent_for_output <- NULL
  latent_mode_used <- NULL

  if (target %in% c("both", "output")) {

    if (latent_source == "predicted") {
      if (is.null(pred_layer1$uncalibrated)) {
        stop("Requested `latent_source = 'predicted'`, but uncalibrated prediction is not available.")
      }
      latent_for_output <- pred_layer1$uncalibrated
      latent_mode_used <- "uncalibrated"
    }

    if (latent_source == "calibrated") {
      if (is.null(pred_layer1$calibrated)) {
        stop("Requested `latent_source = 'calibrated'`, but calibrated prediction is not available.")
      }
      latent_for_output <- pred_layer1$calibrated
      latent_mode_used <- "calibrated"
    }

    if (latent_source == "observed") {
      if (is.null(pred_layer1$obs_only)) {
        stop("Requested `latent_source = 'observed'`, but obs_only prediction is not available.")
      }
      latent_for_output <- pred_layer1$obs_only
      latent_mode_used <- "obs_only"
    }

    # Legacy override
    if (isTRUE(use_calibration) && !is.null(pred_layer1$calibrated)) {
      latent_for_output <- pred_layer1$calibrated
      latent_mode_used <- "calibrated"
    }
  }

  # ------------------------------------------------------------
  # 5. Layer 2 prediction
  # ------------------------------------------------------------
  pred_layer2 <- NULL

  if (target %in% c("both", "output")) {
    if (is.null(fit_layer2)) {
      warning("Layer 2 fit not found. Returning latent predictions only.")
    } else {
        pred_layer2 <- predict_layer2(
        model = fit_layer2,
        Z_pred_uncalibrated = pred_layer1$uncalibrated,
        Z_pred_calibrated   = pred_layer1$calibrated,
        Z_pred_obs_only     = pred_layer1$obs_only,
        X_test = X_test,
        config = config
        )
    }
  }

  # ------------------------------------------------------------
  # 6. Build output object
  # ------------------------------------------------------------
  out <- list(
    call = match.call(),
    input = list(
      X = X_test,
      Z = Z_test,
      W = W_test
    ),
    predictions = list(
      layer1 = pred_layer1,
      layer2 = pred_layer2
    ),
    meta = list(
      target = target,
      split = split,
      data_origin = data_origin,
      latent_source = latent_source,
      latent_mode_used = latent_mode_used,
      use_calibration = use_calibration
    ),
    model_info = list(
      has_layer1 = !is.null(fit_layer1),
      has_layer2 = !is.null(fit_layer2)
    )
  )

  class(out) <- "latentUQ_prediction"
  return(out)
}