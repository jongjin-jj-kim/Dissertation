#' Core prediction for layer 2 output model
#'
#' @param model Fitted layer 2 object. Can be either:
#'   (1) the full fit2 object with $model and $meta, or
#'   (2) a compact object already containing gamma_post and meta.
#' @param Z_new A data.frame or matrix with latent columns.
#' @param config Configuration list.
#' @param ci Length-2 numeric vector for predictive interval probabilities.
#' @param use_posterior Logical; if TRUE and posterior samples exist, use them.
#'
#' @return A data.frame with w_hat, pred_sd, lo, hi.
#' @export
predict_layer2_core <- function(model,
                                Z_new,
                                config,
                                ci = c(0.05, 0.95),
                                use_posterior = TRUE) {

  # ------------------------------------------------------------
  # 0. unwrap layer2 object
  # ------------------------------------------------------------
  if (!is.null(model$model) && !is.null(model$meta)) {
    fit_obj <- model$model
    meta_obj <- model$meta
  } else {
    fit_obj <- model
    meta_obj <- model$meta
  }

  if (is.null(fit_obj$gamma_post)) {
    cat("Available names in fit_obj:\n")
    print(names(fit_obj))
    stop("`gamma_post` not found in layer2 model.")
  }

  if (is.null(meta_obj)) {
    stop("`meta` not found in layer2 model.")
  }

  degree <- meta_obj$degree
  mode   <- if (!is.null(meta_obj$mode)) meta_obj$mode else "poly"

  blocks <- if (!is.null(meta_obj$blocks)) {
    meta_obj$blocks
  } else {
    names(config$scenario$latent$variables)
  }

  # ------------------------------------------------------------
  # 1. Resolve latent matrix
  # ------------------------------------------------------------
  if (is.data.frame(Z_new) || is.matrix(Z_new)) {
    Z_local <- as.data.frame(Z_new)
  } else {
    stop("`Z_new` must be a data.frame or matrix.")
  }

  if (!all(blocks %in% colnames(Z_local))) {
    cat("Expected block columns:\n")
    print(blocks)
    cat("Available Z_new columns:\n")
    print(colnames(Z_local))
    stop("Not all latent block names are present in `Z_new`.")
  }

  Z_local <- as.matrix(Z_local[, blocks, drop = FALSE])

  # ------------------------------------------------------------
  # 2. Construct design matrix
  # ------------------------------------------------------------
  Psi <- build_pce_basis_matrix(
    X = Z_local,
    degree = degree,
    mode = mode
  )

  # ------------------------------------------------------------
  # 3. Align coefficients
  # ------------------------------------------------------------
  B <- if (!is.null(fit_obj$gamma_samples)) fit_obj$gamma_samples else NULL
  beta_hat <- as.numeric(fit_obj$gamma_post)

  p_fit <- if (!is.null(B)) ncol(B) else length(beta_hat)

  if (ncol(Psi) != p_fit) {
    cat("ncol(Psi):", ncol(Psi), "\n")
    cat("p_fit:", p_fit, "\n")
    cat("degree:", degree, "\n")
    cat("mode:", mode, "\n")
    stop("Design matrix columns do not match fitted coefficients.")
  }

  # ------------------------------------------------------------
  # 4. Prediction
  # ------------------------------------------------------------
  if (isTRUE(use_posterior) &&
      !is.null(fit_obj$gamma_samples) &&
      !is.null(fit_obj$tauW_samples)) {

    tau <- fit_obj$tauW_samples
    MU  <- Psi %*% t(B)

    mu_mean <- rowMeans(MU)
    mu_sd_param <- apply(MU, 1, sd)
    sigma2_mean <- mean(1 / tau)

    pred_sd <- sqrt(mu_sd_param^2 + sigma2_mean)
    lo <- qnorm(ci[1], mu_mean, pred_sd)
    hi <- qnorm(ci[2], mu_mean, pred_sd)

    out <- data.frame(
      w_hat = mu_mean,
      pred_sd = pred_sd,
      lo = lo,
      hi = hi
    )

  } else {
    mu <- as.vector(Psi %*% beta_hat)

    sigma2 <- if (!is.null(fit_obj$sigmaW_post)) fit_obj$sigmaW_post else NA_real_
    pred_sd <- if (is.na(sigma2)) NA_real_ else sqrt(sigma2)

    lo <- if (is.na(pred_sd[1])) NA_real_ else qnorm(ci[1], mu, pred_sd)
    hi <- if (is.na(pred_sd[1])) NA_real_ else qnorm(ci[2], mu, pred_sd)

    out <- data.frame(
      w_hat = mu,
      pred_sd = pred_sd,
      lo = lo,
      hi = hi
    )
  }

  return(out)
}


#' Convenience bundle for layer 2 prediction across latent modes
#'
#' @param model Fitted layer 2 object.
#' @param Z_pred_uncalibrated Named list of latent predictions by block.
#' @param Z_pred_calibrated Named list of latent predictions by block.
#' @param Z_pred_obs_only Named list of latent predictions by block.
#' @param X_test X_data$test object.
#' @param config Configuration list.
#' @param use_posterior Logical; whether to use posterior samples if available.
#' @param ci Length-2 numeric vector for predictive interval probabilities.
#' @param sensor Optional sensor label. If NULL, inferred from config.
#'
#' @return A list with predictions by mode and combined output.
#' @export
predict_layer2 <- function(model,
                           Z_pred_uncalibrated = NULL,
                           Z_pred_calibrated = NULL,
                           Z_pred_obs_only = NULL,
                           X_test,
                           config,
                           use_posterior = TRUE,
                           ci = c(0.05, 0.95),
                           sensor = NULL) {

  blocks <- names(config$scenario$latent$variables)

  if (is.null(blocks) || length(blocks) == 0) {
    stop("Could not determine latent block names from config$scenario$latent$variables.")
  }

  if (is.null(sensor)) {
    sensor <- config$experiment$data_split$test$sensors[[1]]
  }

  build_Zhat_df <- function(pred_Z) {
    if (is.null(pred_Z)) return(NULL)

    n_grid <- nrow(X_test$config$grid)
    reps   <- X_test$config$replicates
    N      <- n_grid * reps

    # block names sanity check
    missing_blocks <- setdiff(blocks, names(pred_Z))
    if (length(missing_blocks) > 0) {
      cat("Available names in pred_Z:\n")
      print(names(pred_Z))
      stop(sprintf(
        "Missing latent prediction blocks: %s",
        paste(missing_blocks, collapse = ", ")
      ))
    }

    # each block length check
    for (b in blocks) {
      if (length(pred_Z[[b]]) != N) {
        stop(sprintf(
          "pred_Z[['%s']] length %d != expected %d (= n_grid * replicates)",
          b, length(pred_Z[[b]]), N
        ))
      }
    }

    # make Z dataframe
    Z_df <- as.data.frame(
      setNames(
        lapply(blocks, function(b) as.numeric(pred_Z[[b]])),
        blocks
      )
    )

    if (nrow(Z_df) != N) {
      stop(sprintf(
        "Constructed Z_df has %d rows but expected %d.",
        nrow(Z_df), N
      ))
    }

    Z_df$Grid <- factor(rep(seq_len(n_grid), each = reps))

    grid_df <- as.data.frame(X_test$config$grid)
    grid_df$Grid <- factor(seq_len(nrow(grid_df)))

    out <- merge(Z_df, grid_df, by = "Grid", sort = FALSE)

    if (nrow(out) != N) {
      warning(sprintf(
        "Merged Zhat data has %d rows; expected %d. Check Grid merge.",
        nrow(out), N
      ))
    }

    out
  }

  df_uncal <- build_Zhat_df(Z_pred_uncalibrated)
  df_calib <- build_Zhat_df(Z_pred_calibrated)
  df_obson <- build_Zhat_df(Z_pred_obs_only)

  pred_uncal <- NULL
  pred_calib <- NULL
  pred_obson <- NULL

  if (!is.null(df_uncal)) {
    pred_uncal <- cbind(
      df_uncal,
      predict_layer2_core(
        model = model,
        Z_new = df_uncal[, blocks, drop = FALSE],
        config = config,
        ci = ci,
        use_posterior = use_posterior
      ),
      Mode = "Predicted"
    )
  }

  if (!is.null(df_calib)) {
    pred_calib <- cbind(
      df_calib,
      predict_layer2_core(
        model = model,
        Z_new = df_calib[, blocks, drop = FALSE],
        config = config,
        ci = ci,
        use_posterior = use_posterior
      ),
      Mode = paste0("Calibrated_", sensor)
    )
  }

  if (!is.null(df_obson)) {
    pred_obson <- cbind(
      df_obson,
      predict_layer2_core(
        model = model,
        Z_new = df_obson[, blocks, drop = FALSE],
        config = config,
        ci = ci,
        use_posterior = use_posterior
      ),
      Mode = paste0("ObsOnly_", sensor)
    )
  }

  all_pred <- dplyr::bind_rows(pred_uncal, pred_calib, pred_obson)

  list(
    by_mode = list(
      uncalibrated = pred_uncal,
      calibrated   = pred_calib,
      obs_only     = pred_obson
    ),
    all = all_pred
  )
}