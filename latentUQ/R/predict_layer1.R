#' Core prediction for layer 1 latent variables
#'
#' @param model Result of fit_layer1().
#' @param X_test X_data$test (list with $data, $config, etc.)
#' @param Z_test Z_data$test (list of blocks, each with true / observed values)
#' @param config Configuration list.
#' @param blocks Character vector of block names. If NULL, inferred from config.
#' @param sensor Which test sensor to use. If NULL, first test sensor in config is used.
#' @param include_uncalibrated Logical; whether to compute uncalibrated predictions.
#' @param include_calibrated Logical; whether to compute calibrated predictions.
#' @param include_obs_only Logical; whether to compute obs-only predictions.
#'
#' @return A named list with requested prediction outputs.
#' @export
predict_layer1_core <- function(model,
                                X_test,
                                Z_test = NULL,
                                config,
                                blocks = NULL,
                                sensor = NULL,
                                include_uncalibrated = TRUE,
                                include_calibrated = TRUE,
                                include_obs_only = TRUE) {

  # ------------------------------------------------------------
  # 0. Validate inputs
  # ------------------------------------------------------------
  if (missing(model) || is.null(model)) {
    stop("`model` must be provided.")
  }
  if (missing(X_test) || is.null(X_test)) {
    stop("`X_test` must be provided.")
  }
  if (missing(config) || is.null(config)) {
    stop("`config` must be provided.")
  }

  # ------------------------------------------------------------
  # 0.5 Infer latent block names and sensor
  # ------------------------------------------------------------
  if (is.null(blocks)) {
    if (!is.null(config$scenario$latent$variables)) {
      blocks <- names(config$scenario$latent$variables)
    } else if (!is.null(model$fit_best)) {
      blocks <- names(model$fit_best)
    } else {
      stop("Could not infer latent block names from `config` or `model`.")
    }
  }

  if (is.null(sensor)) {
    sensor <- config$experiment$data_split$test$sensors[[1]]
  }

  # ------------------------------------------------------------
  # 1. Run selected prediction modes
  # ------------------------------------------------------------
  out <- list()

  if (isTRUE(include_uncalibrated)) {
    pred_uncal <- predict_layer1_uncalibrated(
      X_new = X_test,
      fit_Z = model,
      config = config
    )
    out$uncalibrated <- pred_uncal[blocks]
  }

  if (isTRUE(include_calibrated)) {
    if (is.null(Z_test)) {
      stop("`Z_test` is required when include_calibrated = TRUE.")
    }

    pred_cal <- predict_layer1_calibrated(
      X_new = X_test,
      Z_theta_new = Z_test,
      fit_Z = model,
      config = config
    )
    out$calibrated <- pred_cal[blocks]
  }

  if (isTRUE(include_obs_only)) {
    if (is.null(Z_test)) {
      stop("`Z_test` is required when include_obs_only = TRUE.")
    }

    pred_obs <- predict_layer1_obs_only(
      X_new = X_test,
      Z_theta_new = Z_test,
      fit_Z = model,
      config = config
    )
    out$obs_only <- pred_obs[blocks]
  }

  # ------------------------------------------------------------
  # 2. Attach metadata
  # ------------------------------------------------------------
  reps <- NULL
  if (!is.null(config$experiment$data_split$test$replicates)) {
    reps <- config$experiment$data_split$test$replicates
  }

  out$meta <- list(
    blocks = blocks,
    sensor = sensor,
    replicates = reps
  )

  return(out)
}




#' Convenience bundle for layer 1 prediction, plotting, and metrics
#'
#' @param model Result of fit_layer1().
#' @param X_test X_data$test (list with $data, $config, etc.)
#' @param Z_test Z_data$test (list of blocks, each with true / observed values)
#' @param config Configuration list.
#' @param blocks Character vector of block names. If NULL, inferred from config.
#' @param sensor Which test sensor to use. If NULL, first test sensor in config is used.
#' @param make_plots Logical; whether to generate ggplot objects.
#' @param free_scales Logical; whether to use free facet scales.
#' @param round_digits Integer; rounding for facet strip labels.
#' @param include_uncalibrated Logical; whether to compute uncalibrated predictions.
#' @param include_calibrated Logical; whether to compute calibrated predictions.
#' @param include_obs_only Logical; whether to compute obs-only predictions.
#'
#' @return Invisible list containing predictions, density data, plots, and metrics.
#' @export
predict_layer1 <- function(model,
                           X_test,
                           Z_test,
                           config,
                           blocks = NULL,
                           sensor = NULL,
                           make_plots = TRUE,
                           free_scales = TRUE,
                           round_digits = 2,
                           include_uncalibrated = TRUE,
                           include_calibrated = TRUE,
                           include_obs_only = TRUE) {

  # ------------------------------------------------------------
  # 0. Pick blocks and sensor
  # ------------------------------------------------------------
  if (is.null(blocks)) {
    if (!is.null(config$latent_variables)) {
      blocks <- sapply(config$latent_variables, function(z) z$name)
    } else if (!is.null(model$fit_best)) {
      blocks <- names(model$fit_best)
    } else {
      stop("Could not infer latent block names from `config` or `model`.")
    }
  }

  if (is.null(sensor)) {
    sensor <- config$data_split$test$sensors[[1]]
  }

  # ------------------------------------------------------------
  # 1. Core predictions
  # ------------------------------------------------------------
  pred_core <- predict_layer1_core(
    model = model,
    X_test = X_test,
    Z_test = Z_test,
    config = config,
    blocks = blocks,
    sensor = sensor,
    include_uncalibrated = include_uncalibrated,
    include_calibrated = include_calibrated,
    include_obs_only = include_obs_only
  )

  Z_pred_uncalibrated <- pred_core$uncalibrated
  Z_pred_calibrated   <- pred_core$calibrated
  Z_pred_obs_only     <- pred_core$obs_only

  # ------------------------------------------------------------
  # 2. Wrap X / Z into full structure expected by helpers
  # ------------------------------------------------------------
  X_wrap <- list(test = X_test)
  Z_wrap <- list(test = Z_test)

  # ------------------------------------------------------------
  # 3. Build grid-wise density data
  # ------------------------------------------------------------
  gd_list <- make_all_blocks_grid_density(
    X = X_wrap,
    Z = Z_wrap,
    pred_Z = Z_pred_uncalibrated,
    pred_Z_calibrated = Z_pred_calibrated,
    pred_Z_obs_only = Z_pred_obs_only,
    blocks = blocks,
    sensor = sensor,
    round_digits = round_digits
  )

  # ------------------------------------------------------------
  # 4. Optional plots
  # ------------------------------------------------------------
  plots <- NULL
  if (isTRUE(make_plots)) {
    plots <- plot_all_blocks_grid_density(
      gd_list,
      free_scales = free_scales,
      base_size = 13
    )
    for (p in plots) print(p)
  }

  # ------------------------------------------------------------
  # 5. Grid weights table for global metrics
  # ------------------------------------------------------------
  weights_tbl <- NULL
  if (!is.null(X_test$config$grid) && !is.null(X_test$config$weights)) {
    x_names_any <- gd_list[[blocks[1]]]$x_names
    weights_tbl <- .make_grid_weights(
      grid    = X_test$config$grid,
      weights = X_test$config$weights,
      x_names = x_names_any
    )
  }

  # ------------------------------------------------------------
  # 6. Local / global metrics by block
  # ------------------------------------------------------------
  metrics_per_block <- lapply(blocks, function(b) {
    gd <- gd_list[[b]]
    df_long_std <- .rename_types_for_sensor(gd$long, sensor)

    local <- .compute_local_metrics(
      df_long_std,
      gd$wide,
      gd$x_names
    )

    global <- if (!is.null(weights_tbl)) {
      .compute_global_metrics(local, weights_tbl, gd$x_names)
    } else {
      NULL
    }

    list(local = local, global = global)
  })
  names(metrics_per_block) <- blocks

  # ------------------------------------------------------------
  # 7. Overall global summary
  # ------------------------------------------------------------
  metrics_global_overall <- NULL
  if (!is.null(weights_tbl)) {
    metrics_global_overall <- dplyr::bind_rows(
      lapply(names(metrics_per_block), function(b) {
        if (is.null(metrics_per_block[[b]]$global)) return(NULL)
        dplyr::mutate(metrics_per_block[[b]]$global, Block = b, .before = 1)
      })
    )
  }

  # ------------------------------------------------------------
  # 8. Return bundle
  # ------------------------------------------------------------
  invisible(list(
    preds = list(
      uncalibrated = Z_pred_uncalibrated,
      calibrated   = Z_pred_calibrated,
      obs_only     = Z_pred_obs_only
    ),
    data    = gd_list,
    plots   = plots,
    metrics = list(
      per_block = metrics_per_block,
      global_overall = metrics_global_overall
    ),
    meta = pred_core$meta
  ))
}
#' Predict layer 1 latent variables without calibration
#'
#' @param X_new Test input split object. Expected to contain X_new$config$grid
#'   and X_new$config$replicates.
#' @param fit_Z Fitted layer 1 model object, typically fit1$model.
#' @param config Configuration list with scenario / experiment structure.
#'
#' @return Named list of latent predictions by block.
#' @export
predict_layer1_uncalibrated <- function(X_new, fit_Z, config) {

  # ------------------------------------------------------------
  # 0. basic validation
  # ------------------------------------------------------------
  if (is.null(X_new)) {
    stop("`X_new` must be provided.")
  }
  if (is.null(fit_Z)) {
    stop("`fit_Z` must be provided.")
  }
  if (is.null(config)) {
    stop("`config` must be provided.")
  }

  if (is.null(config$scenario$latent$variables)) {
    stop("`config$scenario$latent$variables` is missing.")
  }
  if (is.null(config$scenario$input$distributions)) {
    stop("`config$scenario$input$distributions` is missing.")
  }
  if (is.null(X_new$config$grid)) {
    stop("`X_new$config$grid` is missing.")
  }
  if (is.null(X_new$config$replicates)) {
    stop("`X_new$config$replicates` is missing.")
  }

  blocks <- names(config$scenario$latent$variables)
  grid_df <- X_new$config$grid
  reps <- X_new$config$replicates
  dist_types <- sapply(config$scenario$input$distributions, function(x) x$type)

  if (is.null(blocks) || length(blocks) == 0) {
    stop("Could not determine latent block names from config.")
  }

  # ------------------------------------------------------------
  # 1. helper: safely resolve one block fit
  # ------------------------------------------------------------
  resolve_block_fit <- function(fit_Z, block_name) {

    # case 1: fit_Z is already a named block list
    if (!is.null(fit_Z[[block_name]])) {
      return(fit_Z[[block_name]])
    }

    # case 2: nested under $model
    if (!is.null(fit_Z$model) && !is.null(fit_Z$model[[block_name]])) {
      return(fit_Z$model[[block_name]])
    }

    # case 3: nested under $fit_best
    if (!is.null(fit_Z$fit_best) && !is.null(fit_Z$fit_best[[block_name]])) {
      return(fit_Z$fit_best[[block_name]])
    }

    # case 4: nested under $fits
    if (!is.null(fit_Z$fits) && !is.null(fit_Z$fits[[block_name]])) {
      return(fit_Z$fits[[block_name]])
    }

    cat("Available top-level names in fit_Z:\n")
    print(names(fit_Z))

    stop(sprintf("No fitted model found for block '%s'.", block_name))
  }

  # ------------------------------------------------------------
  # 2. helper: resolve degree
  # ------------------------------------------------------------
  resolve_degree <- function(block_fit, block_name) {
    if (!is.null(block_fit$best_degree)) return(as.integer(block_fit$best_degree))
    if (!is.null(block_fit$degree)) return(as.integer(block_fit$degree))
    if (!is.null(block_fit$meta$best_degree)) return(as.integer(block_fit$meta$best_degree))
    if (!is.null(block_fit$meta$degree)) return(as.integer(block_fit$meta$degree))

    stop(sprintf("Degree not found for block '%s'.", block_name))
  }

  # ------------------------------------------------------------
  # 3. helper: resolve coefficient mean
  # ------------------------------------------------------------
  resolve_beta_mean <- function(block_fit, block_name) {

    if (!is.null(block_fit$mu_beta)) {
      beta <- block_fit$mu_beta

      if (is.matrix(beta)) {
        return(as.numeric(beta[, 1]))
      }
      return(as.numeric(beta))
    }

    if (!is.null(block_fit$beta_post)) {
      return(as.numeric(block_fit$beta_post))
    }

    if (!is.null(block_fit$beta_hat)) {
      return(as.numeric(block_fit$beta_hat))
    }

    if (!is.null(block_fit$coef)) {
      return(as.numeric(block_fit$coef))
    }

    if (!is.null(block_fit$coefficients)) {
      return(as.numeric(block_fit$coefficients))
    }

    stop(sprintf("Coefficient mean not found for block '%s'.", block_name))
  }

  # ------------------------------------------------------------
  # 4. predict each block on grid, then replicate
  # ------------------------------------------------------------
  out <- vector("list", length(blocks))

  for (i in seq_along(blocks)) {
    b <- blocks[i]

    block_fit <- resolve_block_fit(fit_Z, b)
    degree <- resolve_degree(block_fit, b)
    beta_mean <- resolve_beta_mean(block_fit, b)

    Psi <- construct_design_matrix(
      X = as.matrix(grid_df),
      degree = degree,
      dist_types = dist_types,
      mode = "pce"
    )

    if (ncol(Psi) != length(beta_mean)) {
      cat("Block:", b, "\n")
      cat("degree:", degree, "\n")
      cat("ncol(Psi):", ncol(Psi), "\n")
      cat("length(beta_mean):", length(beta_mean), "\n")

      stop(sprintf(
        "Design matrix / coefficient mismatch for block '%s'.",
        b
      ))
    }

    mu_grid <- as.vector(Psi %*% beta_mean)

    # each grid point repeated by test replicates
    out[[i]] <- rep(mu_grid, each = reps)
  }

  names(out) <- blocks
  return(out)
}


#' Predict layer 1 latent variables with calibration using observed Z_theta
#'
#' @param X_new Test input split object. Expected to contain X_new$config$grid
#'   and X_new$config$replicates.
#' @param Z_theta_new Test latent object with observed sensor values by block.
#' @param fit_Z Fitted layer 1 model object, typically fit1$model.
#' @param config Configuration list with scenario / experiment structure.
#'
#' @return Named list of calibrated latent predictions by block.
#' @export
predict_layer1_calibrated <- function(X_new, Z_theta_new, fit_Z, config) {

  # ------------------------------------------------------------
  # 0. basic validation
  # ------------------------------------------------------------
  if (is.null(X_new)) stop("`X_new` must be provided.")
  if (is.null(Z_theta_new)) stop("`Z_theta_new` must be provided.")
  if (is.null(fit_Z)) stop("`fit_Z` must be provided.")
  if (is.null(config)) stop("`config` must be provided.")

  if (is.null(config$scenario$latent$variables)) {
    stop("`config$scenario$latent$variables` is missing.")
  }
  if (is.null(config$scenario$input$distributions)) {
    stop("`config$scenario$input$distributions` is missing.")
  }
  if (is.null(config$scenario$fidelity$shape) || is.null(config$scenario$fidelity$rate)) {
    stop("`config$scenario$fidelity$shape/rate` is missing.")
  }
  if (is.null(config$experiment$data_split$test$sensors)) {
    stop("`config$experiment$data_split$test$sensors` is missing.")
  }
  if (is.null(X_new$config$grid)) {
    stop("`X_new$config$grid` is missing.")
  }
  if (is.null(X_new$config$replicates)) {
    stop("`X_new$config$replicates` is missing.")
  }

  # ------------------------------------------------------------
  # 1. config extraction
  # ------------------------------------------------------------
  basis_mode <- "pce"
  dist_types <- sapply(config$scenario$input$distributions, function(x) x$type)
  blocks <- names(config$scenario$latent$variables)

  a_theta <- config$scenario$fidelity$shape
  b_theta <- config$scenario$fidelity$rate

  sensor <- config$experiment$data_split$test$sensors[[1]]
  replicates <- config$experiment$data_split$test$replicates

  grid_df <- X_new$config$grid
  n_grid <- nrow(grid_df)

  # ------------------------------------------------------------
  # 2. helper: safely resolve one block fit
  # ------------------------------------------------------------
  resolve_block_fit <- function(fit_Z, block_name) {

    if (!is.null(fit_Z[[block_name]])) {
      return(fit_Z[[block_name]])
    }

    if (!is.null(fit_Z$model) && !is.null(fit_Z$model[[block_name]])) {
      return(fit_Z$model[[block_name]])
    }

    if (!is.null(fit_Z$fit_best) && !is.null(fit_Z$fit_best[[block_name]])) {
      return(fit_Z$fit_best[[block_name]])
    }

    cat("Available top-level names in fit_Z:\n")
    print(names(fit_Z))
    stop(sprintf("No fitted model found for block '%s'.", block_name))
  }

  # ------------------------------------------------------------
  # 3. main loop
  # ------------------------------------------------------------
  result_list <- vector("list", length(blocks))

  for (k in seq_along(blocks)) {
    j <- blocks[k]

    # ----------------------------------------------------------
    # fitted block
    # ----------------------------------------------------------
    fit_j <- resolve_block_fit(fit_Z, j)

    degree <- if (!is.null(fit_j$best_degree)) {
      fit_j$best_degree
    } else if (!is.null(fit_j$degree)) {
      fit_j$degree
    } else {
      stop(sprintf("Degree not found for block '%s'.", j))
    }

    mu_beta <- if (!is.null(fit_j$mu_beta)) {
      if (is.matrix(fit_j$mu_beta)) as.numeric(fit_j$mu_beta[, 1]) else as.numeric(fit_j$mu_beta)
    } else if (!is.null(fit_j$beta_post)) {
      as.numeric(fit_j$beta_post)
    } else {
      stop(sprintf("mu_beta / beta_post not found for block '%s'.", j))
    }

    Sigma_beta <- fit_j$sigma_beta
    if (is.null(Sigma_beta)) {
      stop(sprintf("sigma_beta not found for block '%s'.", j))
    }

    # ----------------------------------------------------------
    # observed sensor latent on test set
    # ----------------------------------------------------------
    z_block <- Z_theta_new[[j]]
    if (is.null(z_block)) {
      stop(sprintf("Z_theta_new[['%s']] not found.", j))
    }

    z_theta <- NULL
    if (!is.null(z_block$observed) && !is.null(z_block$observed[[sensor]])) {
      z_theta <- z_block$observed[[sensor]]
    } else if (!is.null(z_block[[sensor]])) {
      z_theta <- z_block[[sensor]]
    } else if (!is.null(z_block$obs) && !is.null(z_block$obs[[sensor]])) {
      z_theta <- z_block$obs[[sensor]]
    }

    if (is.null(z_theta)) {
      cat("Available names for block", j, ":\n")
      print(names(z_block))
      if (!is.null(z_block$observed)) {
        cat("Observed names:\n")
        print(names(z_block$observed))
      }
      stop(sprintf(
        "Could not extract observed sensor '%s' for block '%s'.",
        sensor, j
      ))
    }

    z_theta <- as.numeric(z_theta)

    # ----------------------------------------------------------
    # fidelity prior / noise info
    # ----------------------------------------------------------
    a_theta_j <- a_theta[[sensor]]
    b_theta_j <- b_theta[[sensor]]

    if (is.null(a_theta_j) || is.null(b_theta_j)) {
      stop(sprintf("Fidelity shape/rate not found for sensor '%s'.", sensor))
    }

    # mean noise variance from Gamma(shape, rate) prior on precision
    noise_var <- b_theta_j / (a_theta_j - 1)

    # ----------------------------------------------------------
    # design matrix on quadrature grid
    # ----------------------------------------------------------
    Psi_grid <- construct_design_matrix(
      X = as.matrix(grid_df),
      degree = degree,
      dist_types = dist_types,
      mode = basis_mode
    )

    if (ncol(Psi_grid) != length(mu_beta)) {
      cat("Block:", j, "\n")
      cat("degree:", degree, "\n")
      cat("ncol(Psi_grid):", ncol(Psi_grid), "\n")
      cat("length(mu_beta):", length(mu_beta), "\n")
      stop(sprintf("Design matrix / coefficient mismatch for block '%s'.", j))
    }

    # ----------------------------------------------------------
    # prior predictive summary at each grid point
    # ----------------------------------------------------------
    mu_pred_i <- as.vector(Psi_grid %*% mu_beta)
    sigma2_model <- rowSums((Psi_grid %*% Sigma_beta) * Psi_grid)

    tau_Z <- NULL
    if (!is.null(fit_j$tau) && !is.null(fit_j$tau[[sensor]])) {
      tau_Z <- fit_j$tau[[sensor]]
    } else if (!is.null(fit_j$tau[[sensor]])) {
      tau_Z <- fit_j$tau[[sensor]]
    }

    sigma2_eps <- if (!is.null(tau_Z)) 1 / tau_Z else noise_var
    sigma2_pred <- sigma2_model + sigma2_eps

    # ----------------------------------------------------------
    # calibration by grid point
    # ----------------------------------------------------------
    Z_cal <- numeric(n_grid * replicates)

    expected_n <- n_grid * replicates
    if (length(z_theta) != expected_n) {
      stop(sprintf(
        "For block '%s': observed z_theta length = %d but expected %d (= n_grid * replicates).",
        j, length(z_theta), expected_n
      ))
    }

    for (i in seq_len(n_grid)) {
      idx_start <- (i - 1) * replicates + 1
      idx_end   <- i * replicates

      z_i_vec <- z_theta[idx_start:idx_end]
      n_i <- length(z_i_vec)
      zbar_i <- mean(z_i_vec)

      prec_post <- 1 / sigma2_pred[i] + n_i / noise_var
      sigma2_post <- 1 / prec_post
      mu_post <- sigma2_post * (
        mu_pred_i[i] / sigma2_pred[i] + n_i * zbar_i / noise_var
      )

      # replicate-level calibrated draws
      Z_cal[idx_start:idx_end] <- rnorm(
        n = n_i,
        mean = mu_post,
        sd = sqrt(sigma2_post)
      )
    }

    result_list[[k]] <- Z_cal
  }

  names(result_list) <- blocks
  return(result_list)
}

#' Predict layer 1 latent variables using observed Z_theta only
#'
#' @param X_new Test input split object. Expected to contain X_new$config$grid
#'   and X_new$config$replicates.
#' @param Z_theta_new Test latent object with observed sensor values by block.
#' @param fit_Z Fitted layer 1 model object, typically fit1$model.
#' @param config Configuration list with scenario / experiment structure.
#'
#' @return Named list of obs-only latent predictions by block.
#' @export
predict_layer1_obs_only <- function(X_new, Z_theta_new, fit_Z, config) {

  # ------------------------------------------------------------
  # 0. basic validation
  # ------------------------------------------------------------
  if (is.null(X_new)) stop("`X_new` must be provided.")
  if (is.null(Z_theta_new)) stop("`Z_theta_new` must be provided.")
  if (is.null(fit_Z)) stop("`fit_Z` must be provided.")
  if (is.null(config)) stop("`config` must be provided.")

  if (is.null(config$scenario$latent$variables)) {
    stop("`config$scenario$latent$variables` is missing.")
  }
  if (is.null(config$scenario$fidelity$shape) || is.null(config$scenario$fidelity$rate)) {
    stop("`config$scenario$fidelity$shape/rate` is missing.")
  }
  if (is.null(config$experiment$data_split$test$sensors)) {
    stop("`config$experiment$data_split$test$sensors` is missing.")
  }
  if (is.null(X_new$config$grid)) {
    stop("`X_new$config$grid` is missing.")
  }
  if (is.null(X_new$config$replicates)) {
    stop("`X_new$config$replicates` is missing.")
  }

  # ------------------------------------------------------------
  # 1. config / meta
  # ------------------------------------------------------------
  blocks <- names(config$scenario$latent$variables)
  replicates <- config$experiment$data_split$test$replicates
  sensor <- config$experiment$data_split$test$sensors[[1]]

  a_theta <- config$scenario$fidelity$shape
  b_theta <- config$scenario$fidelity$rate

  a_sensor <- a_theta[[sensor]]
  b_sensor <- b_theta[[sensor]]

  if (is.null(a_sensor) || is.null(b_sensor)) {
    stop(sprintf("Fidelity shape/rate not found for sensor '%s'.", sensor))
  }

  noise_var <- b_sensor / (a_sensor - 1)

  grid_df <- X_new$config$grid
  n_grid <- nrow(grid_df)

  # ------------------------------------------------------------
  # 2. helper: safely resolve one block fit
  # ------------------------------------------------------------
  resolve_block_fit <- function(fit_Z, block_name) {

    if (!is.null(fit_Z[[block_name]])) {
      return(fit_Z[[block_name]])
    }

    if (!is.null(fit_Z$model) && !is.null(fit_Z$model[[block_name]])) {
      return(fit_Z$model[[block_name]])
    }

    if (!is.null(fit_Z$fit_best) && !is.null(fit_Z$fit_best[[block_name]])) {
      return(fit_Z$fit_best[[block_name]])
    }

    cat("Available top-level names in fit_Z:\n")
    print(names(fit_Z))
    stop(sprintf("No fitted model found for block '%s'.", block_name))
  }

  # ------------------------------------------------------------
  # 3. helper: resolve observed sensor values
  # ------------------------------------------------------------
  resolve_z_theta <- function(z_block, sensor, block_name) {

    if (!is.null(z_block$observed) && !is.null(z_block$observed[[sensor]])) {
      return(as.numeric(z_block$observed[[sensor]]))
    }

    if (!is.null(z_block[[sensor]])) {
      return(as.numeric(z_block[[sensor]]))
    }

    if (!is.null(z_block$obs) && !is.null(z_block$obs[[sensor]])) {
      return(as.numeric(z_block$obs[[sensor]]))
    }

    cat("Available names for Z block", block_name, ":\n")
    print(names(z_block))
    if (!is.null(z_block$observed)) {
      cat("Observed names:\n")
      print(names(z_block$observed))
    }

    stop(sprintf(
      "Could not extract observed sensor '%s' for block '%s'.",
      sensor, block_name
    ))
  }

  # ------------------------------------------------------------
  # 4. main loop
  # ------------------------------------------------------------
  result_list <- vector("list", length(blocks))

  for (k in seq_along(blocks)) {
    j <- blocks[k]

    fit_j <- resolve_block_fit(fit_Z, j)

    # observation noise from fitted model if available
    tau_j <- NULL
    if (!is.null(fit_j$tau) && !is.null(fit_j$tau[[sensor]])) {
      tau_j <- fit_j$tau[[sensor]]
    }

    sigma2_eps <- if (!is.null(tau_j)) 1 / tau_j else 0

    # ----------------------------------------------------------
    # prior p(Z | train) approximation
    # ----------------------------------------------------------
    if (!is.null(fit_j$mu_Z) && !is.null(fit_j$sigma_Z_diag)) {
      mu0 <- mean(as.numeric(fit_j$mu_Z))
      s0  <- mean(as.numeric(fit_j$sigma_Z_diag)) + sigma2_eps
    } else {
      # fallback: intercept-level approximation
      mu_beta <- if (!is.null(fit_j$mu_beta)) {
        if (is.matrix(fit_j$mu_beta)) as.numeric(fit_j$mu_beta[, 1]) else as.numeric(fit_j$mu_beta)
      } else {
        stop(sprintf("mu_Z / sigma_Z_diag / mu_beta not found for block '%s'.", j))
      }

      Sigma_beta <- fit_j$sigma_beta
      if (is.null(Sigma_beta)) {
        stop(sprintf("sigma_beta not found for block '%s'.", j))
      }

      mu0 <- mu_beta[1]
      s0  <- Sigma_beta[1, 1] + sigma2_eps
    }

    if (!is.finite(s0) || s0 <= 0) {
      s0 <- 1e-8
    }

    # ----------------------------------------------------------
    # observed latent on test set
    # ----------------------------------------------------------
    z_block <- Z_theta_new[[j]]
    if (is.null(z_block)) {
      stop(sprintf("Z_theta_new[['%s']] not found.", j))
    }

    z_theta <- resolve_z_theta(z_block, sensor, j)

    expected_n <- n_grid * replicates
    if (length(z_theta) != expected_n) {
      stop(sprintf(
        "For block '%s': observed z_theta length = %d but expected %d (= n_grid * replicates).",
        j, length(z_theta), expected_n
      ))
    }

    # ----------------------------------------------------------
    # obs-only posterior by grid point
    # ----------------------------------------------------------
    Z_obs_only <- numeric(expected_n)

    for (i in seq_len(n_grid)) {
      idx_start <- (i - 1) * replicates + 1
      idx_end   <- i * replicates

      z_i_vec <- z_theta[idx_start:idx_end]
      r_i <- length(z_i_vec)
      zbar_i <- mean(z_i_vec)

      prec_post <- 1 / s0 + r_i / noise_var
      sigma2_post <- 1 / prec_post
      mu_post <- sigma2_post * (mu0 / s0 + r_i * zbar_i / noise_var)

      Z_obs_only[idx_start:idx_end] <- rnorm(
        n = r_i,
        mean = mu_post,
        sd = sqrt(sigma2_post)
      )
    }

    result_list[[k]] <- Z_obs_only
  }

  names(result_list) <- blocks
  return(result_list)
}

compute_latent_posterior_summary <- function(object, latent_name, split = "test") {

  if (!inherits(object, "latentUQ")) {
    stop("`object` must be a latentUQ object.")
  }

  X_df <- extract_split_data(object$data$X[[split]])
  fit_block <- object$model$layer1[[latent_name]]

  if (is.null(fit_block$mu_beta) ||
      is.null(fit_block$sigma_beta) ||
      is.null(fit_block$best_degree)) {
    stop(sprintf(
      "Model components missing for latent '%s'.",
      latent_name
    ))
  }

  input_cfg <- object$config$scenario$input$distributions
  dist_types <- sapply(input_cfg, function(x) x$type)

  Psi <- build_pce_basis_matrix(
    X = X_df,
    degree = fit_block$best_degree,
    dist_types = dist_types,
    mode = "pce"
  )

  beta_mean <- fit_block$mu_beta[, 1]
  beta_cov  <- fit_block$sigma_beta

  mu <- as.numeric(Psi %*% beta_mean)
  var_diag <- rowSums((Psi %*% beta_cov) * Psi)
  var_diag <- pmax(var_diag, 0)
  sd <- sqrt(var_diag)

  out <- as.data.frame(X_df)
  out$value <- mu
  out$sd <- sd
  out$lower <- mu - 2 * sd
  out$upper <- mu + 2 * sd
  out$layer <- "latent"

  if (!is.null(object$data$Z[[split]][[latent_name]]$true)) {
    out$true <- as.numeric(object$data$Z[[split]][[latent_name]]$true)
  }

  out
}

