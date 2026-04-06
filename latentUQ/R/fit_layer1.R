# =======================================================
# Wrapper: fit latent layer from a latentUQ object
# =======================================================
fit_latent <- function(object) {

  # -------------------------------------------------------
  # Validate input object
  # -------------------------------------------------------
  if (!inherits(object, "latentUQ")) {
    stop("Input must be a latentUQ object.")
  }

  # -------------------------------------------------------
  # Extract training data and configuration
  # -------------------------------------------------------
  X <- object$data$X$train
  Z <- object$data$Z$train
  config <- object$config

  # -------------------------------------------------------
  # Fit Layer 1 latent model
  # -------------------------------------------------------
  fit <- fit_layer1_core(X, Z, config)

  # -------------------------------------------------------
  # Store model and fitting results
  # -------------------------------------------------------
  if (is.null(object$model)) object$model <- list()
  if (is.null(object$fit)) object$fit <- list()

  object$model$layer1 <- fit$model
  object$fit$layer1 <- fit

  return(object)
}

fit_layer1_core <- function(X, Z, config) {

  # Module 1: Validate inputs and prepare data
  prepared <- prepare_layer1_data(X, Z, config)

  # Module 2: Parse configuration
  parsed <- parse_layer1_config(prepared$config, prepared$X_data)

  # Module 3: Fit block-wise Bayesian PCE models
  fit_results <- fit_blockwise_pce_models(
    X_data = prepared$X_data,
    Z = prepared$Z,
    config = prepared$config,
    dist_types = parsed$dist_types,
    max_degree = parsed$max_degree
  )

  # Module 4: Summarize BIC scores
  bic_df <- summarize_bic_scores(
    bic_score = fit_results$bic_score,
    blocks = fit_results$blocks,
    max_degree = parsed$max_degree
  )

  # Module 5: Summarize posterior results
  posterior_results <- summarize_layer1_posteriors(
    X_data = prepared$X_data,
    Z = prepared$Z,
    fit_list = fit_results$fit_list,
    best_degree_list = fit_results$best_degree_list,
    dist_types = parsed$dist_types
  )

  # Module 6: Assemble output
  output <- assemble_layer1_output(
    model = posterior_results$model,
    train = posterior_results$train,
    bic_scores = bic_df,
    metrics = posterior_results$metrics,
    config = prepared$config,
    method = parsed$method
  )

  return(output)
}


prepare_layer1_data <- function(X, Z, config) {

  # -------------------------------------------------------
  # Extract input data
  # If X is a split object, extract its $data field
  # -------------------------------------------------------
  X_data <- extract_split_data(X)

  # -------------------------------------------------------
  # Validate latent block structure
  # Z must be a named list of latent blocks
  # -------------------------------------------------------
  if (!is.list(Z) || is.null(names(Z))) {
    stop("`Z` must be a named list of latent blocks.")
  }

  # -------------------------------------------------------
  # Validate configuration structure
  # -------------------------------------------------------
  if (is.null(config$experiment$layer1)) {
    stop("`config$experiment$layer1` is missing.")
  }

  if (is.null(config$scenario$input$distributions)) {
    stop("`config$scenario$input$distributions` is missing.")
  }

  return(list(
    X_data = X_data,
    Z = Z,
    config = config
  ))
}


parse_layer1_config <- function(config, X_data) {

  `%||%` <- function(a, b) if (!is.null(a)) a else b

  layer1_cfg <- config$experiment$layer1
  input_cfg  <- config$scenario$input$distributions

  # -------------------------------------------------------
  # Read model specification
  # -------------------------------------------------------
  method <- layer1_cfg$model %||% layer1_cfg$method
  max_degree <- layer1_cfg$max_degree %||% layer1_cfg$degree

  if (is.null(method)) {
    stop("`config$experiment$layer1$model` is missing.")
  }

  if (is.null(max_degree)) {
    stop("`config$experiment$layer1$max_degree` is missing.")
  }

  max_degree <- as.integer(max_degree)

  if (length(max_degree) != 1 || is.na(max_degree) || max_degree < 1) {
    stop("`max_degree` must be a single positive integer.")
  }

  if (method != "pce") {
    stop(sprintf(
      "Currently fit_layer1_core() only supports layer1 model = 'pce'. Got: %s",
      method
    ))
  }

  # -------------------------------------------------------
  # Read input distribution types
  # -------------------------------------------------------
  dist_types <- sapply(input_cfg, function(x) x$type)

  if (ncol(X_data) != length(dist_types)) {
    warning(sprintf(
      "Input dimension mismatch: ncol(X_data) = %d, length(dist_types) = %d",
      ncol(X_data), length(dist_types)
    ))
  }

  return(list(
    method = method,
    max_degree = max_degree,
    dist_types = dist_types
  ))
}

fit_blockwise_pce_models <- function(X_data, Z, config, dist_types, max_degree) {

  blocks <- names(Z)

  fit_list <- list()
  bic_score <- list()
  best_degree_list <- list()

  for (b in blocks) {

    if (is.null(Z[[b]]$observed)) {
      stop(sprintf("`Z[[%s]]$observed` is missing.", b))
    }

    Z_obs_block <- Z[[b]]$observed
    fit_list[[b]] <- list()
    bic_score[[b]] <- vector("list", max_degree)

    best_bic <- Inf
    best_deg <- NULL

    for (deg in seq_len(max_degree)) {

      # ---------------------------------------------------
      # Build basis matrix for the current degree
      # ---------------------------------------------------
      Psi <- build_pce_basis_matrix(
        X = X_data,
        degree = deg,
        dist_types = dist_types,
        mode = "pce"
      )

      # ---------------------------------------------------
      # Fit Bayesian PCE model for the current latent block
      # ---------------------------------------------------
      fit <- fit_bayesian_pce_map(
        Psi = Psi,
        Z_obs_list = Z_obs_block,
        config = config
      )

      fit_list[[b]][[deg]] <- fit

      # ---------------------------------------------------
      # Compute BIC for model selection
      # ---------------------------------------------------
      bic <- compute_multifidelity_bic(
        fit = fit,
        Z_obs = Z_obs_block,
        Psi = Psi
      )

      bic_score[[b]][[deg]] <- bic

      if (bic < best_bic) {
        best_bic <- bic
        best_deg <- deg
      }
    }

    best_degree_list[[b]] <- list(
      best_degree = best_deg,
      min_bic = best_bic
    )
  }

  return(list(
    fit_list = fit_list,
    bic_score = bic_score,
    best_degree_list = best_degree_list,
    blocks = blocks
  ))
}


summarize_bic_scores <- function(bic_score, blocks, max_degree) {

  bic_mat <- matrix(
    NA_real_,
    nrow = max_degree,
    ncol = length(blocks)
  )

  colnames(bic_mat) <- blocks

  for (j in seq_along(blocks)) {
    block <- blocks[j]
    bic_vals <- sapply(bic_score[[block]], as.numeric)
    bic_mat[seq_along(bic_vals), j] <- bic_vals
  }

  bic_df <- data.frame(
    degree = seq_len(max_degree),
    bic_mat,
    row.names = NULL
  )

  return(bic_df)
}

summarize_layer1_posteriors <- function(X_data, Z, fit_list, best_degree_list, dist_types) {

  blocks <- names(Z)

  fit_list_best <- list()
  train_hat_list <- list()
  metric_results <- data.frame()

  for (b in blocks) {

    best_deg <- best_degree_list[[b]]$best_degree
    fit_best_block <- fit_list[[b]][[best_deg]]

    # ---------------------------------------------------
    # Rebuild the basis matrix using the selected degree
    # ---------------------------------------------------
    Psi <- build_pce_basis_matrix(
      X = X_data,
      degree = best_deg,
      dist_types = dist_types,
      mode = "pce"
    )

    # ---------------------------------------------------
    # Compute posterior mean and marginal variance
    # ---------------------------------------------------
    beta_mean <- fit_best_block$mu_beta[, 1]
    beta_cov  <- fit_best_block$sigma_beta

    mu_Z <- as.vector(Psi %*% beta_mean)
    sigma_Z_diag <- rowSums((Psi %*% beta_cov) * Psi)
    sigma_Z_diag <- pmax(sigma_Z_diag, 1e-8)

    # ---------------------------------------------------
    # Store the selected model object
    # ---------------------------------------------------
    fit_best_block$best_degree <- best_deg
    fit_best_block$mu_Z <- mu_Z
    fit_best_block$sigma_Z_diag <- sigma_Z_diag

    fit_list_best[[b]] <- fit_best_block
    train_hat_list[[b]] <- mu_Z

    # ---------------------------------------------------
    # Compute metrics when true latent values are available
    # ---------------------------------------------------
    if (!is.null(Z[[b]]$latent)) {

      metric_block <- list()

      if (!is.null(Z[[b]]$observed$L)) {
        metric_block$L <- evaluate_all_metrics(
          truth = Z[[b]]$latent,
          pred = Z[[b]]$observed$L
        )
      }

      if (!is.null(Z[[b]]$observed$M)) {
        metric_block$M <- evaluate_all_metrics(
          truth = Z[[b]]$latent,
          pred = Z[[b]]$observed$M
        )
      }

      if (!is.null(Z[[b]]$observed$H)) {
        metric_block$H <- evaluate_all_metrics(
          truth = Z[[b]]$latent,
          pred = Z[[b]]$observed$H
        )
      }

      metric_block$pred <- evaluate_all_metrics(
        truth = Z[[b]]$latent,
        pred = mu_Z
      )

      for (type in names(metric_block)) {
        row <- data.frame(
          Z = b,
          Type = type,
          RMSE = metric_block[[type]]$RMSE,
          KL_kde = metric_block[[type]]$KL_kde,
          KD = metric_block[[type]]$KD,
          row.names = NULL
        )
        metric_results <- rbind(metric_results, row)
      }
    }
  }

  train_hat_df <- as.data.frame(train_hat_list)
  colnames(train_hat_df) <- blocks

  return(list(
    model = fit_list_best,
    train = train_hat_df,
    metrics = metric_results
  ))
}

assemble_layer1_output <- function(model, train, bic_scores, metrics, config, method) {

  return(list(
    model = model,
    train = train,
    bic_scores = bic_scores,
    metrics = metrics,
    config = config,
    method = method
  ))
}

build_pce_basis_matrix <- function(X, degree = 3, dist_types = NULL, mode = "pce") {

  library(orthopolynom)

  if (!mode %in% c("pce", "poly")) {
    stop("`mode` must be either 'pce' or 'poly'.")
  }

  degree <- as.integer(degree)
  if (length(degree) != 1 || is.na(degree) || degree < 0) {
    stop("`degree` must be a single non-negative integer.")
  }

  if (!is.matrix(X)) X <- as.matrix(X)
  n <- nrow(X)
  d <- ncol(X)

  if (is.null(dist_types)) {
    dist_types <- rep("normal", d)
  }
  if (length(dist_types) != d) {
    stop("Length of dist_types must match number of input dimensions")
  }

  multi_index <- generate_multiindex_set(d, degree)
  num_terms <- length(multi_index)
  design_matrix <- matrix(0, nrow = n, ncol = num_terms)
  col_names <- character(num_terms)

  if (mode == "pce") {
    poly_list <- vector("list", d)

    for (j in seq_len(d)) {
      if (dist_types[j] == "normal") {
        poly_list[[j]] <- hermite.h.polynomials(degree, normalized = TRUE)
      } else if (dist_types[j] == "uniform") {
        poly_list[[j]] <- legendre.polynomials(degree, normalized = TRUE)
      } else {
        stop(paste("Unsupported distribution:", dist_types[j]))
      }
    }

    for (i in seq_along(multi_index)) {
      powers <- multi_index[[i]]
      term <- rep(1, n)

      for (j in seq_len(d)) {
        pj <- powers[j]
        term <- term * as.function(poly_list[[j]][[pj + 1]])(X[, j])
      }

      design_matrix[, i] <- term
      col_names[i] <- paste0("P", paste(powers, collapse = ""))
    }

  } else if (mode == "poly") {

    var_names <- colnames(X)
    if (is.null(var_names)) {
      var_names <- paste0("Z", seq_len(d))
    }

    for (i in seq_along(multi_index)) {
      powers <- multi_index[[i]]
      term <- rep(1, n)

      for (j in seq_len(d)) {
        term <- term * X[, j]^powers[j]
      }

      design_matrix[, i] <- term

      if (sum(powers) == 0) {
        col_names[i] <- "1"
      } else {
        name_parts <- character()

        for (j in seq_len(d)) {
          if (powers[j] == 0) next
          if (powers[j] == 1) {
            name_parts <- c(name_parts, var_names[j])
          } else {
            name_parts <- c(name_parts, paste0(var_names[j], "^", powers[j]))
          }
        }

        col_names[i] <- paste(name_parts, collapse = ":")
      }
    }
  }

  colnames(design_matrix) <- col_names
  return(design_matrix)
}

generate_multiindex_set <- function(d, p) {

  if (d == 1) {
    return(lapply(0:p, function(x) c(x)))
  }

  index_list <- list()

  for (total_degree in 0:p) {
    index_list_td <- as.matrix(expand.grid(rep(list(0:total_degree), d)))
    index_list_td <- index_list_td[rowSums(index_list_td) == total_degree, , drop = FALSE]

    for (i in seq_len(nrow(index_list_td))) {
      index_list[[length(index_list) + 1]] <- as.numeric(index_list_td[i, ])
    }
  }

  return(index_list)
}

fit_bayesian_pce_map <- function(Psi, Z_obs_list, config, max_iter = 50, tol = 1e-6) {

  n <- nrow(Psi)
  p <- ncol(Psi)
  fidelity_levels <- names(Z_obs_list)

  prior_a <- config$scenario$fidelity$shape
  prior_b <- config$scenario$fidelity$rate

  # -------------------------------------------------------
  # Initialize regression coefficients and noise precision
  # -------------------------------------------------------
  Z_sum <- Reduce(`+`, Z_obs_list)
  beta <- solve(t(Psi) %*% Psi + 1e-6 * diag(p)) %*% t(Psi) %*% Z_sum / length(Z_obs_list)

  tau <- setNames(rep(1, length(fidelity_levels)), fidelity_levels)
  beta_old <- beta

  for (i in seq_len(max_iter)) {

    # -----------------------------------------------------
    # Update fidelity-specific precision parameters
    # -----------------------------------------------------
    for (theta in fidelity_levels) {
      res <- Z_obs_list[[theta]] - Psi %*% beta
      tau[theta] <- (n / 2 + prior_a[[theta]] - 1) /
        (prior_b[[theta]] + 0.5 * sum(res^2))
    }

    # -----------------------------------------------------
    # Update regression coefficients
    # -----------------------------------------------------
    weighted_Z <- Reduce(`+`, lapply(fidelity_levels, function(theta) {
      tau[theta] * Z_obs_list[[theta]]
    }))

    total_tau <- sum(tau)

    beta <- solve(
      t(Psi) %*% Psi + 1e-6 * diag(p),
      t(Psi) %*% weighted_Z / total_tau
    )

    # -----------------------------------------------------
    # Check convergence
    # -----------------------------------------------------
    if (sqrt(sum((beta - beta_old)^2)) < tol) break
    beta_old <- beta
  }

  sigma <- solve(t(Psi) %*% Psi + 1e-6 * diag(p)) / sum(tau)

  return(list(
    mu_beta = beta,
    sigma_beta = sigma,
    tau = tau,
    converged = i < max_iter
  ))
}

compute_multifidelity_bic <- function(fit, Z_obs, Psi) {

  log_likelihood <- 0
  total_n <- 0

  for (fid in names(Z_obs)) {
    Z_f <- Z_obs[[fid]]
    tau_f <- fit$tau[[fid]]
    res <- Z_f - Psi %*% fit$mu_beta
    n_f <- length(Z_f)

    log_likelihood <- log_likelihood +
      0.5 * n_f * log(tau_f) -
      0.5 * tau_f * sum(res^2)

    total_n <- total_n + n_f
  }

  k <- length(fit$mu_beta)
  bic <- -2 * log_likelihood + k * log(total_n)

  return(bic)
}