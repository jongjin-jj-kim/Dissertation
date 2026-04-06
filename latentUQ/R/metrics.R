summarize_latent_test_nodes <- function(object, latent_name, split = "test", level = 2) {

  if (!inherits(object, "latentUQ")) {
    stop("`object` must be a latentUQ object.")
  }

  if (is.null(object$data$X[[split]])) {
    stop(sprintf("Split '%s' not found in object$data$X.", split))
  }

  if (is.null(object$model$layer1[[latent_name]])) {
    stop(sprintf("Latent model '%s' not found in object$model$layer1.", latent_name))
  }

  # -------------------------------------------------------
  # Extract input data for the requested split
  # -------------------------------------------------------
  X_df <- extract_split_data(object$data$X[[split]])

  x_names <- colnames(X_df)
  if (is.null(x_names)) {
    x_names <- paste0("X", seq_len(ncol(X_df)))
    colnames(X_df) <- x_names
  }

  # -------------------------------------------------------
  # Extract fitted latent block
  # -------------------------------------------------------
  fit_block <- object$model$layer1[[latent_name]]

  if (is.null(fit_block$mu_beta)) {
    stop(sprintf("`mu_beta` not found for latent '%s'.", latent_name))
  }

  if (is.null(fit_block$sigma_beta)) {
    stop(sprintf("`sigma_beta` not found for latent '%s'.", latent_name))
  }

  if (is.null(fit_block$best_degree)) {
    stop(sprintf("`best_degree` not found for latent '%s'.", latent_name))
  }

  # -------------------------------------------------------
  # Read input distribution types from config
  # -------------------------------------------------------
  input_cfg <- object$config$scenario$input$distributions

  if (is.null(input_cfg)) {
    stop("`object$config$scenario$input$distributions` is missing.")
  }

  dist_types <- sapply(input_cfg, function(x) x$type)

  # -------------------------------------------------------
  # Build test basis matrix
  # -------------------------------------------------------
  Psi <- build_pce_basis_matrix(
    X = X_df,
    degree = fit_block$best_degree,
    dist_types = dist_types,
    mode = "pce"
  )

  # -------------------------------------------------------
  # Compute posterior mean and SD for the requested split
  # -------------------------------------------------------
  beta_mean <- fit_block$mu_beta[, 1]
  beta_cov  <- fit_block$sigma_beta

  mu <- as.numeric(Psi %*% beta_mean)
  var_diag <- rowSums((Psi %*% beta_cov) * Psi)
  var_diag <- pmax(var_diag, 0)

  sd <- sqrt(var_diag)

  # -------------------------------------------------------
  # Assemble summary table
  # -------------------------------------------------------
  out <- X_df
  out$mu <- mu
  out$sd <- sd
  out$lower <- out$mu - level * out$sd
  out$upper <- out$mu + level * out$sd

  # Optional true latent values
  if (!is.null(object$data$Z[[split]][[latent_name]]$true)) {
    out$true <- as.numeric(object$data$Z[[split]][[latent_name]]$true)
    out$error <- out$mu - out$true
    out$abs_error <- abs(out$error)
    out$covered <- with(out, true >= lower & true <= upper)
  }

  out$node_id <- seq_len(nrow(out))

  out <- out[, c("node_id", x_names, setdiff(names(out), c("node_id", x_names)))]
  rownames(out) <- NULL

  return(out)
}