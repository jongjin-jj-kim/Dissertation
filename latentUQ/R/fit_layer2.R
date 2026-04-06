#' Fit output model for a latentUQ object
#'
#' This function is a user-facing wrapper that fits the output layer
#' using information stored in a latentUQ object.
#'
#' @param obj A latentUQ object.
#' @param ... Additional arguments passed to the internal fitting routine.
#'
#' @return The updated latentUQ object with fitted output model stored.
#' @export
#' Fit output model for a latentUQ object
#'
#' @param obj A latentUQ object.
#' @param split Data split used for fitting. Default is "train".
#' @param ... Additional arguments passed to fit_layer2().
#'
#' @return Updated latentUQ object.
#' @export
fit_output <- function(obj, split = "train", ...) {

  if (!inherits(obj, "latentUQ")) {
    stop("`obj` must be a latentUQ object.")
  }

  if (is.null(obj$data$W[[split]])) {
    stop(sprintf("`obj$data$W[['%s']]` not found.", split))
  }

  if (is.null(obj$model$layer1)) {
    stop("`obj$model$layer1` not found. Run `fit_latent()` first.")
  }

  fit_out <- fit_layer2(
    W = obj$data$W[[split]],
    Z = obj$model$layer1,
    config = obj$config,
    ...
  )

  if (is.null(obj$fit)) {
    obj$fit <- list()
  }

  obj$fit$output <- list(
    model = fit_out,
    split = split,
    method = "layer2"
  )

  return(obj)
}


#' Fit layer 2 model: Z -> W
#'
#' @param W Training output data. Numeric vector, matrix/data.frame with 1 column,
#'   or split object containing `$data`.
#' @param Z Fitted layer 1 model object. Expected to be block-wise list where
#'   each block contains at least `mu_Z`, `sigma_Z_diag`, and `best_degree`.
#' @param config Configuration list.
#'
#' @return A list with:
#' \itemize{
#'   \item model: posterior samples and summaries for layer 2
#'   \item train: fitted values on the training set
#'   \item latent_ref: latent values used for final fitted mean
#'   \item ppc: posterior predictive check summary (optional)
#'   \item metrics: simple training metrics
#'   \item meta: fitting metadata
#'   \item runtime: runtime summary
#' }
fit_layer2 <- function(W, Z, config) {

  `%||%` <- function(a, b) if (!is.null(a)) a else b

  # -------------------------------------------------------
  # [한글 주석]
  # config 읽기
  # -------------------------------------------------------
  layer2_config <- config$model$layer2

  iter     <- layer2_config$iterations      %||% 4000
  burn_in  <- layer2_config$burnin          %||% 1000
  thin     <- layer2_config$thin            %||% 5
  degree   <- layer2_config$max_degree      %||% 2
  mode     <- layer2_config$mode            %||% "poly"

  update_Z <- layer2_config$update_Z        %||% FALSE
  gamma_prior <- layer2_config$gamma_prior  %||% "gaussian"   # "gaussian" | "laplace"
  step_Z   <- layer2_config$step_Z          %||% 0.1
  laplace_lambda <- layer2_config$laplace_lambda %||% 1.0

  beta0       <- layer2_config$beta0        %||% NULL
  Sigma0_diag <- layer2_config$Sigma0_diag  %||% 100
  a0          <- layer2_config$a0           %||% 1e-2
  b0          <- layer2_config$b0           %||% 1e-2

  report_every <- layer2_config$report_every %||% 200
  do_ppc <- layer2_config$do_ppc %||% TRUE
  ppc_draws <- layer2_config$ppc_draws %||% 1000

  t0 <- Sys.time()

  # -------------------------------------------------------
  # [한글 주석]
  # W 정리
  # 숫자 벡터로 강제
  # -------------------------------------------------------
  W_vec <- extract_output_truth(W)

  if (is.data.frame(W_vec) || is.matrix(W_vec)) {
    if (ncol(as.data.frame(W_vec)) != 1) {
      stop("`W` must have exactly one column for layer 2.")
    }
    W_vec <- as.numeric(as.data.frame(W_vec)[, 1])
  } else {
    W_vec <- as.numeric(W_vec)
  }

  n <- length(W_vec)

  # -------------------------------------------------------
  # [한글 주석]
  # Layer 1 결과에서 mu_Z, sigma_Z 추출
  # fit_Z는 block별 list를 가정
  # -------------------------------------------------------
  if (!is.list(Z) || is.null(names(Z))) {
    stop("`Z` must be a named list of latent blocks.")
  }

  blocks <- names(Z)
  d <- length(blocks)

  mu_Z <- do.call(
    cbind,
    lapply(blocks, function(z) {
      if (is.null(Z[[z]]$mu_Z)) {
        stop(sprintf("`Z[[%s]]$mu_Z` is missing.", z))
      }
      as.vector(Z[[z]]$mu_Z)
    })
  )
  colnames(mu_Z) <- blocks

  sigma_Z <- do.call(
    cbind,
    lapply(blocks, function(z) {
      if (is.null(Z[[z]]$sigma_Z_diag)) {
        stop(sprintf("`Z[[%s]]$sigma_Z_diag` is missing.", z))
      }
      as.vector(Z[[z]]$sigma_Z_diag)
    })
  )
  colnames(sigma_Z) <- blocks

  # 안정성 보정
  sigma_Z <- pmax(sigma_Z, 1e-8)

  if (nrow(mu_Z) != n) {
    stop("Number of rows in `mu_Z` must match length of `W`.")
  }

  # -------------------------------------------------------
  # [한글 주석]
  # 초기값
  # -------------------------------------------------------
  Z_samples <- array(NA_real_, dim = c(iter + 1, n, d))
  Z_samples[1, , ] <- mu_Z

  Phi_init <- build_pce_basis_matrix(mu_Z, degree = degree, mode = mode)
  p_gamma <- ncol(Phi_init)

  if (is.null(beta0)) {
    beta0 <- rep(0, p_gamma)
  } else if (length(beta0) == 1) {
    beta0 <- rep(beta0, p_gamma)
  } else if (length(beta0) != p_gamma) {
    stop("Length of `beta0` must be 1 or match the number of gamma coefficients.")
  }

  if (length(Sigma0_diag) == 1) {
    Sigma0_diag <- rep(Sigma0_diag, p_gamma)
  } else if (length(Sigma0_diag) != p_gamma) {
    stop("Length of `Sigma0_diag` must be 1 or match the number of gamma coefficients.")
  }

  Sigma0_inv <- diag(1 / Sigma0_diag, p_gamma)

  gamma_curr <- rep(0, p_gamma)
  tau_W_curr <- 1 / max(var(W_vec), 1e-8)

  # -------------------------------------------------------
  # [한글 주석]
  # 저장공간
  # -------------------------------------------------------
  keep_idx <- seq(from = burn_in + 1, to = iter, by = thin)
  n_keep <- length(keep_idx)

  gamma_keep <- matrix(NA_real_, nrow = n_keep, ncol = p_gamma)
  tauW_keep  <- numeric(n_keep)
  Z_keep     <- array(NA_real_, dim = c(n_keep, n, d))

  acc_Z <- 0L
  acc_gamma <- 0L
  save_counter <- 0L

  pb <- txtProgressBar(min = 0, max = iter, style = 3)

  # -------------------------------------------------------
  # [한글 주석]
  # MCMC
  # -------------------------------------------------------
  for (it in seq_len(iter)) {

    # 현재 latent에서 design matrix 구성
    Z_curr_mat <- Z_samples[it, , ]
    Phi <- build_pce_basis_matrix(Z_curr_mat, degree = degree, mode = mode)

    # ---------------------------------------------------
    # Step 1: update gamma
    # ---------------------------------------------------
    if (gamma_prior == "gaussian") {

      Prec_post <- tau_W_curr * crossprod(Phi) + Sigma0_inv
      Cov_post  <- solve(Prec_post)
      Mean_post <- Cov_post %*% (tau_W_curr * crossprod(Phi, W_vec) + Sigma0_inv %*% beta0)

      gamma_curr <- as.numeric(MASS::mvrnorm(1, mu = as.vector(Mean_post), Sigma = Cov_post))

    } else if (gamma_prior == "laplace") {

      gamma_prop <- as.numeric(MASS::mvrnorm(1, mu = gamma_curr, Sigma = diag(0.05, p_gamma)))

      log_r <- log_post_gamma(
        gamma = gamma_prop,
        Phi = Phi,
        W = W_vec,
        tau_W = tau_W_curr,
        lambda = laplace_lambda,
        prior = "laplace"
      ) - log_post_gamma(
        gamma = gamma_curr,
        Phi = Phi,
        W = W_vec,
        tau_W = tau_W_curr,
        lambda = laplace_lambda,
        prior = "laplace"
      )

      if (log(runif(1)) < log_r) {
        gamma_curr <- gamma_prop
        acc_gamma <- acc_gamma + 1L
      }

    } else {
      stop("Unsupported `gamma_prior`. Use 'gaussian' or 'laplace'.")
    }

    # ---------------------------------------------------
    # Step 2: update tau_W
    # ---------------------------------------------------
    mu_W <- as.numeric(Phi %*% gamma_curr)
    resids <- W_vec - mu_W

    tau_W_curr <- rgamma(
      1,
      shape = a0 + n / 2,
      rate  = b0 + 0.5 * sum(resids^2)
    )

    # ---------------------------------------------------
    # Step 3: update Z (optional)
    # ---------------------------------------------------
    if (update_Z) {

      Z_next <- Z_curr_mat

      for (t in seq_len(n)) {
        z_curr <- Z_next[t, ]

        Sigma_prop <- step_Z * diag(sigma_Z[t, ], nrow = d)
        z_prop <- as.numeric(MASS::mvrnorm(1, mu = z_curr, Sigma = Sigma_prop))

        Prec_t <- diag(1 / sigma_Z[t, ], nrow = d)

        lp_cur <- log_post_Z(
          z = z_curr,
          gamma = gamma_curr,
          tau_W = tau_W_curr,
          w = W_vec[t],
          mu_z = mu_Z[t, ],
          Prec_z = Prec_t,
          degree = degree,
          mode = mode
        )

        lp_prp <- log_post_Z(
          z = z_prop,
          gamma = gamma_curr,
          tau_W = tau_W_curr,
          w = W_vec[t],
          mu_z = mu_Z[t, ],
          Prec_z = Prec_t,
          degree = degree,
          mode = mode
        )

        if (log(runif(1)) < (lp_prp - lp_cur)) {
          Z_next[t, ] <- z_prop
          acc_Z <- acc_Z + 1L
        }
      }

      Z_samples[it + 1, , ] <- Z_next

    } else {
      Z_samples[it + 1, , ] <- Z_curr_mat
    }

    # ---------------------------------------------------
    # thinning 저장
    # ---------------------------------------------------
    if (it %in% keep_idx) {
      save_counter <- save_counter + 1L
      gamma_keep[save_counter, ] <- gamma_curr
      tauW_keep[save_counter] <- tau_W_curr
      Z_keep[save_counter, , ] <- Z_samples[it + 1, , ]
    }

    setTxtProgressBar(pb, it)

    if (it %% report_every == 0) {
      elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      eta <- elapsed / it * (iter - it)
      cat(sprintf("\n[Iter %d/%d] elapsed=%.1fs  ETA=%.1fs\n", it, iter, elapsed, eta))
    }
  }

  close(pb)

  # -------------------------------------------------------
  # [한글 주석]
  # posterior summary
  # -------------------------------------------------------
  gamma_post  <- colMeans(gamma_keep, na.rm = TRUE)
  Z_post      <- apply(Z_keep, c(2, 3), mean, na.rm = TRUE)
  sigmaW_post <- mean(1 / tauW_keep, na.rm = TRUE)

  colnames(Z_post) <- blocks

  # -------------------------------------------------------
  # [한글 주석]
  # 최종 fitted value 계산
  # update_Z = FALSE이면 layer1 mean latent를 기준으로,
  # TRUE이면 posterior updated latent를 기준으로 fitted mean 계산
  # -------------------------------------------------------
  Z_ref <- if (update_Z) Z_post else mu_Z
  Phi_post <- build_pce_basis_matrix(Z_ref, degree = degree, mode = mode)
  W_hat_train <- as.numeric(Phi_post %*% gamma_post)

  # -------------------------------------------------------
  # [한글 주석]
  # 간단한 train metric
  # -------------------------------------------------------
  metric_train <- tryCatch(
    compute_metrics(W_vec, W_hat_train),
    error = function(e) NULL
  )

  # -------------------------------------------------------
  # [한글 주석]
  # posterior predictive check
  # -------------------------------------------------------
  ppc_res <- NULL
  if (isTRUE(do_ppc)) {
    ppc_res <- tryCatch(
      ppc_W_train(
        fit = list(
          gamma_samples = gamma_keep,
          tauW_samples = tauW_keep
        ),
        W = W_vec,
        Z_ref = as.matrix(Z_ref),
        degree = degree,
        mode = mode,
        n_draw = ppc_draws,
        make_plots = FALSE
      ),
      error = function(e) NULL
    )
  }

  # -------------------------------------------------------
  # [한글 주석]
  # runtime
  # -------------------------------------------------------
  t1 <- Sys.time()
  runtime <- list(
    start = t0,
    end = t1,
    elapsed_sec = as.numeric(difftime(t1, t0, units = "secs")),
    sec_per_iter = as.numeric(difftime(t1, t0, units = "secs")) / iter
  )

  # -------------------------------------------------------
  # [한글 주석]
  # fit.latentUQ에서 쓰기 좋은 구조로 반환
  # -------------------------------------------------------
  out <- list(
    model = list(
      gamma_samples = gamma_keep,
      tauW_samples  = tauW_keep,
      Z_samples     = Z_keep,
      gamma_post    = gamma_post,
      Z_post        = Z_post,
      sigmaW_post   = sigmaW_post
    ),
    train = W_hat_train,
    latent_ref = Z_ref,
    ppc = ppc_res,
    metrics = metric_train,
    accept_rate = list(
      Z = if (update_Z) acc_Z / (iter * n) else NA_real_,
      gamma = if (gamma_prior == "laplace") acc_gamma / iter else NA_real_
    ),
    meta = list(
      iter = iter,
      burn_in = burn_in,
      thin = thin,
      degree = degree,
      mode = mode,
      gamma_prior = gamma_prior,
      update_Z = update_Z,
      blocks = blocks
    ),
    runtime = runtime
  )

  return(out)
}