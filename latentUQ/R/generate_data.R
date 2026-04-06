#' Run full data generation pipeline
#'
#' @param config A combined config list.
#' @return A list containing X, Z, and W data objects.
#' @export
generate_latentUQ <- function(config, seed = NULL) {
  
  if (!is.null(seed)) {
    set.seed(seed)
  }

  # 1. 입력 변수 생성 (X)
  X <- generate_input(config)

  # 2. latent 변수 생성 (Z = f(X))
  Z <- generate_latent(X, config)

  # 3. 출력 변수 생성 (W = g(Z))
  W <- generate_output(Z, config)

  # 결과 반환
  data <- list(
    X = X,
    Z = Z,
    W = W
  )

  latentUQ_obj <- list(
    data = list(
      X = X,
      Z = Z,
      W = W
    ),
    config = config,
    model = NULL,
    prediction = NULL
  )

  class(latentUQ_obj) <- "latentUQ"

  return(latentUQ_obj)
}

#' Generate train and test input data
#'
#' @param config Combined scenario and experiment config.
#' @return A list containing train and test input objects.
#' @export
generate_input <- function(config) {

  input_config <- config$scenario$input
  train_cfg <- config$experiment$data_split$train
  test_cfg  <- config$experiment$data_split$test

  # 1. Train input
  train_X <- sample_input_matrix(
    n = train_cfg$sample_size,
    method = train_cfg$sampling,
    input_config = input_config,
    grid_size = train_cfg$grid_size,
    replicates = train_cfg$replicates,
    quad_kind = train_cfg$quad_kind
  )

  # 2. Test input
  test_X <- sample_input_matrix(
    n = test_cfg$sample_size,
    method = test_cfg$sampling,
    input_config = input_config,
    grid_size = test_cfg$grid_size,
    replicates = test_cfg$replicates,
    quad_kind = test_cfg$quad_kind
  )

  list(
    train = train_X,
    test  = test_X
  )
}


#' Sample an input matrix
#'
#' @param n Number of samples for random sampling.
#' @param method Sampling method: "random" or "quadrature".
#' @param input_config A list of input variable specifications.
#' @param grid_size Optional vector of grid sizes for quadrature sampling.
#' @param replicates Number of replicates for each quadrature point.
#' @param quad_kind Type of quadrature rule.
#'
#' @return A list containing sampled data and sampling metadata.
#' @export
sample_input_matrix <- function(n = NULL,
                                method,
                                input_config,
                                grid_size = NULL,
                                replicates = NULL,
                                quad_kind = "default") {

  dim_x <- length(input_config)

  dist_list <- input_config$distributions

  if (method == "random") {

    X <- matrix(NA_real_, nrow = n, ncol = dim_x)

    X <- sapply(dist_list, function(dist_info) {
      sample_distribution(n = n, dist_info = dist_info)
    })

    X <- as.matrix(X)

    colnames(X) <- names(dist_list)

    return(list(
      data = X,
      method = method,
      config = list(
        sample_size = n,
        grid = NULL,
        weights = NULL,
        replicates = NULL
      )
    ))
  }

  if (method == "quadrature") {

    if (is.null(grid_size)) {
      stop("grid_size must be provided for quadrature sampling.")
    }

    if (length(grid_size) != dim_x) {
      stop("grid_size must have the same length as input dimension.")
    }

    if (is.null(replicates)) {
      replicates <- 1
    }

    quad_list <- Map(function(dist_info, g) {
      sample_distribution(
        dist_info = dist_info,
        method = "quadrature",
        grid_size = g,
        kind = quad_kind
      )
    }, dist_list, grid_size)

    grid_list <- lapply(quad_list, function(q) q$points)
    weight_list <- lapply(quad_list, function(q) q$weights / sum(q$weights))

    grid <- expand.grid(grid_list)
    colnames(grid) <- names(dist_list)

    weight_df <- expand.grid(weight_list)
    joint_weights <- apply(weight_df, 1, prod)

    X <- grid[rep(seq_len(nrow(grid)), each = replicates), , drop = FALSE]
    weights <- joint_weights[rep(seq_len(length(joint_weights)), each = replicates)]

    X <- as.data.frame(X)
    rownames(X) <- NULL

    return(list(
      data = as.matrix(X),
      method = method,
      config = list(
        sample_size = nrow(X),
        grid = grid,
        weights = weights,
        replicates = replicates
      )
    ))
  }

  stop("Unsupported sampling method.")

}


#' Sample from a distribution
#'
#' @param dist_info A list describing the distribution.
#' @param method Sampling method: "random" or "quadrature".
#' @param n Number of random samples.
#' @param grid_size Number of quadrature points.
#' @param kind Type of quadrature rule.
#'
#' @return For random sampling, a numeric vector.
#'   For quadrature sampling, a list with points and weights.
#' @export
sample_distribution <- function(dist_info,
                                method = c("random", "quadrature"),
                                n = NULL,
                                grid_size = NULL,
                                kind = NULL) {

  method <- match.arg(method)
  dist_type <- dist_info$type

  if (method == "random") {

    if (dist_type == "normal") {
      return(rnorm(
        n = n,
        mean = dist_info$mean,
        sd = dist_info$sd
      ))
    }

    if (dist_type == "uniform") {
      return(runif(
        n = n,
        min = dist_info$min,
        max = dist_info$max
      ))
    }

    stop("Unsupported distribution type: ", dist_type)
  }

  if (method == "quadrature") {

    if (dist_type == "normal") {
      return(sample_normal_quadrature(
        n = grid_size,
        mean = dist_info$mean,
        sd = dist_info$sd,
        kind = "hermite"
      ))
    }

    if (dist_type == "uniform") {
      return(sample_uniform_quadrature(
        n = grid_size,
        min = dist_info$min,
        max = dist_info$max,
        kind = "legendre"
      ))
    }

    stop("Unsupported distribution type: ", dist_type)
  }
}

generate_latent <- function(X, config) {
  
  # Read latent configuration
  latent_config <- config$scenario$latent$variables
  fidelity_config <- config$scenario$fidelity
  
  # Initialize output
  latent_list <- list()
  
  # Loop over each dataset split (e.g., train, test)
  for (set_name in names(X)) {
    
    X_data <- X[[set_name]]$data
    n <- nrow(X_data)
    
    latent_list[[set_name]] <- list()
    
    # Sensors used in this split
    sensors <- config$experiment$data_split[[set_name]]$sensors
    
    # Loop over each latent variable
    for (latent_name in names(latent_config)) {
      
      latent <- latent_config[[latent_name]]
      f_name <- latent$func
      
      # Retrieve function object
      if (!exists(f_name, mode = "function")) {
        stop(sprintf("Latent function '%s' does not exist.", f_name))
      }
      f_obj <- get(f_name, mode = "function")
      
      # Merge default args with user-specified args
      default_args <- attr(f_obj, "args_default")
      if (is.null(default_args)) default_args <- list()
      
      user_args <- latent$args
      if (is.null(user_args)) user_args <- list()
      
      f_args <- modifyList(default_args, user_args)
      
      # Step 1: deterministic latent
      Z_mean <- do.call(f_obj, list(X = X_data, args = f_args))      

      # Step 2: optional process noise
      process_noise <- latent$process_noise
      Z_latent <- Z_mean + generate_process_noise(n, process_noise)
      
      # Step 3: sensor-specific observed latent values
      sensor_obs <- generate_sensor_observations(
        Z_latent = Z_latent,
        sensors = sensors,
        fidelity_config = fidelity_config
      )

      # Store results
      latent_list[[set_name]][[latent_name]] <- list(
        mean     = Z_mean,
        latent   = Z_latent,
        observed = sensor_obs
      )
    }
  }
  
  return(latent_list)
}


#' Generate output W from latent variables Z
#'
#' @param latent_Z A nested list of latent variables for each dataset split.
#' @param config A combined config list with scenario and experiment settings.
#' @return A list containing true and observed outputs for each split.
#' @export
generate_output <- function(latent_Z, config) {

  # --------------------------------------------------
  # [한글 주석]
  # scenario 설정에서 output 관련 정의를 읽는다.
  # --------------------------------------------------
  output_cfg <- config$scenario$output

  # --------------------------------------------------
  # [한글 주석]
  # output function과 추가 인자를 helper로 준비한다.
  # --------------------------------------------------
  output_info <- prepare_output_function(output_cfg)
  g_func <- output_info$g_func
  g_args <- output_info$g_args

  # --------------------------------------------------
  # [한글 주석]
  # 각 split(train/test 등)에 대해 output 생성
  # lapply를 사용해서 split 단위 처리를 함수형으로 정리한다.
  # --------------------------------------------------
  output_list <- lapply(names(latent_Z), function(set_name) {

    # true latent matrix 구성
    Z_mat <- extract_true_latent_matrix(
      latent_split = latent_Z[[set_name]]
    )

    # clean output 생성
    W_true <- evaluate_output_function(
      Z_mat  = Z_mat,
      g_func = g_func,
      g_args = g_args
    )

    # observed output 생성
    W_obs <- add_output_noise(
      W_true    = W_true,
      noise_cfg = output_cfg$noise
    )

    list(
      true = W_true,
      obs  = W_obs
    )
  })

  names(output_list) <- names(latent_Z)

  return(output_list)
}

# #' Generate random points from a supported distribution
# #'
# #' @param n Number of samples.
# #' @param dist_info A list describing the distribution (type + parameters).
# #' @return A numeric vector of generated points.
# #' @export
# generate_random_points <- function(n, dist_info) {

#   # [한글 주석]
#   # dist_info에서 분포 타입을 읽는다.
#   # 예:
#   # list(type = "normal", mean = 0, sd = 1)
#   # list(type = "uniform", min = -1, max = 1)

#   dist_type <- dist_info$type

#   if (dist_type == "uniform") {

#     return(runif(
#       n = n,
#       min = dist_info$min,
#       max = dist_info$max
#     ))

#   } else if (dist_type == "normal") {

#     return(rnorm(
#       n = n,
#       mean = dist_info$mean,
#       sd = dist_info$sd
#     ))

#   } else {
#     stop("Unsupported distribution type: ", dist_type)
#   }
# }

# #' Generate five sigma-style quadrature points and weights
# #'
# #' @param dist Distribution name.
# #' @param param1 First parameter.
# #' @param param2 Second parameter.
# #' @return A list with points and weights.
# #' @export
# sigma5_points_weights <- function(dist, param1, param2) {

#   # [한글 주석]
#   # 5개 대표점(-2,-1,0,1,2 sigma)을 기반으로
#   # quadrature 비슷한 deterministic point set 생성
#   k <- c(-2, -1, 0, 1, 2)
#   p_mid <- pnorm(k + 0.5) - pnorm(k - 0.5)
#   p <- pnorm(k)

#   if (dist == "normal") {
#     mu <- param1
#     sd <- param2
#     pts <- mu + k * sd
#     wts <- p_mid / sum(p_mid)
#   } else if (dist == "uniform") {
#     qfun <- function(pp) qunif(pp, min = param1, max = param2)
#     pts <- qfun(p)
#     wts <- p_mid / sum(p_mid)
#   } else {
#     stop("sigma5: unsupported distribution.")
#   }

#   list(points = pts, weights = wts, k = k, probs = p)
# }


# #' Generate quadrature points and weights
# #'
# #' @param n Number of quadrature points.
# #' @param dist Distribution name.
# #' @param param1 First parameter.
# #' @param param2 Second parameter.
# #' @param kind Quadrature type.
# #' @return A list with points and weights.
# #' @export
# generate_quadrature_points <- function(n, dist, param1, param2,
#                                        kind = c("default", "sigma5")) {

#   # [한글 주석]
#   # quadrature point 생성 함수
#   # kind = "sigma5"이면 5-point deterministic approximation 사용
#   # kind = "default"이면 statmod 기반 quadrature 사용
#   kind <- match.arg(kind)

#   if (kind == "sigma5") {
#     if (n != 5) {
#       warning("sigma5 kind uses 5 points; ignoring n and using 5.")
#     }
#     return(sigma5_points_weights(dist, param1, param2))
#   }

#   if (!requireNamespace("statmod", quietly = TRUE)) {
#     stop("Package 'statmod' is required for default quadrature.")
#   }

#   if (dist == "uniform") {
#     rule <- statmod::gauss.quad(n, kind = "legendre")
#     x <- 0.5 * (rule$nodes + 1) * (param2 - param1) + param1
#     w <- 0.5 * (param2 - param1) * rule$weights
#   } else if (dist == "normal") {
#     rule <- statmod::gauss.quad(n, kind = "hermite")
#     x <- sqrt(2) * param2 * rule$nodes + param1
#     w <- rule$weights / sqrt(pi)
#   } else {
#     stop("Unsupported distribution for quadrature.")
#   }

#   list(points = x, weights = w)
# }

# #' Sample an input matrix
# #'
# #' @param n Number of samples to generate.
# #' @param method Sampling method. Supported values are `"random"` and `"quadrature"`.
# #' @param input_config A list containing input variable specifications.
# #' @param grid_size Optional vector of grid sizes for quadrature sampling.
# #' @param quad_kind Type of quadrature rule to use.
# #' @return A numeric matrix containing sampled input values.
# #' @export
# sample_input_matrix <- function(n, method, input_config, grid_size = NULL,
#                                 quad_kind = "default") {

#   # [한글 주석]
#   # input_config에 정의된 각 입력변수에 대해
#   # sampling method에 따라 input matrix X를 생성한다.
#   # random이면 확률표본, quadrature이면 deterministic point를 생성한다.

#   dim_x <- length(input_config)
#   X <- matrix(NA_real_, nrow = n, ncol = dim_x)

#   for (j in seq_len(dim_x)) {
#     var <- input_config[[j]]

    


#     if (method == "quadrature") {
#       quad <- generate_quadrature_points(
#         n = grid_size[j],
#         dist = var$dist,
#         param1 = var$param1,
#         param2 = var$param2,
#         kind = quad_kind
#       )
#       X[, j] <- quad$points

#     } else if (method == "random") {
#       X[, j] <- generate_random_points(
#         n = grid_size,
#         dist_info = var$distribution
#         )

#     } else {
#       stop("Unsupported sampling method.")
#     }
#   }

#   colnames(X) <- vapply(input_config, function(x) x$name, character(1))
#   return(X)
# }


# #' Generate output W from latent variables Z
# #'
# #' @param latent_Z A nested list of latent variables for each dataset split.
# #' @param config A combined config list with scenario and experiment settings.
# #' @return A list containing true and observed outputs for each split.
# #' @export
# generate_output <- function(latent_Z, config) {

#   # --------------------------------------------------
#   # [한글 주석]
#   # scenario 설정에서 output 관련 정의를 읽는다.
#   # output function g, noise 설정 등을 여기서 가져온다.
#   # --------------------------------------------------
#   output_cfg <- config$scenario$output

#   # --------------------------------------------------
#   # [한글 주석]
#   # output function 이름을 읽어서 실제 함수 객체로 가져온다.
#   # 예: output_cfg$func = "g"
#   # --------------------------------------------------
#   g_func <- get(output_cfg$func, mode = "function")

#   # --------------------------------------------------
#   # [한글 주석]
#   # output function에 추가 인자가 있다면 읽어온다.
#   # 없으면 빈 리스트로 처리한다.
#   # --------------------------------------------------
#   g_args <- output_cfg$args
#   if (is.null(g_args)) g_args <- list()

#   # --------------------------------------------------
#   # [한글 주석]
#   # interaction term이 list 형태로 들어올 경우
#   # matrix로 변환해서 g() 안에서 쓰기 쉽게 만든다.
#   # --------------------------------------------------
#   if (!is.null(g_args$interaction) && is.list(g_args$interaction)) {
#     g_args$interaction <- do.call(rbind, lapply(g_args$interaction, unlist))
#   }

#   # --------------------------------------------------
#   # [한글 주석]
#   # latent 변수 이름을 만든다.
#   # 예: Z1, Z2, Z3, Z4
#   # --------------------------------------------------
#   latent_dim <- config$scenario$latent$dimension
#   Z_names <- paste0("Z", seq_len(latent_dim))

#   # --------------------------------------------------
#   # [한글 주석]
#   # train/test 결과를 저장할 리스트 초기화
#   # --------------------------------------------------
#   output_list <- list()

#   # --------------------------------------------------
#   # [한글 주석]
#   # train/test 각각에 대해 output 생성
#   # --------------------------------------------------
#   for (set_name in names(latent_Z)) {

#     # --------------------------------------------------
#     # [한글 주석]
#     # 해당 split의 true latent 값을 행렬로 묶는다.
#     # 각 열이 하나의 latent variable에 해당한다.
#     # --------------------------------------------------
#     Z_mat <- do.call(
#       cbind,
#       lapply(Z_names, function(zname) latent_Z[[set_name]][[zname]]$true)
#     )
#     colnames(Z_mat) <- Z_names

#     # --------------------------------------------------
#     # [한글 주석]
#     # clean output 생성
#     # g()가 추가 인자를 받는 구조라면 do.call() 사용
#     # --------------------------------------------------
#     if (length(g_args) == 0) {
#       W_true <- g_func(Z_mat)
#     } else {
#       W_true <- do.call(g_func, c(list(z = Z_mat), g_args))
#     }

#     # --------------------------------------------------
#     # [한글 주석]
#     # output noise 추가
#     # 현재는 normal noise 또는 no noise를 지원
#     # --------------------------------------------------
#     noise_cfg <- output_cfg$noise

#     if (noise_cfg$type == "none") {
#       W_obs <- W_true

#     } else if (noise_cfg$type == "normal") {
#       W_obs <- W_true + rnorm(
#         n = length(W_true),
#         mean = noise_cfg$param1,
#         sd = noise_cfg$param2
#       )

#     } else {
#       stop("Unsupported output noise type: ", noise_cfg$type)
#     }

#     # --------------------------------------------------
#     # [한글 주석]
#     # true output과 observed output을 함께 저장
#     # 나중에 metric 계산과 calibration 확인에 유리하다.
#     # --------------------------------------------------
#     output_list[[set_name]] <- list(
#       true = W_true,
#       obs  = W_obs
#     )
#   }

#   return(output_list)
# }

