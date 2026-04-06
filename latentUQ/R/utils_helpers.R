#' Null-coalescing operator
#' @param x First value.
#' @param y Fallback value if x is NULL.
#' @export
`%||%` <- function(x, y) {
  if (is.null(x)) y else x
}


#' Sample quadrature points for normal distribution
#'
#' @param n Number of quadrature points
#' @param mean Mean of the normal distribution
#' @param sd Standard deviation
#'
#' @return A list with points and weights
#' @export
sample_normal_quadrature <- function(n, mean = 0, sd = 1, kind = "hermite") {

  # statmod 패키지 필요
  quad <- statmod::gauss.quad(n, kind = kind)

  # 표준 정규 기준 → 실제 mean, sd로 변환
  points <- mean + sqrt(2) * sd * quad$nodes

  # weight scaling (Hermite → Normal)
  weights <- quad$weights / sqrt(pi)

  list(
    points = points,
    weights = weights
  )
}


#' Sample quadrature points for uniform distribution
#'
#' @param n Number of quadrature points
#' @param min Minimum value
#' @param max Maximum value
#'
#' @return A list with points and weights
#' @export
sample_uniform_quadrature <- function(n, min = 0, max = 1, kind = "legendre") {

  quad <- statmod::gauss.quad(n, kind = kind)

  # [-1,1] → [min,max] 변환
  points <- (max - min) / 2 * quad$nodes + (max + min) / 2

  # weight scaling
  weights <- quad$weights / 2

  list(
    points = points,
    weights = weights
  )
}

generate_process_noise <- function(n, noise) {
  
  # 안전장치 (noise 자체가 NULL일 경우)
  if (is.null(noise) || is.null(noise$type)) {
    return(rep(0, n))
  }
  
  if (noise$type == "none") {
    return(rep(0, n))
    
  } else if (noise$type == "normal") {
    return(rnorm(n, 0, noise$param2))
    
  } else if (noise$type == "t") {
    return(rt(n, df = noise$param1) * noise$param2)
    
  } else {
    stop(paste("Unsupported process noise type:", noise$type))
  }
}


get_sensor_noise_params <- function(sensor, fidelity_config) {
  
  # Case 1: fidelity_config[[sensor]]$shape / $rate
  if (!is.null(fidelity_config[[sensor]])) {
    shape <- fidelity_config[[sensor]]$shape
    rate  <- fidelity_config[[sensor]]$rate
    
  # Case 2: fidelity_config$shape[[sensor]] / fidelity_config$rate[[sensor]]
  } else if (!is.null(fidelity_config$shape[[sensor]]) ||
             !is.null(fidelity_config$rate[[sensor]])) {
    shape <- fidelity_config$shape[[sensor]]
    rate  <- fidelity_config$rate[[sensor]]
    
  } else {
    stop(sprintf("Sensor '%s' not found in fidelity_config.", sensor))
  }
  
  shape <- as.numeric(shape)
  rate  <- as.numeric(rate)
  
  if (length(shape) != 1 || length(rate) != 1 || is.na(shape) || is.na(rate)) {
    stop(sprintf(
      "Invalid shape/rate for sensor '%s'. shape = %s, rate = %s",
      sensor,
      paste(shape, collapse = ", "),
      paste(rate, collapse = ", ")
    ))
  }
  
  return(list(shape = shape, rate = rate))
}


generate_sensor_observations <- function(Z_latent, sensors, fidelity_config) {
  
  n <- length(Z_latent)
  
  sensor_obs <- lapply(sensors, function(sensor) {
    params <- get_sensor_noise_params(sensor, fidelity_config)
    
    precision <- rgamma(
      n = n,
      shape = params$shape,
      rate = params$rate
    )
    
    sensor_sd <- 1 / sqrt(precision)
    
    Z_latent + rnorm(
      n = n,
      mean = 0,
      sd = sensor_sd
    )
  })
  
  names(sensor_obs) <- sensors
  return(sensor_obs)
}


#' Prepare output function and its arguments
#'
#' @param output_cfg Output configuration list from scenario
#' @return A list with function object and processed arguments
prepare_output_function <- function(output_cfg) {
  g_func <- get(output_cfg$func, mode = "function")

  g_args <- output_cfg$args
  if (is.null(g_args)) g_args <- list()

  # interaction term이 list로 들어오면 matrix로 변환
  if (!is.null(g_args$interaction) && is.list(g_args$interaction)) {
    g_args$interaction <- do.call(rbind, lapply(g_args$interaction, unlist))
  }

  list(
    g_func = g_func,
    g_args = g_args
  )
}

#' Extract true latent matrix for one dataset split
#'
#' @param latent_split A list of latent variables for one split
#' @param latent_dim Number of latent variables
#' @return A matrix of true latent values
extract_true_latent_matrix <- function(latent_split) {

  Z_names <- grep("^Z[0-9]+$", names(latent_split), value = TRUE)

  if (length(Z_names) == 0) {
    stop("No latent variables (Z1, Z2, ...) found.")
  }

  Z_list <- lapply(Z_names, function(zname) {
    val <- latent_split[[zname]]$latent

    if (is.null(val)) {
      stop(sprintf("Missing $true for latent variable '%s'.", zname))
    }

    return(val)
  })

  Z_mat <- do.call(cbind, Z_list)

  # ⭐ 핵심: vector일 경우 matrix로 강제 변환
  if (is.null(dim(Z_mat))) {
    Z_mat <- matrix(Z_mat, ncol = 1)
  }

  colnames(Z_mat) <- Z_names

  return(Z_mat)
}


#' Evaluate output function on latent matrix
#'
#' @param Z_mat Matrix of latent variables
#' @param g_func Output function
#' @param g_args Additional arguments for output function
#' @return True output vector
evaluate_output_function <- function(Z_mat, g_func, g_args = list()) {
  do.call(g_func, list(Z = Z_mat, args = g_args))
}


#' Add output noise
#'
#' @param W_true True output vector
#' @param noise_cfg Noise configuration
#' @return Observed output vector
add_output_noise <- function(W_true, noise_cfg) {
  if (is.null(noise_cfg$type)) {
    stop("Output noise type is missing.")
  }

  if (noise_cfg$type == "none") {
    return(W_true)
  }

  if (noise_cfg$type == "normal") {
    mean_val <- as.numeric(noise_cfg$param1)
    sd_val   <- as.numeric(noise_cfg$param2)

    if (is.na(mean_val) || is.na(sd_val)) {
      stop("Invalid output noise parameters: param1 and param2 must be numeric.")
    }

    return(W_true + rnorm(
      n = length(W_true),
      mean = mean_val,
      sd = sd_val
    ))
  }

  stop("Unsupported output noise type: ", noise_cfg$type)
}



#' Extract raw data frame from a split object
#'
#' @param x A split object or a data frame / matrix.
#'
#' @return A data frame.
extract_split_data <- function(x) {
  if (is.data.frame(x)) {
    return(x)
  }

  if (is.matrix(x)) {
    return(as.data.frame(x))
  }

  if (is.list(x) && !is.null(x$data)) {
    if (is.data.frame(x$data)) {
      return(x$data)
    }
    if (is.matrix(x$data)) {
      return(as.data.frame(x$data))
    }
  }

  stop("Could not extract split data from `x`.")
}

#' Extract output truth
#'
#' @param w Output object.
#'
#' @return A numeric vector or data frame.
extract_output_truth <- function(w) {

  # 1. numeric vector
  if (is.numeric(w) && is.null(dim(w))) {
    return(w)
  }

  # 2. matrix
  if (is.matrix(w)) {
    if (ncol(w) == 1) {
      return(as.numeric(w[, 1]))
    } else {
      return(as.data.frame(w))
    }
  }

  # 3. data.frame
  if (is.data.frame(w)) {
    if (ncol(w) == 1) {
      return(as.numeric(w[[1]]))
    } else {
      return(w)
    }
  }

  # 4. list with common field names
  if (is.list(w)) {

    if (!is.null(w$data)) {
      if (is.data.frame(w$data)) {
        if (ncol(w$data) == 1) return(as.numeric(w$data[[1]]))
        return(w$data)
      }
      if (is.matrix(w$data)) {
        if (ncol(w$data) == 1) return(as.numeric(w$data[, 1]))
        return(as.data.frame(w$data))
      }
      if (is.numeric(w$data) && is.null(dim(w$data))) {
        return(w$data)
      }
    }

    if (!is.null(w$output)) {
      if (is.data.frame(w$output)) {
        if (ncol(w$output) == 1) return(as.numeric(w$output[[1]]))
        return(w$output)
      }
      if (is.matrix(w$output)) {
        if (ncol(w$output) == 1) return(as.numeric(w$output[, 1]))
        return(as.data.frame(w$output))
      }
      if (is.numeric(w$output) && is.null(dim(w$output))) {
        return(w$output)
      }
    }

    if (!is.null(w$true)) {
      if (is.numeric(w$true) && is.null(dim(w$true))) {
        return(w$true)
      }
      if (is.data.frame(w$true)) {
        if (ncol(w$true) == 1) return(as.numeric(w$true[[1]]))
        return(w$true)
      }
      if (is.matrix(w$true)) {
        if (ncol(w$true) == 1) return(as.numeric(w$true[, 1]))
        return(as.data.frame(w$true))
      }
    }

    if (!is.null(w$obs)) {
      if (is.numeric(w$obs) && is.null(dim(w$obs))) {
        return(w$obs)
      }
      if (is.data.frame(w$obs)) {
        if (ncol(w$obs) == 1) return(as.numeric(w$obs[[1]]))
        return(w$obs)
      }
      if (is.matrix(w$obs)) {
        if (ncol(w$obs) == 1) return(as.numeric(w$obs[, 1]))
        return(as.data.frame(w$obs))
      }
    }

    if (!is.null(w$observed)) {
      if (is.numeric(w$observed) && is.null(dim(w$observed))) {
        return(w$observed)
      }
      if (is.data.frame(w$observed)) {
        if (ncol(w$observed) == 1) return(as.numeric(w$observed[[1]]))
        return(w$observed)
      }
      if (is.matrix(w$observed)) {
        if (ncol(w$observed) == 1) return(as.numeric(w$observed[, 1]))
        return(as.data.frame(w$observed))
      }
    }
  }

  stop("Could not extract output truth from `w`.")
}


#' @export
print.latentUQ_prediction <- function(x, ...) {
  cat("=== latentUQ prediction object ===\n\n")

  cat("Target:", x$meta$target, "\n")
  cat("Split:", x$meta$split, "\n")
  cat("Data origin:", x$meta$data_origin, "\n")

  if (!is.null(x$meta$latent_mode_used)) {
    cat("Latent source used for output:", x$meta$latent_mode_used, "\n")
  }

  cat("\nComponents:\n")
  cat("- Layer 1 predictions:", !is.null(x$predictions$layer1), "\n")
  cat("- Layer 2 predictions:", !is.null(x$predictions$layer2), "\n")

  invisible(x)
}