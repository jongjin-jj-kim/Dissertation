#' Plot method for latentUQ objects
#'
#' @param x A latentUQ object.
#' @param type One of "input", "latent", or "output".
#' @param split One of "train" or "test".
#' @param latent_name Name of latent variable (required for type = "latent").
#' @param compare Which latent layers to compare.
#' @param sensors Sensors to include when compare includes "observed".
#' @param style Plot style. For now, "scatter" and "profile" are supported.
#' @param ... Additional arguments passed to helper functions.
#'
#' @return A ggplot object.
#' @export
plot.latentUQ <- function(x,
                          type = c("input", "latent", "output"),
                          split = c("train", "test"),
                          source = c("obs", "true"),
                          latent_name = NULL,
                          compare = c("latent", "observed"),
                          sensors = NULL,
                          style = NULL,
                          ...) {
  
  type <- match.arg(type)
  split <- match.arg(split)
  source <- match.arg(source)
  
  if (!inherits(x, "latentUQ")) {
    stop("x must be an object of class 'latentUQ'.")
  }
  
  if (is.null(x$data)) {
    stop("x$data is missing.")
  }
  
  if (is.null(style)) {
    style <- switch(split,
      "train" = "profile",
      "test"  = "contour",
      "valid" = "scatter",
      "profile"
    )
  }

  
  if (type == "input") {
    return(plot_input_split(
      X = x$data$X,
      split = split,
      style = style,
      ...
    ))
  }
  
  if (type == "latent") {
    
    return(plot_latent_split(
      object = x,
      split = split,
      latent_name = latent_name,
      compare = compare,
      sensors = sensors,
      style = style,
      ...
    ))
  }
  
  if (type == "output") {
    return(plot_output_split(
      X = x$data$X,
      output_obj = x$data$W,
      split = split,
      source = source,
      style = style,
      ...
    ))
  }
}


#' Plot input data for a given split
#'
#' Visualizes input variables for a specified dataset split (e.g., \code{"train"}
#' or \code{"test"}) using multiple display styles, including scatter plots,
#' weighted points, density-based profiles, and weighted marginal profiles across
#' all input dimensions.
#'
#' This function is useful for inspecting the structure of sampled inputs,
#' especially when test data are generated using quadrature or other weighted
#' sampling schemes.
#'
#' @param X A list containing input data for each split. Each element (e.g.,
#'   \code{X$train}, \code{X$test}) must contain a \code{data} field (matrix or
#'   data frame). Optionally, weights may be stored in \code{weight},
#'   \code{weights}, \code{config$weight}, or \code{config$weights}.
#' @param split Character string specifying which dataset split to visualize.
#'   Must be one of \code{"train"} or \code{"test"}.
#' @param style Character string specifying the visualization style. Options are:
#'   \itemize{
#'     \item \code{"scatter"}: standard scatter plot of input points
#'     \item \code{"weighted"}: scatter plot with point size proportional to weights
#'     \item \code{"profile"}: marginal density (1D) or joint density (2D)
#'     \item \code{"weighted_profile"}: faceted marginal weight profiles across all dimensions
#'   }
#'   If \code{NULL}, defaults to \code{"scatter"} for training data and
#'   \code{"weighted_profile"} for test data when weights are available; otherwise
#'   defaults to \code{"scatter"}.
#' @param dims Integer vector specifying which input dimensions to plot for
#'   \code{"scatter"}, \code{"weighted"}, and \code{"profile"} styles. For 1D
#'   plots, provide one index (e.g., \code{c(1)}). For 2D plots, provide two
#'   indices (e.g., \code{c(1, 2)}). Ignored in \code{"weighted_profile"} mode.
#' @param alpha Numeric value controlling point transparency. Default is
#'   \code{0.8}.
#' @param point_size Numeric value controlling base point size in
#'   \code{"scatter"} mode. Default is \code{2.5}.
#' @param weight_range Numeric vector of length 2 specifying the range of point
#'   sizes used in \code{"weighted"} mode. Default is \code{c(2, 8)}.
#' @param show_weight_legend Logical; if \code{TRUE}, shows the size legend in
#'   \code{"weighted"} mode. Default is \code{FALSE}.
#'
#' @return A \code{ggplot2} object.
#'
#' @details
#' The function adapts to the dimensionality of the selected input:
#' \itemize{
#'   \item For 1D input, \code{"scatter"} and \code{"weighted"} styles display
#'         points along a horizontal axis, while \code{"profile"} displays a
#'         density estimate.
#'   \item For 2D input, \code{"scatter"} and \code{"weighted"} styles display
#'         points in two-dimensional space, while \code{"profile"} overlays
#'         points with a two-dimensional density contour.
#'   \item In \code{"weighted_profile"} mode, all input dimensions are displayed
#'         as faceted marginal profiles, where weights are aggregated across
#'         repeated values within each dimension.
#' }
#'
#' @examples
#' plot_input_split(X = obj$data$X, split = "train")
#' plot_input_split(X = obj$data$X, split = "test")
#' plot_input_split(X = obj$data$X, split = "test", style = "weighted")
#' plot_input_split(X = obj$data$X, split = "train", style = "profile")
#'
#' @export
plot_input_split <- function(X,
                             split = c("train", "test"),
                             style = NULL,
                             dims = c(1, 2),
                             alpha = 0.8,
                             point_size = 2.5,
                             weight_range = c(2, 8),
                             show_weight_legend = FALSE) {

  split <- match.arg(split)

  if (is.null(X[[split]])) {
    stop(sprintf("Split '%s' not found in X.", split))
  }

  if (is.null(X[[split]]$data)) {
    stop(sprintf("Input data not found for split '%s'.", split))
  }

  xdat <- X[[split]]$data
  if (!is.data.frame(xdat)) {
    xdat <- as.data.frame(xdat)
  }

  d <- ncol(xdat)
  if (d < 1) {
    stop(sprintf("Input data for split '%s' has no columns.", split))
  }

  get_weights <- function(obj) {
    if (!is.null(obj$weight)) return(obj$weight)
    if (!is.null(obj$weights)) return(obj$weights)
    if (!is.null(obj$config) && !is.null(obj$config$weight)) return(obj$config$weight)
    if (!is.null(obj$config) && !is.null(obj$config$weights)) return(obj$config$weights)
    return(NULL)
  }

  w <- get_weights(X[[split]])

  if (is.null(style)) {
    style <- if (split == "test" && !is.null(w)) "weighted" else "scatter"
  }

  style <- match.arg(style, c("scatter", "weighted", "profile", "weighted_profile"))

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.")
  }

  dims <- dims[dims <= d]
  if (style != "weighted_profile" && length(dims) == 0) {
    stop("No valid plotting dimensions found in 'dims'.")
  }

  rescale_base <- function(x, to = c(2, 8)) {
    rng <- range(x, na.rm = TRUE)
    if (diff(rng) == 0) {
      return(rep(mean(to), length(x)))
    }
    (x - rng[1]) / diff(rng) * diff(to) + to[1]
  }

  # --------------------------------------------------
  # weighted_profile: facet across all input dimensions
  # --------------------------------------------------
  if (style == "weighted_profile") {

    if (is.null(w)) {
      stop(sprintf("No weights found for split '%s'.", split))
    }

    if (length(w) != nrow(xdat)) {
      stop(sprintf(
        "Length of weights (%d) does not match number of rows in '%s' split (%d).",
        length(w), split, nrow(xdat)
      ))
    }

    var_names <- names(xdat)
    if (is.null(var_names)) {
      var_names <- paste0("X", seq_len(ncol(xdat)))
    }
    var_names[var_names == ""] <- paste0("X", which(var_names == ""))

    long_list <- lapply(seq_len(ncol(xdat)), function(j) {
      data.frame(
        dimension = var_names[j],
        value = xdat[[j]],
        weight = w
      )
    })

    long_df <- do.call(rbind, long_list)

    profile_df <- stats::aggregate(weight ~ dimension + value, data = long_df, sum)

    profile_df$dimension <- factor(
      profile_df$dimension,
      levels = var_names
    )

    p <- ggplot2::ggplot(profile_df) +
      ggplot2::geom_segment(
        ggplot2::aes(
          x = value,
          xend = value,
          y = 0,
          yend = weight
        ),
        linewidth = 0.35,
        linetype = "dashed",
        alpha = 0.9
      ) +
      ggplot2::geom_point(
        ggplot2::aes(
          x = value,
          y = weight
        ),
        size = 3.2
      ) +
      ggplot2::facet_wrap(
        ~ dimension,
        scales = "free_x",
        ncol = 1
      ) +
      ggplot2::labs(
        title = paste("Weighted Input Profile -", split),
        x = "Input value",
        y = "Total weight"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        strip.text = ggplot2::element_text(size = 11, face = "bold"),
        panel.spacing = grid::unit(1.2, "lines"),
        panel.grid.minor = ggplot2::element_blank()
      )

    return(p)
  }
  # prepare plotting df for other styles
  if (length(dims) == 1) {
    df <- data.frame(x = xdat[[dims[1]]])
    xlab <- names(xdat)[dims[1]]
    if (is.null(xlab) || xlab == "") xlab <- paste0("X", dims[1])
  } else {
    df <- data.frame(
      x = xdat[[dims[1]]],
      y = xdat[[dims[2]]]
    )
    xlab <- names(xdat)[dims[1]]
    ylab <- names(xdat)[dims[2]]
    if (is.null(xlab) || xlab == "") xlab <- paste0("X", dims[1])
    if (is.null(ylab) || ylab == "") ylab <- paste0("X", dims[2])
  }

  # -------------------------
  # scatter
  # -------------------------
  if (style == "scatter") {

    if (length(dims) == 1) {
      p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = 0)) +
        ggplot2::geom_point(alpha = alpha, size = point_size) +
        ggplot2::labs(
          title = paste("Input Scatter -", split),
          x = xlab,
          y = NULL
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
          axis.text.y = ggplot2::element_blank(),
          axis.ticks.y = ggplot2::element_blank()
        )
    } else {
      p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_point(alpha = alpha, size = point_size) +
        ggplot2::labs(
          title = paste("Input Scatter -", split),
          x = xlab,
          y = ylab
        ) +
        ggplot2::theme_minimal()
    }

    return(p)
  }

  # -------------------------
  # weighted
  # -------------------------
  if (style == "weighted") {

    if (is.null(w)) {
      stop(sprintf("No weights found for split '%s'.", split))
    }

    if (length(w) != nrow(xdat)) {
      stop(sprintf(
        "Length of weights (%d) does not match number of rows in '%s' split (%d).",
        length(w), split, nrow(xdat)
      ))
    }

    df$weight <- w
    df$weight_plot <- rescale_base(w, to = weight_range)

    if (length(dims) == 1) {
      p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = 0, size = weight)) +
        ggplot2::geom_point(alpha = alpha) +
        ggplot2::scale_size_continuous(range = weight_range) +
        ggplot2::labs(
          title = paste("Weighted Input Points -", split),
          x = xlab,
          y = NULL,
          size = "Weight"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
          axis.text.y = ggplot2::element_blank(),
          axis.ticks.y = ggplot2::element_blank()
        )
    } else {
      p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y, size = weight)) +
        ggplot2::geom_point(alpha = alpha) +
        ggplot2::scale_size_continuous(range = weight_range) +
        ggplot2::labs(
          title = paste("Weighted Input Points -", split),
          x = xlab,
          y = ylab,
          size = "Weight"
        ) +
        ggplot2::theme_minimal()
    }

    if (!show_weight_legend) {
      p <- p + ggplot2::guides(size = "none")
    }

    return(p)
  }

  # -------------------------
  # profile
  # -------------------------
  if (style == "profile") {

    if (length(dims) == 1) {
      p <- ggplot2::ggplot(df, ggplot2::aes(x = x)) +
        ggplot2::geom_density(fill = "grey70", alpha = 0.6) +
        ggplot2::labs(
          title = paste("Input Profile -", split),
          x = xlab,
          y = "Density"
        ) +
        ggplot2::theme_minimal()
    } else {
      p <- ggplot2::ggplot(df, ggplot2::aes(x = x, y = y)) +
        ggplot2::geom_point(alpha = 0.35, size = 1.5) +
        ggplot2::stat_density_2d() +
        ggplot2::labs(
          title = paste("Input Profile -", split),
          x = xlab,
          y = ylab
        ) +
        ggplot2::theme_minimal()
    }

    return(p)
  }
}

#' Plot latent variables for a given split
#'
#' This function visualizes latent variables under different layers:
#' latent (hidden state), and observed values from different fidelity levels.
#' By default, it compares latent and observed values, while mean can be optionally included.
#'
#' Two plotting styles are supported:
#' \itemize{
#'   \item \strong{profile}: Recommended for training data. Shows relationship between input variables and latent values.
#'   \item \strong{scatter}: Shows latent values on the input space (X1-X2 plane).
#' }
#'
#' Color scheme follows fidelity levels:
#' \itemize{
#'   \item latent: dark gray (hidden state)
#'   \item Obs(L): red (low fidelity)
#'   \item Obs(M): yellow/gold (medium fidelity)
#'   \item Obs(H): green (high fidelity)
#'   \item mean: light gray (optional, for process noise diagnostics)
#' }
#'
#' @param split Character. Either "train" or "test".
#' @param latent_name Character. Name of the latent variable (e.g., "Z1").
#' @param compare Character vector. Which layers to include.
#'   Default is c("latent", "observed").
#'   Optionally include "mean" for process noise diagnostics.
#' @param sensors Character vector of sensor names (e.g., c("L","M","H")).
#'   If NULL, all available sensors are used.
#' @param unique_only Logical. If TRUE, removes duplicated input rows.
#'   Useful for quadrature-based test sets.
#' @param style Character. One of "profile", "scatter", or "error".
#' @param density_only Logical. Used only when \code{style = "error"}.
#'   If TRUE, shows density only. If FALSE, shows histogram with density overlay.
#' @param point_size Numeric. Size of scatter points.
#' @param point_alpha Numeric. Transparency of scatter points.
#' @param line_width Numeric. Width of smoothing lines.
#' @param smooth Logical. Whether to add smoothing curves.
#' @param smooth_method Character. Method for smoothing (default "loess").
#' @param connect Logical. If TRUE, connects values from the same input row across layers.
#' @param connect_alpha Numeric. Transparency of connecting lines.
#' @param connect_width Numeric. Line width of connecting lines.
#'
#' @return A ggplot object.
#' @export
plot_latent_split <- function(object,
                              split = c("train", "test"),
                              latent_name = NULL,
                              compare = c("latent", "observed"),
                              sensors = NULL,
                              unique_only = FALSE,
                              style = c("auto", "profile", "error", "contour", "scatter", "grid_summary"),
                              density_only = FALSE,
                              overlay = TRUE,
                              point_size = 1.0,
                              point_alpha = 0.14,
                              line_width = 1.25,
                              smooth = TRUE,
                              smooth_method = "loess",
                              connect = FALSE,
                              connect_alpha = 0.08,
                              connect_width = 0.30) {
  
    split <- match.arg(split)
    style <- match.arg(style, choices = c("auto", "profile", "error", "contour", "scatter", "grid_summary"))
    compare <- unique(compare)
  
    if (style == "auto") {
        if (split == "train") {
            style <- "profile"
        } else if (split == "test") {
            style <- "contour"
        }
    }

  # -----------------------------
  # 1. Input data
  # -----------------------------

  X <- object$data$X
  X_df <- as.data.frame(X[[split]]$data)
  latent_obj <- object$data$Z
  latent_split <- latent_obj[[split]]
  
  if (is.null(latent_split)) {
    stop(sprintf("Latent object not found for split '%s'.", split))
  }
  
  available_latents <- names(latent_split)
  
  if (length(available_latents) == 0) {
    stop(sprintf("No latent variables found for split '%s'.", split))
  }
  
  if (is.null(latent_name)) {
    latent_name <- available_latents[1]
  }
  
  if (!(latent_name %in% available_latents)) {
    stop(sprintf(
      "Latent '%s' not found. Available latents: %s",
      latent_name,
      paste(available_latents, collapse = ", ")
    ))
  }

  if (ncol(X_df) < 2) {
    stop("X data must have at least two columns.")
  }
  
  if (isTRUE(unique_only)) {
    keep_idx <- !duplicated(X_df)
    X_df <- X_df[keep_idx, , drop = FALSE]
  } else {
    keep_idx <- rep(TRUE, nrow(X_df))
  }
  
#   # -----------------------------
#   # 2. Latent object check
#   # -----------------------------
#   if (is.null(latent_obj[[split]])) {
#     stop(sprintf("Split '%s' not found in latent_obj.", split))
#   }
  
#   if (is.null(latent_obj[[split]][[latent_name]])) {
#     stop(sprintf("Latent '%s' not found in split '%s'.", latent_name, split))
#   }
  
  z_obj <- latent_obj[[split]][[latent_name]]
  
  # -----------------------------
  # 3. Collect layers
  # -----------------------------
  plot_list <- list()
  
  if ("mean" %in% compare) {
    df_mean <- X_df
    df_mean$value <- z_obj$mean[keep_idx]
    df_mean$layer <- "mean"
    plot_list[["mean"]] <- df_mean
  }
  
  if ("latent" %in% compare) {
    df_latent <- X_df
    df_latent$value <- z_obj$latent[keep_idx]
    df_latent$layer <- "latent"
    plot_list[["latent"]] <- df_latent
  }
  
  if ("observed" %in% compare) {
    obs_names <- names(z_obj$observed)
    
    if (!is.null(obs_names) && length(obs_names) > 0) {
      if (is.null(sensors)) {
        sensors <- obs_names
      } else {
        sensors <- intersect(sensors, obs_names)
      }
      
      sensor_label_map <- c(
        "L" = "Obs(L)",
        "M" = "Obs(M)",
        "H" = "Obs(H)"
      )
      
      obs_dfs <- lapply(sensors, function(sensor) {
        df_obs <- X_df
        df_obs$value <- z_obj$observed[[sensor]][keep_idx]
        df_obs$layer <- if (!is.na(sensor_label_map[sensor])) {
          unname(sensor_label_map[sensor])
        } else {
          paste0("Obs(", sensor, ")")
        }
        df_obs
      })
      
      names(obs_dfs) <- sensors
      plot_list <- c(plot_list, obs_dfs)
    }
  }
  
  if (length(plot_list) == 0) {
    stop("No layers selected for plotting.")
  }
  
  plot_df <- do.call(rbind, plot_list)
  rownames(plot_df) <- NULL
  
  # -----------------------------
  # 4. Layer order and colors
  # -----------------------------
  preferred_levels <- c("latent", "Obs(L)", "Obs(M)", "Obs(H)", "mean")
  existing_levels <- preferred_levels[preferred_levels %in% unique(plot_df$layer)]
  
  plot_df$layer <- factor(plot_df$layer, levels = existing_levels)
  
  layer_colors <- c(
    "mean"   = "grey65",
    "latent" = "grey15",
    "Obs(L)" = "red3",
    "Obs(M)" = "goldenrod2",
    "Obs(H)" = "forestgreen"
  )
  
  xname <- colnames(X_df)[1]
  yname <- colnames(X_df)[2]
  
  # -----------------------------
  # 5. Scatter style
  # -----------------------------
  if (style == "scatter") {
    p <- ggplot2::ggplot(
      plot_df,
      ggplot2::aes(
        x = .data[[xname]],
        y = .data[[yname]],
        color = .data$value
      )
    ) +
      ggplot2::geom_point(size = point_size, alpha = point_alpha) +
      ggplot2::facet_wrap(~layer) +
      ggplot2::labs(
        title = paste0(tools::toTitleCase(split), " Latent: ", latent_name),
        x = xname,
        y = yname,
        color = "Value"
      ) +
      ggplot2::theme_minimal()
    
    return(p)
  }
  
  # -----------------------------
  # 6. Profile style
  # -----------------------------
  if (style == "profile") {
    
    predictor_names <- colnames(X_df)[1:2]
    
    profile_df <- do.call(
      rbind,
      lapply(predictor_names, function(pred) {
        tmp <- plot_df[, c(pred, "value", "layer"), drop = FALSE]
        colnames(tmp)[1] <- "input_value"
        tmp$predictor <- pred
        tmp
      })
    )
    
    rownames(profile_df) <- NULL
    profile_df$predictor <- factor(profile_df$predictor, levels = predictor_names)
    profile_df$layer <- factor(profile_df$layer, levels = existing_levels)
    
    # row id for optional connection
    n_base <- nrow(X_df)
    n_layers <- length(existing_levels)
    row_index_base <- rep(seq_len(n_base), times = n_layers)
    row_index_full <- rep(row_index_base, times = length(predictor_names))
    profile_df$row_id <- row_index_full
    
    p <- ggplot2::ggplot(
      profile_df,
      ggplot2::aes(
        x = .data$input_value,
        y = .data$value,
        color = .data$layer
      )
    )
    
    if (isTRUE(connect)) {
      seg_df <- profile_df[order(profile_df$predictor, profile_df$row_id, profile_df$layer), ]
      
      p <- p +
        ggplot2::geom_line(
          data = seg_df,
          ggplot2::aes(
            group = interaction(.data$predictor, .data$row_id)
          ),
          inherit.aes = FALSE,
          mapping = ggplot2::aes(
            x = .data$input_value,
            y = .data$value,
            group = interaction(.data$predictor, .data$row_id)
          ),
          alpha = connect_alpha,
          linewidth = connect_width,
          color = "grey55"
        )
    }
    
    p <- p +
      ggplot2::geom_point(
        alpha = point_alpha,
        size = point_size
      ) +
      ggplot2::facet_wrap(~predictor, scales = "free_x") +
      ggplot2::labs(
        title = paste0(tools::toTitleCase(split), " Latent Profile: ", latent_name),
        x = "Input value",
        y = "Latent value",
        color = "Layer"
      ) +
      ggplot2::scale_color_manual(
        values = layer_colors,
        breaks = existing_levels
      ) +
      ggplot2::theme_minimal()
    
    if (isTRUE(smooth)) {
      p <- p +
        ggplot2::geom_smooth(
          ggplot2::aes(
            group = .data$layer,
            color = .data$layer
          ),
          method = smooth_method,
          se = FALSE,
          linewidth = line_width
        )
    }
    
    return(p)
  }

  # -----------------------------
  # ERROR STYLE
  # -----------------------------
  if (style == "error") {
    
    ref_value <- z_obj$latent
    
    obs_names <- names(z_obj$observed)
    if (is.null(obs_names) || length(obs_names) == 0) {
      stop("No observed data available for error plotting.")
    }
    
    if (is.null(sensors)) {
      sensors <- obs_names
    } else {
      sensors <- intersect(sensors, obs_names)
    }
    
    sensor_label_map <- c(
      "L" = "Obs(L)",
      "M" = "Obs(M)",
      "H" = "Obs(H)"
    )
    
    df_list <- lapply(sensors, function(sensor) {
      if (is.null(z_obj$observed[[sensor]])) {
        return(NULL)
      }
      
      error <- z_obj$observed[[sensor]][keep_idx] - ref_value[keep_idx]
      
      data.frame(
        error = error,
        layer = if (!is.na(sensor_label_map[sensor])) {
          unname(sensor_label_map[sensor])
        } else {
          paste0("Obs(", sensor, ")")
        }
      )
    })
    
    df_list <- Filter(Negate(is.null), df_list)
    
    if (length(df_list) == 0) {
      stop("No valid observed layers found for requested sensors.")
    }
    
    err_df <- do.call(rbind, df_list)
    rownames(err_df) <- NULL
    
    preferred_err_levels <- c("Obs(L)", "Obs(M)", "Obs(H)")
    existing_err_levels <- preferred_err_levels[
      preferred_err_levels %in% unique(err_df$layer)
    ]
    
    err_df$layer <- factor(err_df$layer, levels = existing_err_levels)
    
    layer_colors <- c(
      "Obs(L)" = "red3",
      "Obs(M)" = "goldenrod2",
      "Obs(H)" = "forestgreen"
    )
    
    p <- ggplot2::ggplot(
      err_df,
      ggplot2::aes(
        x = .data$error,
        fill = .data$layer,
        color = .data$layer
      )
    )
    
    if (!isTRUE(density_only)) {
      p <- p +
        ggplot2::geom_histogram(
          ggplot2::aes(y = ..density..),
          bins = 40,
          alpha = 0.18,
          position = "identity",
          linewidth = 0.25
        )
    }
    
    p <- p +
      ggplot2::geom_density(
        linewidth = 1.1,
        alpha = 0.12
      ) +
      ggplot2::geom_vline(
        xintercept = 0,
        linetype = "dashed",
        color = "black",
        linewidth = 0.5
      ) +
      ggplot2::scale_fill_manual(
        values = layer_colors,
        breaks = existing_err_levels
      ) +
      ggplot2::scale_color_manual(
        values = layer_colors,
        breaks = existing_err_levels
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        panel.grid.major = ggplot2::element_blank(),
        panel.grid.minor = ggplot2::element_blank()
      ) +
      ggplot2::labs(
        title = paste0(
          tools::toTitleCase(split),
          if (isTRUE(density_only)) " Error Density: " else " Error Distribution: ",
          latent_name
        ),
        x = "Observed Error (Observed - Latent)",
        y = "Density",
        fill = "Sensor",
        color = "Sensor"
      )
    
    if (!isTRUE(overlay)) {
      p <- p + ggplot2::facet_wrap(~layer, scales = "free_y", nrow = 1)
    }
    
    return(p)
  }
if (style == "contour") {

  predictor_names <- colnames(X_df)[1:2]

  if (length(predictor_names) < 2) {
    stop("Contour plotting requires at least two input dimensions.")
  }

  contour_df <- plot_df[, c(predictor_names, "value"), drop = FALSE]

  colnames(contour_df) <- c("x1", "x2", "z")

  p <- ggplot2::ggplot(
    contour_df,
    ggplot2::aes(x = x1, y = x2, z = z)
  ) +
    ggplot2::geom_contour_filled() +
    ggplot2::labs(
      title = paste("Latent Contour -", latent_name, "-", split),
      x = predictor_names[1],
      y = predictor_names[2],
      fill = latent_name
    ) +
    ggplot2::theme_minimal()

  return(p)
}

# --------------------------------------------------
# grid_summary: one panel per quadrature node
# --------------------------------------------------
if (style == "grid_summary") {

  if (!inherits(object, "latentUQ")) {
    stop("grid_summary requires the full latentUQ object.")
  }

  node_df <- summarize_latent_test_nodes(
    object = object,
    latent_name = latent_name,
    split = split,
    level = 2
  )

  predictor_names <- colnames(node_df)[2:3]

  if (length(predictor_names) < 2) {
    stop("grid_summary requires at least two input dimensions.")
  }

  x1_levels <- sort(unique(node_df[[predictor_names[1]]]))
  x2_levels <- sort(unique(node_df[[predictor_names[2]]]), decreasing = TRUE)

  node_df$col_facet <- factor(
    sprintf("%s = %.2f", predictor_names[1], node_df[[predictor_names[1]]]),
    levels = sprintf("%s = %.2f", predictor_names[1], x1_levels)
  )

  node_df$row_facet <- factor(
    sprintf("%s = %.2f", predictor_names[2], node_df[[predictor_names[2]]]),
    levels = sprintf("%s = %.2f", predictor_names[2], x2_levels)
  )

  p <- ggplot2::ggplot(node_df, ggplot2::aes(x = 1, y = mu)) +
    ggplot2::geom_errorbar(
    ggplot2::aes(ymin = lower, ymax = upper),
    width = 0.18,
    linewidth = 0.45,
    linetype = "dashed"
  ) +
    ggplot2::geom_point(size = 3) +
    ggplot2::facet_grid(
      rows = ggplot2::vars(row_facet),
      cols = ggplot2::vars(col_facet)
    ) +
    ggplot2::labs(
      title = paste("Quadrature Node Intervals -", latent_name, "-", split),
      x = NULL,
      y = "Posterior mean ± 2 SD"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      axis.text.x = ggplot2::element_blank(),
      axis.ticks.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      strip.text.x = ggplot2::element_text(size = 8, face = "bold"),
      strip.text.y = ggplot2::element_text(size = 8, face = "bold")
    )

  if ("true" %in% names(node_df)) {
    p <- p + ggplot2::geom_point(
      ggplot2::aes(y = true),
      shape = 4,
      size = 2.4,
      stroke = 0.8
    )
  }

  return(p)
}

}

#' Plot observed error distribution for latent variables
#'
#' This function visualizes the noise level of observed latent variables
#' by plotting the distribution of errors:
#'   error = observed - latent (default)
#'
#' Useful for diagnosing:
#' - noise magnitude across fidelity levels
#' - bias (mean shift)
#' - distribution shape (Gaussian vs heavy-tailed)
#'
#' @param latent_obj Latent object.
#' @param split Character. "train" or "test".
#' @param latent_name Character. Name of latent variable.
#' @param sensors Character vector (e.g., c("L","M","H")).
#' @param reference Character. "latent" or "mean".
#' @param bins Number of histogram bins.
#' @param alpha Transparency of histogram.
#' @param density Logical. If TRUE, overlay density curve.
#'
#' @return ggplot object
#' @export
plot_latent_error <- function(latent_obj,
                              split = c("train", "test"),
                              latent_name,
                              sensors = c("L", "M", "H"),
                              reference = c("latent", "mean"),
                              bins = 40,
                              alpha = 0.5,
                              density = TRUE) {
  
  split <- match.arg(split)
  reference <- match.arg(reference)
  
  if (is.null(latent_obj[[split]][[latent_name]])) {
    stop(sprintf("Latent '%s' not found.", latent_name))
  }
  
  z_obj <- latent_obj[[split]][[latent_name]]
  
  # reference choice
  ref_value <- if (reference == "latent") {
    z_obj$latent
  } else {
    z_obj$mean
  }
  
  sensor_label_map <- c(
    "L" = "Obs(L)",
    "M" = "Obs(M)",
    "H" = "Obs(H)"
  )
  
  df_list <- lapply(sensors, function(sensor) {
    
    if (is.null(z_obj$observed[[sensor]])) {
      return(NULL)
    }
    
    error <- z_obj$observed[[sensor]] - ref_value
    
    data.frame(
      error = error,
      sensor = sensor_label_map[sensor]
    )
  })
  
  df <- do.call(rbind, df_list)
  
  df$sensor <- factor(
    df$sensor,
    levels = c("Obs(L)", "Obs(M)", "Obs(H)")
  )
  
  sensor_colors <- c(
    "Obs(L)" = "red3",
    "Obs(M)" = "goldenrod2",
    "Obs(H)" = "forestgreen"
  )
  
  p <- ggplot2::ggplot(df, ggplot2::aes(x = error, fill = sensor)) +
    ggplot2::geom_histogram(
      bins = bins,
      alpha = alpha,
      position = "identity"
    ) +
    ggplot2::facet_wrap(~sensor, scales = "free_y") +
    ggplot2::scale_fill_manual(values = sensor_colors) +
    ggplot2::theme_minimal() +
    ggplot2::labs(
      title = paste0(
        tools::toTitleCase(split),
        " Error Distribution: ",
        latent_name
      ),
      x = "Observed Error (Observed - Reference)",
      y = "Count",
      fill = "Sensor"
    )
  
  if (density) {
    p <- p +
      ggplot2::geom_density(
        ggplot2::aes(y = ..count..),
        alpha = 0.2,
        linewidth = 1
      )
  }
  
  return(p)


  
}



#' Plot output layer for one split
#'
#' @param X Input object.
#' @param output_obj Output object.
#' @param split Data split. Currently only "train" is supported.
#' @param unique_only Logical; if TRUE, remove duplicated input rows before plotting.
#' @param style Plot style. "scatter" or "profile".
#' @param point_size Point size.
#' @param alpha Point alpha.
#'
#' @return A ggplot object.
#' @keywords internal
plot_output_split <- function(X,
                              output_obj,
                              split = c("train"),
                              source = c("obs", "true"),
                              unique_only = FALSE,
                              style = c("scatter", "profile"),
                              point_size = 2.2,
                              alpha = 0.8) {
  
  split  <- match.arg(split)
  source <- match.arg(source)
  style  <- match.arg(style)
  
  if (split != "train") {
    stop("Output plot is only available for split = 'train'.")
  }
  
  X_df <- as.data.frame(X[[split]]$data)
  
  if (isTRUE(unique_only)) {
    keep_idx <- !duplicated(X_df)
    X_df <- X_df[keep_idx, , drop = FALSE]
  } else {
    keep_idx <- rep(TRUE, nrow(X_df))
  }
  
  out_raw <- output_obj[[split]]
  
  if (is.null(out_raw[[source]])) {
    stop(sprintf("Output source '%s' not found for split '%s'.", source, split))
  }
  
  output_value <- as.numeric(out_raw[[source]])
  
  if (length(output_value) != length(keep_idx)) {
    stop("Length of output values does not match number of rows in X.")
  }
  
  df <- X_df
  df$value <- output_value[keep_idx]
  
  if (style == "scatter") {
    if (ncol(X_df) < 2) {
      stop("Scatter style requires at least two input dimensions.")
    }
    
    xname <- colnames(X_df)[1]
    yname <- colnames(X_df)[2]
    
    return(
      ggplot2::ggplot(
        df,
        ggplot2::aes(
          x = .data[[xname]],
          y = .data[[yname]],
          color = .data$value
        )
      ) +
        ggplot2::geom_point(size = point_size, alpha = alpha) +
        ggplot2::labs(
          title = paste0(tools::toTitleCase(split), " Output (", source, ")"),
          x = xname,
          y = yname,
          color = "Output"
        ) +
        ggplot2::theme_minimal()
    )
  }
    
    if (style == "profile") {
    
    predictor_names <- colnames(X_df)
    
    out_raw <- output_obj[[split]]
    
    if (is.null(out_raw$obs) || is.null(out_raw$true)) {
        stop("For profile style, both 'obs' and 'true' outputs must exist.")
    }
    
    obs_value  <- as.numeric(out_raw$obs)[keep_idx]
    true_value <- as.numeric(out_raw$true)[keep_idx]
    
    profile_obs <- do.call(
        rbind,
        lapply(predictor_names, function(pred) {
        tmp <- df[, pred, drop = FALSE]
        colnames(tmp) <- "x"
        tmp$value <- obs_value
        tmp$source <- "obs"
        tmp$predictor <- pred
        tmp
        })
    )
    
    profile_true <- do.call(
        rbind,
        lapply(predictor_names, function(pred) {
        tmp <- df[, pred, drop = FALSE]
        colnames(tmp) <- "x"
        tmp$value <- true_value
        tmp$source <- "true"
        tmp$predictor <- pred
        tmp
        })
    )
    
    profile_df <- rbind(profile_obs, profile_true)
    rownames(profile_df) <- NULL
    
    p <- ggplot2::ggplot() +
        ggplot2::geom_point(
        data = subset(profile_df, source == "obs"),
        mapping = ggplot2::aes(x = .data$x, y = .data$value),
        alpha = alpha * 0.45,
        size = point_size * 0.45
        ) +
        ggplot2::geom_smooth(
        data = subset(profile_df, source == "true"),
        mapping = ggplot2::aes(x = .data$x, y = .data$value),
        method = "loess",
        se = FALSE,
        color = "black",
        linewidth = 1.0
        ) +
        ggplot2::facet_wrap(~ predictor, scales = "free_x") +
        ggplot2::labs(
        title = paste0(tools::toTitleCase(split), " Output Profile"),
        x = "Input value",
        y = "Output value"
        ) +
        ggplot2::theme_minimal()
    
    return(p)
    }


}

