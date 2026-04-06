#' h1: Linear combination of two input variables
#'
#' Computes a simple linear combination of the first two input variables:
#' \deqn{h_1(X) = a_1 X_1 + a_2 X_2}
#'
#' @param X Numeric matrix or data frame. The first two columns are used as
#'   input variables \code{X1} and \code{X2}.
#' @param args A named list of function arguments:
#'   \describe{
#'     \item{a1}{Multiplier for \code{X1}. Default is 2.}
#'     \item{a2}{Multiplier for \code{X2}. Default is 3.}
#'   }
#'
#' @return A numeric vector of latent values.
#' @export
h1 <- function(X, args = list(a1 = 2, a2 = 3)) {
  
  # [한글 주석]
  # 첫 번째와 두 번째 입력 변수를 사용한 선형 결합
  X1 <- X[, 1]
  X2 <- X[, 2]
  
  return(args$a1 * X1 + args$a2 * X2)
}

attr(h1, "input_dim") <- 2
attr(h1, "description") <- "Computes a1 * X1 + a2 * X2 (linear combination)"
attr(h1, "args") <- list(
  a1 = "Multiplier for X1 (default = 2)",
  a2 = "Multiplier for X2 (default = 3)"
)
attr(h1, "args_default") <- list(
  a1 = 2,
  a2 = 3
)


#' h2: Nonlinear latent function with sine and quadratic terms
#'
#' Computes a nonlinear transformation of the first two input variables:
#' \deqn{h_2(X) = a_1 \sin(X_1) + a_2 X_2^2}
#'
#' @param X Numeric matrix or data frame. The first two columns are used as
#'   input variables \code{X1} and \code{X2}.
#' @param args A named list of function arguments:
#'   \describe{
#'     \item{a1}{Multiplier for \code{sin(X1)}. Default is 1.}
#'     \item{a2}{Multiplier for \code{X2^2}. Default is 1.}
#'   }
#'
#' @return A numeric vector of latent values.
#' @export
h2 <- function(X, args = list(a1 = 1, a2 = 1)) {
  
  # [한글 주석]
  # sin(X1)와 X2^2를 이용한 비선형 latent function
  X1 <- X[, 1]
  X2 <- X[, 2]
  
  return(args$a1 * sin(X1) + args$a2 * X2^2)
}

attr(h2, "input_dim") <- 2
attr(h2, "description") <- "Computes a1 * sin(X1) + a2 * X2^2 (nonlinear)"
attr(h2, "args") <- list(
  a1 = "Multiplier for sin(X1) (default = 1)",
  a2 = "Multiplier for X2^2 (default = 1)"
)
attr(h2, "args_default") <- list(
  a1 = 1,
  a2 = 1
)


#' h3: Generalized quadratic latent function
#'
#' Computes a flexible latent function with linear, interaction, and quadratic terms:
#' \deqn{h_3(X) = a_1 X_1 + a_2 X_2 + b_1 X_1 X_2 + c_1 X_1^2 + c_2 X_2^2}
#'
#' @param X Numeric matrix or data frame. The first two columns are used as
#'   input variables \code{X1} and \code{X2}.
#' @param args A named list of function arguments:
#'   \describe{
#'     \item{a1}{Linear coefficient for \code{X1}. Default is 1.}
#'     \item{a2}{Linear coefficient for \code{X2}. Default is 1.}
#'     \item{b1}{Interaction coefficient for \code{X1 * X2}. Default is 0.5.}
#'     \item{c1}{Quadratic coefficient for \code{X1^2}. Default is 0.3.}
#'     \item{c2}{Quadratic coefficient for \code{X2^2}. Default is 0.3.}
#'   }
#'
#' @return A numeric vector of latent values.
#' @export
h3 <- function(X, args = list(
  a1 = 1,
  a2 = 1,
  b1 = 0.5,
  c1 = 0.3,
  c2 = 0.3
)) {
  
  # [한글 주석]
  # 선형 + interaction + quadratic 항을 포함하는 일반화된 latent function
  X1 <- X[, 1]
  X2 <- X[, 2]
  
  return(
    args$a1 * X1 +
      args$a2 * X2 +
      args$b1 * X1 * X2 +
      args$c1 * X1^2 +
      args$c2 * X2^2
  )
}

attr(h3, "input_dim") <- 2
attr(h3, "description") <- "Generalized h3: linear + interaction + quadratic"
attr(h3, "args") <- list(
  a1 = "Linear term coefficient for X1",
  a2 = "Linear term coefficient for X2",
  b1 = "Interaction term coefficient for X1 * X2",
  c1 = "Quadratic term coefficient for X1^2",
  c2 = "Quadratic term coefficient for X2^2"
)
attr(h3, "args_default") <- list(
  a1 = 1,
  a2 = 1,
  b1 = 0.5,
  c1 = 0.3,
  c2 = 0.3
)


#' h4: Nonlinear sine interaction function
#'
#' Computes a nonlinear interaction between the first two input variables:
#' \deqn{h_4(X) = X_1 \sin(\pi X_2)}
#'
#' @param X Numeric matrix or data frame. The first two columns are used as
#'   input variables \code{X1} and \code{X2}.
#' @param args A named list of function arguments. Currently unused; kept for
#'   interface consistency across latent functions.
#'
#' @return A numeric vector of latent values.
#' @export
h4 <- function(X, args = list()) {
  
  # [한글 주석]
  # X1과 sin(pi * X2)의 비선형 상호작용
  X1 <- X[, 1]
  X2 <- X[, 2]
  
  return(X1 * sin(pi * X2))
}

attr(h4, "input_dim") <- 2
attr(h4, "description") <- "Nonlinear function: X1 * sin(pi * X2)"
attr(h4, "args") <- list()
attr(h4, "args_default") <- list()


#' h5: Threshold-based step function
#'
#' Computes a binary latent value based on whether the sum of the first two input
#' variables exceeds a threshold:
#' \deqn{h_5(X) = I(X_1 + X_2 > threshold)}
#'
#' @param X Numeric matrix or data frame. The first two columns are used as
#'   input variables \code{X1} and \code{X2}.
#' @param args A named list of function arguments:
#'   \describe{
#'     \item{threshold}{Threshold value for the step function. Default is 0.}
#'   }
#'
#' @return A numeric vector taking values 0 or 1.
#' @export
h5 <- function(X, args = list(threshold = 0)) {
  
  # [한글 주석]
  # X1 + X2가 threshold를 넘으면 1, 아니면 0
  X1 <- X[, 1]
  X2 <- X[, 2]
  
  return(as.numeric(X1 + X2 > args$threshold))
}

attr(h5, "input_dim") <- 2
attr(h5, "description") <- "Step function: 1 if X1 + X2 > threshold, else 0"
attr(h5, "args") <- list(
  threshold = "Threshold for step (default = 0)"
)
attr(h5, "args_default") <- list(
  threshold = 0
)

#' g: Quadratic output function with linear and interaction terms
#'
#' Computes an output value from latent variables using quadratic, linear,
#' and pairwise interaction terms:
#' \deqn{
#' g(Z) = \sum_i a_i Z_i^2 + \sum_i b_i Z_i + \sum_{i<j} d_{ij} Z_i Z_j + c
#' }
#'
#' @param Z Numeric matrix or data frame whose columns represent latent variables.
#'   Each row corresponds to one sample. A numeric vector is also allowed for
#'   a single observation.
#' @param args A named list of function arguments:
#'   \describe{
#'     \item{a}{Numeric vector of quadratic coefficients for \code{Z_i^2}.}
#'     \item{b}{Numeric vector of linear coefficients for \code{Z_i}.}
#'     \item{interaction}{Square matrix of pairwise interaction coefficients.}
#'     \item{c}{Constant offset term.}
#'   }
#'
#' @return A numeric vector of output values, or a scalar if \code{Z} is a vector.
#' @export
g <- function(Z, args = list(
  a = c(1, 1, 1, 1),
  b = c(0, 0, 0, 0),
  interaction = matrix(0, 4, 4),
  c = 0
)) {
  
  # [한글 주석]
  # Z가 벡터로 들어오면 1행짜리 행렬로 바꿔서 일관되게 처리
  if (is.vector(Z)) {
    Z <- matrix(Z, nrow = 1)
  }
  
  Z <- as.matrix(Z)
  d <- ncol(Z)
  
  # [한글 주석]
  # 차원 일치 여부 확인
  if (length(args$a) != d) {
    stop("Length of 'a' must match number of Z columns.")
  }
  if (length(args$b) != d) {
    stop("Length of 'b' must match number of Z columns.")
  }
  if (!all(dim(args$interaction) == c(d, d))) {
    stop("interaction must be a square matrix of dimension (d x d).")
  }
  
  # [한글 주석]
  # Quadratic term: sum_i a_i * Z_i^2
  quad_term <- rowSums(sweep(Z^2, 2, args$a, `*`))
  
  # [한글 주석]
  # Linear term: sum_i b_i * Z_i
  linear_term <- rowSums(sweep(Z, 2, args$b, `*`))
  
  # [한글 주석]
  # Interaction term: sum_{i<j} d_ij * Z_i * Z_j
  interaction_term <- rep(0, nrow(Z))
  for (i in 1:(d - 1)) {
    for (j in (i + 1):d) {
      interaction_term <- interaction_term +
        args$interaction[i, j] * Z[, i] * Z[, j]
    }
  }
  
  out <- quad_term + linear_term + interaction_term + args$c
  
  # [한글 주석]
  # 입력이 벡터였던 경우 scalar로 반환
  if (nrow(Z) == 1) {
    return(as.numeric(out))
  }
  
  return(out)
}

attr(g, "input_dim") <- 4
attr(g, "description") <- paste(
  "Quadratic + Linear + Interaction:",
  "sum_i a_i Z_i^2 + sum_i b_i Z_i + sum_{i<j} d_ij Z_i Z_j + c"
)
attr(g, "args") <- list(
  a = "Numeric vector for Z_i^2 coefficients (default = c(1,1,1,1))",
  b = "Numeric vector for Z_i coefficients (default = c(0,0,0,0))",
  interaction = "Square matrix of interaction coefficients (default = 0 matrix)",
  c = "Constant offset (default = 0)"
)
attr(g, "args_default") <- list(
  a = c(1, 1, 1, 1),
  b = c(0, 0, 0, 0),
  interaction = matrix(0, 4, 4),
  c = 0
)