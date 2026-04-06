#' Load configuration from YAML files
#'
#' @param scenario_file Path to scenario YAML (inside package)
#' @param experiment_file Path to experiment YAML (inside package)
#' @param package Package name (default: "latentUQ")
#'
#' @return A list containing scenario and experiment configs
#' @export
load_config <- function(
  scenario_file,
  experiment_file,
  package = NULL
) {

  if (is.null(package)) {
    # [한글 주석]
    # 개발 환경: 그냥 로컬 경로 사용
    scenario_path <- scenario_file
    experiment_path <- experiment_file
  } else {
    # [한글 주석]
    # 패키지 설치 후: system.file 사용
    scenario_path <- system.file(scenario_file, package = package)
    experiment_path <- system.file(experiment_file, package = package)
  }

  # [한글 주석]
  # 파일 존재 여부 체크 (디버깅용 중요)
  if (scenario_path == "") {
    stop("Scenario file not found in package.")
  }
  if (experiment_path == "") {
    stop("Experiment file not found in package.")
  }

  # [한글 주석]
  # YAML 파일 읽기
  scenario_cfg <- yaml::read_yaml(scenario_path)
  experiment_cfg <- yaml::read_yaml(experiment_path)

  # [한글 주석]
  # config 통합
  config <- list(
    scenario   = scenario_cfg,
    experiment = experiment_cfg
  )

  return(config)
}

#' Print a latentUQ object
#'
#' @param x A latentUQ object
#' @param ... Additional arguments
#' @export
print.latentUQ <- function(x, ...) {

  cat("=== latentUQ object ===\n\n")

  # split 정보
  splits <- names(x$data$X)
  cat("Splits:", paste(splits, collapse = ", "), "\n")

  # input dimension
  X_train <- x$data$X[[splits[1]]]$data
  cat("Input dimension:", ncol(X_train), "\n")

  # latent dimension
  Z_train <- x$data$Z[[splits[1]]]
  cat("Latent variables:", paste(names(Z_train), collapse = ", "), "\n")

  # sample size
  cat("Train size:", nrow(x$data$X$train$data), "\n")
  cat("Test size:", nrow(x$data$X$test$data), "\n")

  # sensor 정보
  if (!is.null(x$config$scenario$fidelity)) {
    cat("Sensors:", paste(names(x$config$scenario$fidelity$shape), collapse = ", "), "\n")
  }

  invisible(x)
}

