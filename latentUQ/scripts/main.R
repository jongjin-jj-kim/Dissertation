# scripts/main.R

# --------------------------------------------------
# Main script for running the full latentUQ pipeline
# --------------------------------------------------

# [한글 주석]
# 이 스크립트는 package 함수들을 조합해서
# 전체 실험 파이프라인을 한 번에 실행하는 역할만 담당한다.
# 개별 함수 정의는 모두 package의 R/ 폴더 안에 있어야 한다.

# [한글 주석]
# 주의:
# 이 스크립트는 latentUQ package root에서 아래처럼 실행하는 것을 가정한다.
# devtools::load_all()
# source("scripts/main.R")

# --------------------------------------------------
# Study 1
# --------------------------------------------------

config1 <- load_config("inst/config/scenarios/scenario1_independent.yaml",
                       "inst/config/experiments/dev_run.yaml")

run_experiment(config1)

# --------------------------------------------------
# Study 2
# --------------------------------------------------

config2 <- load_config("config/scenarios/scenario2_dynamic_control.yaml",
                       "config/experiments/dev_run.yaml")

run_experiment(config2)

# --------------------------------------------------
# 1. Data generation
# --------------------------------------------------

# [한글 주석]
# config에 정의된 scenario와 experiment 설정에 따라
# 입력 X, latent Z, output W를 한 번에 생성한다.
data_obj <- run_data_generation(config1)

X_data <- data_obj$X
Z_data <- data_obj$Z
W_data <- data_obj$W

# --------------------------------------------------
# 2. Layer 1 fitting
# --------------------------------------------------

# [한글 주석]
# Layer 1은 X -> Z surrogate fitting 단계이다.
fit_layer1_result <- fit_layer1(
  X = X_data$train$data,
  Z = Z_data$train
)

# --------------------------------------------------
# 3. Layer 1 prediction
# --------------------------------------------------

# [한글 주석]
# test 입력에 대해 latent prediction을 수행한다.
layer1_pred <- predict_layer1(
  model  = fit_layer1_result,
  X_test = X_data$test,
  Z_test = Z_data$test
)

# --------------------------------------------------
# 4. Layer 2 fitting
# --------------------------------------------------

# [한글 주석]
# Layer 2는 latent-to-output mapping을 추정하는 단계이다.
# 현재 fit_best를 직접 넘기고 있는데,
# 나중에는 fit_layer1_result 전체를 넘기는 인터페이스가 더 깔끔할 수 있다.
layer2_fit <- fit_layer2(
  W_train    = W_data$train,
  layer1_fit = fit_layer1_result$fit_best,
  config     = config
)

# --------------------------------------------------
# 5. Layer 2 prediction
# --------------------------------------------------

# [한글 주석]
# Layer 1의 예측 결과를 이용해 최종 output prediction을 생성한다.
layer2_pred <- predict_layer2(
  layer2_fit          = layer2_fit,
  Z_pred_uncalibrated = layer1_pred$preds$uncalibrated,
  Z_pred_calibrated   = layer1_pred$preds$calibrated,
  Z_pred_obs_only     = layer1_pred$preds$obs_only,
  X_test              = X_data$test,
  use_posterior       = TRUE,
  ci                  = c(0.05, 0.95)
)

# --------------------------------------------------
# 6. Evaluation
# --------------------------------------------------

# [한글 주석]
# 최종 예측 결과와 true output을 비교해서 metric을 계산한다.
# 아직 run_evaluation()이 없다면 나중에 이 부분을 함수로 감싸면 된다.
# 예:
# metrics <- run_evaluation(
#   W_true      = W_data$test,
#   layer1_pred = layer1_pred,
#   layer2_pred = layer2_pred,
#   config      = config
# )

# --------------------------------------------------
# 7. Optional diagnostics / plots
# --------------------------------------------------

# [한글 주석]
# 아래 plot들은 exploratory analysis 용도이므로
# main에 두기보다 plotting script로 분리하는 것이 좋다.

# plot_input_grid(X_data)
# plot_latent_2x2(X_data$train, Z_data$train)
# plot_latent_fit_metrics(fit_layer1_result)
# table_latent_fit_metrics(fit_layer1_result)
# plot_latent_fit_comparison(Z_data$train, fit_layer1_result)

# --------------------------------------------------
# 8. Optional save outputs
# --------------------------------------------------

# [한글 주석]
# 결과 저장 함수가 준비되면 아래처럼 일괄 저장 가능
# save_experiment_outputs(
#   X_data            = X_data,
#   Z_data            = Z_data,
#   W_data            = W_data,
#   fit_layer1_result = fit_layer1_result,
#   layer1_pred       = layer1_pred,
#   layer2_fit        = layer2_fit,
#   layer2_pred       = layer2_pred,
#   config            = config
# )
