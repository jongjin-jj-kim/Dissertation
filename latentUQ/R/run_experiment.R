#' Run full experiment pipeline
#'
#' @param config A list containing scenario and experiment settings
#' @return A list of evaluation results
#' @export
run_experiment <- function(config) {

  # [한글 주석]
  # 실험의 재현성을 확보하기 위해 random seed를 고정한다.
  # 동일한 config로 실행 시 동일한 결과가 나오도록 하기 위함
  set.seed(config$experiment$seed)

  # [한글 주석]
  # 데이터 생성 단계
  # - 입력 변수 X 생성
  # - latent 변수 Z 생성 (true system 기반)
  # - 출력 W 생성
  # scenario 설정(config$scenario)에 따라 데이터 구조가 결정됨
  data <- run_data_generation(config)

  # [한글 주석]
  # 모델 학습 단계
  # - Layer 1: X → Z (latent approximation, 예: PCE)
  # - Layer 2: Z → W (output mapping, 예: polynomial regression)
  # experiment 설정(config$experiment)에 따라 모델 옵션 및 하이퍼파라미터가 결정됨
  fit  <- run_fit_model(config, data)

  # [한글 주석]
  # 평가 단계
  # - 예측 성능 평가 (예: MSE, KL divergence 등)
  # - true latent / output과 비교하여 모델 성능 측정
  # - 필요 시 test set 기반 평가 수행
  res  <- run_evaluate_model(config, fit, data)

  # [한글 주석]
  # 최종 결과 반환
  # 이후 scenario 간 비교 또는 결과 저장/시각화에 활용
  return(res)
}