source("R/generate_data_amogp.R")

sim <- simulate_amogp_data(
  n = 40,
  P = 8,
  R = 3,
  roi_dim = c(5, 4),
  scenario = 1
)

source("R/AMOGP.R")

splits <- split_amogp_data(
  data = sim$data,
  train_frac = 0.5,
  seed = 100
)

fit <- run_amogp_pipeline(
  data = splits$train,
  test_data = splits$test,
  logs_metrics_dir = "results/run_test",
  dim0 = 6,
  stage1_iter = 5000,
  stage1_burn_in = 3000,
  stage2_n_mcmc = 2000,
  stage2_burn_in = 1000,
  stage2_thin = 5,
  stage2_n_keep_use = 200,
  n_cores = 6
)