# AMO-GP: Additive Multi-Object Gaussian Process

This repository provides a fully self-contained implementation of the Additive Multi-Object Gaussian Process (AMO-GP) model for joint analysis of network and spatial data.

*Paper: Additive Nonparametric Regression with Spatial and Network Objects*

## Install Dependencies

``` r
install.packages(c(
  "MASS",
  "mvtnorm",
  "invgamma",
  "rdist",
  "fields",
  "doParallel",
  "foreach",
  "doRNG",
  "expm"
))
```

## Data format

``` r
data <- list(
  Y = Y,
  A = A,
  G = G,
  W = W,
  coords = coords,
  subnetwork_ids = ids
)
```

where the components are:

-   Y: list of P matrices (n x V_p)
-   A: list of n matrices (P x P)
-   G, W: lists of P matrices (n x V_p)
-   coords: list of P matrices (V_p x d)
-   subnetwork_ids: length P

## Simulate synthetic datasets

To simulate data use the `simulate_amogp_data()` function in `R/generate_data_amogp.R`. The code is capable of generating data from the four simulation scenarios in the paper. The data will be formatted as above.

``` r
source("R/generate_data_amogp.R")

sim <- simulate_amogp_data(
  n = 30,
  P = 8,
  R = 3,
  roi_dim = c(2,2,3),
  scenario = 1
)
```

#### Arguments of `simulate_amogp_data()`

-   n: number of subjects
-   P: number of subnetworks
-   R: latent dimension used to generate network structure
-   sigma2_edge: variance of noise in the network adjacency matrices
-   roi_dim: vector specifying ROI grid dimensions; total ROIs per subnetwork equals the product of this vector
-   scenario: simulation scenario (1, 2, 3, or 4)
-   sigma2_N: variance parameter for the network Gaussian Process
-   sigma2_G: variance parameter for the first spatial covariate GP
-   sigma2_W: variance parameter for the second spatial covariate GP
-   theta_N: length-scale parameter for the network GP
-   theta_G: length-scale parameter for the first spatial GP
-   theta_W: length-scale parameter for the second spatial GP
-   tau2: variance of observation noise
-   rho: interaction strength parameter in scenario 4
-   seed_stage1: random seed for generating network data
-   seed_stage2: random seed for generating Stage 2 data
-   subnetwork_ids: optional vector of subnetwork labels
-   save_file: optional file path; if provided, simulated data and metadata are saved to disk

## Split data into Train and Test

To split data into training and testing subsets, use the `split_amogp_data()` function in the `R/AMOGP.R` file:

``` r
source("R/AMOGP.R")

splits <- split_amogp_data(
  data = sim$data,
  train_frac = 0.8,
  seed = 100
)
```

## Fit the AMO-GP model on the data

The `R/AMOGP.R` file contains the `run_amogp_pipeline()` function which fits the model and returns results. It can additionally take in a test dataset.

``` r
fit <- run_amogp_pipeline(
  data = splits$train,
  test_data = splits$test,
  logs_metrics_dir = "results/run01",
  dim0 = 3,
  stage1_iter = 5000,
  stage1_burn_in = 3000,
  stage2_n_mcmc = 2000,
  stage2_burn_in = 1000,
  stage2_thin = 5,
  stage2_n_keep_use = 200,
  n_cores = 4
)
```

#### Arguments of `run_amogp_pipeline()`

-   data: list containing Y, A, G, W, coords, subnetwork_ids; this is the training dataset, which must have the format described.
-   logs_metrics_dir: directory path where logs, metrics, and fit objects will be saved
-   test_data: optional list in the same format as data; if provided, test metrics are computed
-   dim0: latent dimension for Stage 1 network embedding
-   stage1_iter: total number of MCMC iterations for Stage 1
-   stage1_burn_in: number of burn-in iterations for Stage 1
-   stage2_n_mcmc: total number of MCMC iterations for Stage 2
-   stage2_burn_in: number of burn-in iterations for Stage 2
-   stage2_thin: thinning interval for Stage 2 MCMC samples
-   stage2_n_keep_use: number of posterior samples retained for prediction and metrics
-   seed: random seed for reproducibility
-   n_cores: number of CPU cores used for parallel Stage 2 fitting
-   verbose: logical flag controlling printed output during fitting
-   save_fit: logical flag indicating whether to save the fitted object to disk
-   fit_file_name: filename for saving the fitted object
-   metrics_file_name: filename for saving the metrics CSV
-   log_file_name: filename for saving the log file

#### Output List

The function returns a list called out with the following components:

-   train_data: The input training dataset (same structure as provided in the data argument).

-   test_data: The input test dataset if provided; otherwise NULL.

-   has_test: Logical flag indicating whether test data was supplied.

-   dim0: Latent dimension used in Stage 1.

-   stage1_iter: Number of MCMC iterations used in Stage 1.

-   stage1_burn_in: Number of burn-in iterations used in Stage 1.

-   stage2_n_mcmc: Number of MCMC iterations used in Stage 2.

-   stage2_burn_in: Number of burn-in iterations used in Stage 2.

-   stage2_thin: Thinning interval used in Stage 2.

-   stage2_n_keep_use: Number of posterior samples retained for prediction and metric computation.

-   seed: Random seed used for the run.

-   n_cores: Number of cores used for parallel computation.

-   uhat_train_list: List of length P (number of subnetworks). Each element is an n × dim0 matrix of latent coordinates from Stage 1 for the training data.

-   uhat_test_list: Same as above but for test data, if provided; otherwise NULL.

-   stage2_results: List of length P. Each element contains the full Stage 2 fit for a subnetwork on the training data. Each fit object typically includes:

    -   posterior samples of model parameters
    -   posterior samples of latent functions
    -   predictive summaries
    -   stored MCMC draws (store_theta, etc.)
    -   posterior mean estimates of coefficients (e.g., beta_mean_p_g, beta_mean_p_w)
    -   in-sample predictive metrics

-   stage2_test_results: List of length P. Each element contains test-set prediction results for the corresponding subnetwork. Includes:

    -   predictive draws (opp_mat)
    -   predicted mean response
    -   GP-based network effect for test subjects
    -   computed predictive metrics for test data

If no test data is provided, this is empty or NULL.

-   metrics: A data frame combining results across all subnetworks and samples. Each row corresponds to one subnetwork and one sample type (train or test). Columns include:
    -   subnetwork: identifier for the subnetwork
    -   sample: “train” or “test”
    -   status: “OK” or “ERROR”
    -   g_model: sum of squared prediction errors
    -   p_model: predictive variance (uncertainty term)
    -   d_model: total predictive loss (g_model + p_model)
    -   coverage: empirical coverage probability of prediction intervals
    -   CI: average length of prediction intervals
    -   R2: coefficient of determination
    -   runtime_sec: runtime for that subnetwork
    -   error_message: populated if an error occurred

#### Output Files

Additionally creates files containing running logs and metrics at `logs_metrics_dir`:

-   the training/test metrics in a file named `AMOGP_metrics.csv` by default
-   the running logs named `AMOGP_log.txt` by default
-   the output list as `.RData` file, named `AMOGP_fit.RData` by default
