################################################################################
## generate_data_amogp.R
##
## Simulated data generator for AMO-GP.
##
## This file generates a single object named `data` in the format expected by
## run_amogp_pipeline() in AMOGP.R:
##
##   data <- list(
##     Y = Y,
##     A = A,
##     G = G,
##     W = W,
##     coords = coords,
##     subnetwork_ids = subnetwork_ids
##   )
##
## The function also returns `truth` and `meta` for simulation evaluation.
################################################################################

required_pkgs <- c("MASS", "rdist")
missing_pkgs <- required_pkgs[!required_pkgs %in% rownames(installed.packages())]

if (length(missing_pkgs) > 0) {
  stop("Missing required packages: ", paste(missing_pkgs, collapse = ", "))
}

################################################################################
## Stage 1: generate subject-specific adjacency matrices
################################################################################

simulate_stage1_network <- function(
    n = 100,
    P = 50,
    R = 3,
    sigma2_edge = 0.01,
    seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  
  if (n < 2) stop("n must be at least 2.")
  if (P < 2) stop("P must be at least 2.")
  if (R < 1) stop("R must be at least 1.")
  if (sigma2_edge <= 0) stop("sigma2_edge must be positive.")
  
  A_array <- array(0, dim = c(n, P, P))
  mu <- rnorm(n)
  U <- array(rnorm(n * P * R), dim = c(n, P, R))
  
  for (i in seq_len(n)) {
    for (p in seq_len(P - 1)) {
      for (q in (p + 1):P) {
        edge_mean <- mu[i] + sum(U[i, p, ] * U[i, q, ])
        A_array[i, p, q] <- edge_mean + rnorm(1, sd = sqrt(sigma2_edge))
        A_array[i, q, p] <- A_array[i, p, q]
      }
    }
  }
  
  A_list <- lapply(seq_len(n), function(i) A_array[i, , ])
  
  subject_names <- paste0("subject", seq_len(n))
  subnetwork_ids <- paste0("subnetwork_", seq_len(P))
  
  names(A_list) <- subject_names
  
  for (i in seq_len(n)) {
    rownames(A_list[[i]]) <- subnetwork_ids
    colnames(A_list[[i]]) <- subnetwork_ids
  }
  
  list(
    A = A_list,
    A_array = A_array,
    mu = mu,
    U = U
  )
}

################################################################################
## Stage 2: generate one subnetwork response and covariates
################################################################################

simulate_stage2_subnetwork <- function(
    U_p,
    roi_dim = c(2, 2, 3),
    scenario = 1,
    sigma2_N = 3,
    sigma2_G = 3,
    sigma2_W = 2,
    theta_N = 6,
    theta_G = 8,
    theta_W = 5,
    tau2 = 0.01,
    rho = 0.3,
    seed = NULL
) {
  if (!is.null(seed)) set.seed(seed)
  
  if (!is.matrix(U_p)) stop("U_p must be a matrix.")
  if (!is.numeric(roi_dim) || length(roi_dim) < 1 || any(roi_dim < 1)) {
    stop("roi_dim must be a positive numeric vector, e.g. c(2, 2, 3).")
  }
  
  roi_dim <- as.integer(roi_dim)
  V_p <- prod(roi_dim)
  
  if (V_p < 2) stop("prod(roi_dim) must be at least 2.")
  if (!scenario %in% c(1, 2, 3, 4)) stop("scenario must be 1, 2, 3, or 4.")
  if (tau2 <= 0) stop("tau2 must be positive.")
  if (sigma2_N <= 0 || sigma2_G <= 0 || sigma2_W <= 0) {
    stop("sigma2_N, sigma2_G, and sigma2_W must be positive.")
  }
  
  n <- nrow(U_p)
  
  coord_list <- lapply(roi_dim, function(m) runif(m, 0, 10))
  coords_p <- as.matrix(expand.grid(coord_list))
  
  if (nrow(coords_p) != V_p) {
    stop("Internal error: generated coordinates do not match prod(roi_dim).")
  }
  
  D_s <- rdist::pdist(coords_p)
  D_u <- rdist::pdist(U_p)
  
  Sigma_G <- sigma2_G * exp(-theta_G * D_s)
  Sigma_W <- sigma2_W * exp(-theta_W * D_s)
  
  beta_G <- MASS::mvrnorm(1, rep(0, V_p), Sigma_G)
  beta_W <- MASS::mvrnorm(1, rep(0, V_p), Sigma_W)
  
  if (scenario %in% c(1, 3, 4)) {
    Sigma_N <- sigma2_N * exp(-theta_N * D_u)
    f_N <- MASS::mvrnorm(1, rep(0, n), Sigma_N)
  } else {
    f_N <- rowSums(sin(U_p))
  }
  
  G_p <- matrix(rnorm(n * V_p), nrow = n, ncol = V_p)
  W_p <- matrix(rnorm(n * V_p), nrow = n, ncol = V_p)
  
  network_main <- matrix(rep(f_N, each = V_p), nrow = n, ncol = V_p, byrow = TRUE)
  g_main <- sweep(G_p, 2, beta_G, `*`)
  w_main <- sweep(W_p, 2, beta_W, `*`)
  
  if (scenario %in% c(1, 2, 4)) {
    epsilon <- matrix(rnorm(n * V_p, sd = sqrt(tau2)), nrow = n, ncol = V_p)
  } else {
    epsilon <- matrix(
      sqrt(tau2) * rt(n * V_p, df = 3) / sqrt(3),
      nrow = n,
      ncol = V_p
    )
  }
  
  if (scenario %in% c(1, 2, 3)) {
    Y_p <- network_main + g_main + w_main + epsilon
  } else {
    interaction_term <- rho * network_main * g_main
    Y_p <- network_main + g_main + w_main + interaction_term + epsilon
  }
  
  roi_names <- paste0("roi", seq_len(V_p))
  subject_names <- paste0("subject", seq_len(n))
  
  rownames(Y_p) <- subject_names
  rownames(G_p) <- subject_names
  rownames(W_p) <- subject_names
  
  colnames(Y_p) <- roi_names
  colnames(G_p) <- roi_names
  colnames(W_p) <- roi_names
  rownames(coords_p) <- roi_names
  
  list(
    Y = Y_p,
    G = G_p,
    W = W_p,
    coords = coords_p,
    truth = list(
      f_N = f_N,
      beta_G = beta_G,
      beta_W = beta_W,
      rho = if (scenario == 4) rho else NULL
    )
  )
}

################################################################################
## Overall generator in AMO-GP input format
################################################################################

simulate_amogp_data <- function(
    n = 100,
    P = 50,
    R = 3,
    sigma2_edge = 0.01,
    roi_dim = c(2, 2, 3),
    scenario = 1,
    sigma2_N = 3,
    sigma2_G = 3,
    sigma2_W = 2,
    theta_N = 6,
    theta_G = 8,
    theta_W = 5,
    tau2 = 0.01,
    rho = 0.3,
    seed_stage1 = 100,
    seed_stage2 = 200,
    subnetwork_ids = NULL,
    save_file = NULL
) {
  if (is.null(subnetwork_ids)) {
    subnetwork_ids <- paste0("subnetwork_", seq_len(P))
  }
  
  if (length(subnetwork_ids) != P) {
    stop("length(subnetwork_ids) must equal P.")
  }
  
  if (!is.numeric(roi_dim) || length(roi_dim) < 1 || any(roi_dim < 1)) {
    stop("roi_dim must be a positive numeric vector, e.g. c(2, 2, 3).")
  }
  
  roi_dim <- as.integer(roi_dim)
  
  stage1 <- simulate_stage1_network(
    n = n,
    P = P,
    R = R,
    sigma2_edge = sigma2_edge,
    seed = seed_stage1
  )
  
  if (!is.null(seed_stage2)) {
    set.seed(seed_stage2)
    stage2_seeds <- sample.int(.Machine$integer.max, P)
  } else {
    stage2_seeds <- rep(NA_integer_, P)
  }
  
  Y <- vector("list", P)
  G <- vector("list", P)
  W <- vector("list", P)
  coords <- vector("list", P)
  stage2_truth <- vector("list", P)
  
  names(Y) <- subnetwork_ids
  names(G) <- subnetwork_ids
  names(W) <- subnetwork_ids
  names(coords) <- subnetwork_ids
  names(stage2_truth) <- subnetwork_ids
  
  for (p in seq_len(P)) {
    U_p <- stage1$U[, p, , drop = FALSE]
    dim(U_p) <- c(n, R)
    rownames(U_p) <- paste0("subject", seq_len(n))
    
    sub_seed <- if (is.na(stage2_seeds[p])) NULL else stage2_seeds[p]
    
    sim_p <- simulate_stage2_subnetwork(
      U_p = U_p,
      roi_dim = roi_dim,
      scenario = scenario,
      sigma2_N = sigma2_N,
      sigma2_G = sigma2_G,
      sigma2_W = sigma2_W,
      theta_N = theta_N,
      theta_G = theta_G,
      theta_W = theta_W,
      tau2 = tau2,
      rho = rho,
      seed = sub_seed
    )
    
    Y[[p]] <- sim_p$Y
    G[[p]] <- sim_p$G
    W[[p]] <- sim_p$W
    coords[[p]] <- sim_p$coords
    stage2_truth[[p]] <- sim_p$truth
  }
  
  data <- list(
    Y = Y,
    A = stage1$A,
    G = G,
    W = W,
    coords = coords,
    subnetwork_ids = subnetwork_ids
  )
  
  truth <- list(
    mu = stage1$mu,
    U = stage1$U,
    A_array = stage1$A_array,
    stage2 = stage2_truth,
    stage2_seeds = stage2_seeds
  )
  
  meta <- list(
    n = n,
    P = P,
    R = R,
    scenario = scenario,
    sigma2_edge = sigma2_edge,
    roi_dim = roi_dim,
    n_roi = prod(roi_dim),
    sigma2_N = sigma2_N,
    sigma2_G = sigma2_G,
    sigma2_W = sigma2_W,
    theta_N = theta_N,
    theta_G = theta_G,
    theta_W = theta_W,
    tau2 = tau2,
    rho = if (scenario == 4) rho else NULL,
    seed_stage1 = seed_stage1,
    seed_stage2 = seed_stage2
  )
  
  out <- list(
    data = data,
    truth = truth,
    meta = meta
  )
  
  if (!is.null(save_file)) {
    
    ext <- tools::file_ext(save_file)
    
    if (tolower(ext) == "rds") {
      saveRDS(out, file = save_file)
      
    } else if (ext == "RData" || tolower(ext) == "rda") {
      save(out, file = save_file)
      
    } else {
      stop("save_file must end with .rds, .RData, or .rda")
    }
  }
  
  return(out)
}