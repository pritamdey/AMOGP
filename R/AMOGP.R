################################################################################
################################################################################
################################################################################
######################## AMO-GP general pipeline ###############################
################################################################################
################################################################################
################################################################################

required_pkgs <- c("doParallel", "foreach", "MASS", "mvtnorm", "invgamma", "rdist", "expm", "doRNG", "fields")
missing_pkgs <- required_pkgs[!required_pkgs %in% rownames(installed.packages())]
if (length(missing_pkgs) > 0) {
  stop("Missing required packages: ", paste(missing_pkgs, collapse = ", "))
}

invisible(lapply(required_pkgs, library, character.only = TRUE))


################################################################################
################################################################################
################################################################################
########################### AMO-GP: STAGE 1 ####################################
################################################################################
################################################################################
################################################################################

AMO_stage1 <- function(
    amat,              # observed adjacency array: n x P x P
    dim0,              # latent dimension R
    iter = 5000,
    burn_in = 3000,
    alpha_u = 1,       # IG prior shape for sigma_u^2
    beta_u  = 1,       # IG prior scale for sigma_u^2
    seed = 100,
    verbose = FALSE,
    print_every = 500
) {
  # -----------------------------------------------------------------------------
  # Stage 1 latent network model for AMO-GP
  #
  # Paper notation:
  #   a_{i,(p,p')} = mu_i + u_tilde_{i,p}^T u_tilde_{i,p'} + epsilon_{i,(p,p')}
  #   epsilon_{i,(p,p')} ~ N(0, sigma_u_sq)
  #   u_tilde_{i,p} ~ N(0, I_R)
  #   sigma_u_sq ~ IG(alpha_u, beta_u)
  #
  # -----------------------------------------------------------------------------
  
  # ---------------------------------------------------------------------------
  # RNG seed for reproducibility
  # ---------------------------------------------------------------------------
  if (!is.null(seed)) set.seed(seed)
  
  # ---------------------------------------------------------------------------
  # Burn-in bookkeeping
  # ---------------------------------------------------------------------------
  burn_ref  <- burn_in + 1
  keep_from <- burn_in + 2
  keep_to   <- iter + 1
  
  # ---------------------------------------------------------------------------
  # Basic dimensions
  #
  # n0  = number of subjects
  # roi = number of nodes/subnetworks P
  # rr  = number of undirected edges P(P-1)/2
  # ---------------------------------------------------------------------------
  n0  <- dim(amat)[1]
  roi <- dim(amat)[2]
  rr  <- roi * (roi - 1) / 2
  
  # ---------------------------------------------------------------------------
  # Cached helper objects
  # ---------------------------------------------------------------------------
  ones_roi_minus_1 <- rep(1, roi - 1)
  I_R <- diag(dim0)
  upper_idx <- upper.tri(matrix(0, roi, roi), diag = FALSE)
  
  # ---------------------------------------------------------------------------
  # For each subject i, extract the upper-triangular entries of A_i and stack them
  # into one long vector: a = (a_1^T, ..., a_n^T)^T
  # ---------------------------------------------------------------------------
  a <- numeric(n0 * rr)
  for (i in 1:n0) {
    idx_i <- ((i - 1) * rr + 1):(i * rr)
    a[idx_i] <- amat[i, , ][upper_idx]
  }
  
  # ---------------------------------------------------------------------------
  # Parameter initialization
  #
  # mu_i: subject-specific intercepts
  # u_tilde: latent node positions, dimension n x P x R
  # sigma_u_sq: edge-level Gaussian noise variance
  # ---------------------------------------------------------------------------
  mu_i <- rnorm(n0)
  u_tilde <- array(rnorm(n0 * roi * dim0), dim = c(n0, roi, dim0))
  sigma_u_sq <- 1
  
  # ---------------------------------------------------------------------------
  # Build stacked latent inner-product vector w
  #
  # ---------------------------------------------------------------------------
  w <- numeric(n0 * rr)
  for (i in 1:n0) {
    idx_i <- ((i - 1) * rr + 1):(i * rr)
    w[idx_i] <- tcrossprod(u_tilde[i, , ])[upper_idx]
  }
  
  # ---------------------------------------------------------------------------
  # Storage for all latent draws
  # ---------------------------------------------------------------------------
  ucit <- array(0, dim = c(iter + 1, n0, roi, dim0))
  ucit[1, , , ] <- u_tilde
  
  # ---------------------------------------------------------------------------
  # Precompute node-wise observed edge vectors a_{i,p}
  #
  # For subject i and node p:
  #   aik[i, p, ] = observed edges from node p to all other nodes
  #
  # ---------------------------------------------------------------------------
  aik <- array(0, dim = c(n0, roi, roi - 1))
  for (i in 1:n0) {
    for (p in 1:roi) {
      aik[i, p, ] <- amat[i, p, -p]
    }
  }
  
  # ===========================================================================
  # Gibbs sampler
  # ===========================================================================
  for (count in 2:(iter + 1)) {
    
    # -------------------------------------------------------------------------
    # Block 1: Update mu_i for each subject
    #
    # Supplement formula:
    #   mu_i | a_i, w_i, sigma_u_sq ~ N( mean(a_i - w_i), sigma_u_sq / rr )
    #
    # Here rr = P(P-1)/2 is the number of edges per subject.
    # -------------------------------------------------------------------------
    sd_mu_i <- sqrt(sigma_u_sq / rr)
    
    for (i in 1:n0) {
      idx_i <- ((i - 1) * rr + 1):(i * rr)
      mu_i[i] <- rnorm(1, mean = mean(a[idx_i] - w[idx_i]), sd = sd_mu_i)
    }
    
    # -------------------------------------------------------------------------
    # Block 2: Update sigma_u_sq
    #
    # Residual vector:
    #   a - mu - w
    #
    # Supplement formula:
    #   sigma_u_sq | a, w, mu ~ IG( alpha_u + n*rr/2,
    #                               beta_u + ||a - mu - w||^2 / 2 )
    #
    # rep(mu_i, each = rr) constructs the stacked intercept vector
    #   (mu_1 1_rr^T, ..., mu_n 1_rr^T)^T.
    # -------------------------------------------------------------------------
    residual_vec <- a - rep(mu_i, each = rr) - w
    
    alpha_u_post = alpha_u + n0 * rr / 2
    beta_u_post = beta_u + c(crossprod(residual_vec)) / 2
    sigma_u_sq <- invgamma::rinvgamma(1, shape = alpha_u_post, scale = beta_u_post)
    
    # -------------------------------------------------------------------------
    # Block 3: Update latent node vectors u_tilde_{i,p}
    #
    # For each subject i and node p, write:
    #   a_{i,p} = mu_i * 1 + U_{i,p}^{(-)} u_tilde_{i,p} + error
    #
    # where:
    #   a_{i,p}      = vector of edges incident to node p
    #   U_{i,p}^{(-)} = latent matrix of all other nodes (P-1 x R)
    #
    # Supplement formula:
    #   u_tilde_{i,p} | rest ~ N( eta_{i,p}, Phi_{i,p} )
    # with
    #   Phi_{i,p} = ( I_R + (U_{i,p}^{(-)T} U_{i,p}^{(-)}) / sigma_u_sq )^{-1}
    #   eta_{i,p} = (1/sigma_u_sq) * Phi_{i,p} * U_{i,p}^{(-)T}(a_{i,p} - mu_i 1)
    #
    # -------------------------------------------------------------------------
    for (i in 1:n0) {
      # Local copy of subject i's latent matrix U_i (P x R)
      U_i <- u_tilde[i, , ]
      
      for (p in 1:roi) {
        # ---------------------------------------------------------------------
        # 1. Remove row p from U_i to form U_{i,p}^{(-)}, dimension (P-1) x R
        # 2. Center: a_{i,p} - mu_i * 1
        # 3. Compute b = U_{i,p}^{(-)T} (a_{i,p} - mu_i 1)
        # 4. Posterior precision: Q_{i,p} = I_R + U_{i,p}^{(-)T} U_{i,p}^{(-)} / sigma_u_sq
        # 5. Cholesky factorize Q_{i,p}
        # 6. Posterior mean: eta_{i,p} = Q_{i,p}^{-1} b_i_p / sigma_u_sq using two backsolves
        # 7. z ~ N(0, I_R), then backsolve(chol_Q_i_p, z) ~ N(0, Q^{-1}), then add eta_{i, p}
        # ---------------------------------------------------------------------
        U_i_minus_p <- U_i[-p, , drop = FALSE]
        a_i_p_centered <- aik[i, p, ] - mu_i[i] * ones_roi_minus_1
        b_i_p <- crossprod(U_i_minus_p, a_i_p_centered)
        Q_i_p <- I_R + crossprod(U_i_minus_p) / sigma_u_sq  + 1e-6 * diag(dim0)
        chol_Q_i_p <- chol(Q_i_p)
        tmp_i_p <- backsolve(chol_Q_i_p, b_i_p, transpose = TRUE)
        eta_i_p <- backsolve(chol_Q_i_p, tmp_i_p, transpose = FALSE) / sigma_u_sq
        U_i[p, ] <- as.numeric(eta_i_p + backsolve(chol_Q_i_p, rnorm(dim0),transpose = FALSE))
      }
      u_tilde[i, , ] <- U_i
    }
    
    # -------------------------------------------------------------------------
    # Block 4: Recompute stacked latent inner-product vector w
    # -------------------------------------------------------------------------
    for (i in 1:n0) {
      idx_i <- ((i - 1) * rr + 1):(i * rr)
      w[idx_i] <- tcrossprod(u_tilde[i, , ])[upper_idx]
    }
    
    # -------------------------------------------------------------------------
    # Block 5: Store the current latent draw
    # -------------------------------------------------------------------------
    ucit[count, , , ] <- u_tilde
    
    # -------------------------------------------------------------------------
    # Optional progress printing
    # -------------------------------------------------------------------------
    if (verbose && (count %% print_every == 0 || count == 2 || count == iter + 1)) {
      print(count)
    }
  }
  
  # ===========================================================================
  # Post-processing: Procrustes-style alignment
  #
  # The latent model is invariant under rotations/reflections, so the paper uses
  # a common-orientation alignment before averaging post-burn draws. :contentReference[oaicite:2]{index=2}
  #
  # We preserve the exact indexing structure used before:
  #   zref      = ucit[burn_in + 1, ...]
  #   ucit_keep = ucit[(burn_in + 2):(iter + 1), ...]
  # ===========================================================================
  zref <- ucit[burn_ref, , , ]
  ucit_keep <- ucit[keep_from:keep_to, , , ]
  
  n_keep <- dim(ucit_keep)[1]
  
  for (i in 1:n0) {
    # Reference orientation for subject i
    z0 <- t(zref[i, , ])
    
    for (j in 1:n_keep) {
      z <- t(ucit_keep[j, i, , ])
      
      # Procrustes-style transform
      ztrans <- z0 %*% t(z) %*%
        solve(expm::sqrtm(z %*% t(z0) %*% z0 %*% t(z))) %*% z
      
      ucit_keep[j, i, , ] <- ztrans
    }
  }
  
  muc <- apply(ucit_keep, 2:4, mean)
  
  uhat_list <- list()
  
  for (p in seq_len(roi)) {
    U_p <- muc[, p, , drop = FALSE]
    U_p <- matrix(U_p, nrow = n0, ncol = dim0)
    
    uhat_list[[p]] <- U_p
  }
  
  return(uhat_list)
}




################################################################################
################################################################################
################################################################################
########################### AMO-GP: STAGE 2 ####################################
################################################################################
################################################################################
################################################################################

# ============================================================
# Convert one subnetwork from the general input format to Stage 2 format
# ============================================================

build_stage2_data <- function(data, p, u_p) {
  
  y <- data$Y[[p]]
  x1 <- data$G[[p]]
  x2 <- data$W[[p]]
  s_p <- data$coords[[p]]
  
  n_subject <- nrow(y)
  V_p <- ncol(y)
  
  if (!is.matrix(y)) stop("data$Y[[", p, "]] must be a matrix.")
  if (!is.matrix(x1)) stop("data$G[[", p, "]] must be a matrix.")
  if (!is.matrix(x2)) stop("data$W[[", p, "]] must be a matrix.")
  if (!is.matrix(s_p)) stop("data$coords[[", p, "]] must be a matrix.")
  if (!is.matrix(u_p)) stop("u_p for subnetwork ", p, " must be a matrix.")
  
  if (!all(dim(x1) == dim(y))) {
    stop("data$G[[", p, "]] must have same dimension as data$Y[[", p, "]].")
  }
  
  if (!all(dim(x2) == dim(y))) {
    stop("data$W[[", p, "]] must have same dimension as data$Y[[", p, "]].")
  }
  
  if (nrow(s_p) != V_p) {
    stop("nrow(data$coords[[", p, "]]) must equal ncol(data$Y[[", p, "]]).")
  }
  
  if (nrow(u_p) != n_subject) {
    stop("nrow(u_p) must equal nrow(data$Y[[", p, "]]).")
  }
  
  o_p <- as.numeric(t(y))
  
  G_p <- matrix(0, nrow = n_subject * V_p, ncol = V_p)
  W_p <- matrix(0, nrow = n_subject * V_p, ncol = V_p)
  
  for (i in seq_len(n_subject)) {
    rows_i <- ((i - 1) * V_p + 1):(i * V_p)
    G_p[rows_i, ] <- diag(x1[i, ], nrow = V_p)
    W_p[rows_i, ] <- diag(x2[i, ], nrow = V_p)
  }
  
  list(
    o_p = o_p,
    G_p = G_p,
    W_p = W_p,
    s_p = s_p,
    u_p = u_p
  )
}


stage2_validate_and_prepare_data <- function(data_stage2) {
  required_names <- c("o_p", "G_p", "W_p", "s_p", "u_p")
  missing_names <- setdiff(required_names, names(data_stage2))
  
  if (length(missing_names) > 0) {
    stop(
      "data_stage2 is missing required fields: ",
      paste(missing_names, collapse = ", ")
    )
  }
  
  o_p <- data_stage2$o_p
  G_p <- data_stage2$G_p
  W_p <- data_stage2$W_p
  s_p <- data_stage2$s_p
  u_p <- data_stage2$u_p
  
  if (!is.numeric(o_p)) stop("data_stage2$o_p must be numeric")
  if (!is.matrix(G_p)) stop("data_stage2$G_p must be a matrix")
  if (!is.matrix(W_p)) stop("data_stage2$W_p must be a matrix")
  if (!is.matrix(s_p)) stop("data_stage2$s_p must be a matrix")
  if (!is.matrix(u_p)) stop("data_stage2$u_p must be a matrix")
  
  n_obs <- length(o_p)
  V_p <- nrow(s_p)
  n_subject <- nrow(u_p)
  
  # G_p and W_p must map ROI-level coefficient vectors into observation space
  if (nrow(G_p) != n_obs) stop("nrow(G_p) must equal length(o_p)")
  if (nrow(W_p) != n_obs) stop("nrow(W_p) must equal length(o_p)")
  if (ncol(G_p) != V_p) stop("ncol(G_p) must equal nrow(s_p)")
  if (ncol(W_p) != V_p) stop("ncol(W_p) must equal nrow(s_p)")
  
  # For this model, observations are stacked by subject, each with V_p ROIs
  if (n_obs != n_subject * V_p) {
    stop(
      "length(o_p) must equal nrow(u_p) * nrow(s_p). ",
      "Got length(o_p) = ", n_obs,
      ", nrow(u_p) = ", n_subject,
      ", nrow(s_p) = ", V_p, "."
    )
  }
  

  L_p <- matrix(0, nrow = n_subject * V_p, ncol = n_subject)
  
  for (i in 1:n_subject) {
    L_p[((i - 1) * V_p + 1):(i * V_p), i] <- 1
  }
    
  
  list(
    o_p = o_p,
    G_p = G_p,
    W_p = W_p,
    s_p = s_p,
    u_p = u_p,
    L_p = L_p,
    n_obs = n_obs,
    V_p = V_p,
    n_subject = n_subject
  )
}


stage2_build_covariances <- function(
    theta_vec,
    D_s,
    D_u,
    G_p,
    W_p,
    L_p,
    n_obs
) {
  log_tau_p_sq   <- theta_vec[1]
  log_sigma2_p_g <- theta_vec[2]
  log_sigma2_p_w <- theta_vec[3]
  log_sigma2_p_N <- theta_vec[4]
  log_theta_p_g  <- theta_vec[5]
  log_theta_p_w  <- theta_vec[6]
  log_theta_p_N  <- theta_vec[7]
  
  tau_p_sq   <- exp(log_tau_p_sq)
  sigma2_p_g <- exp(log_sigma2_p_g)
  sigma2_p_w <- exp(log_sigma2_p_w)
  sigma2_p_N <- exp(log_sigma2_p_N)
  theta_p_g  <- exp(log_theta_p_g)
  theta_p_w  <- exp(log_theta_p_w)
  theta_p_N  <- exp(log_theta_p_N)
  
  Sigma_p_N <- sigma2_p_N * exp(-theta_p_N * D_u)
  Sigma_p_g <- sigma2_p_g * exp(-theta_p_g * D_s)
  Sigma_p_w <- sigma2_p_w * exp(-theta_p_w * D_s)
  
  Sigma_obs <- L_p %*% Sigma_p_N %*% t(L_p) +
    G_p %*% Sigma_p_g %*% t(G_p) +
    W_p %*% Sigma_p_w %*% t(W_p) +
    tau_p_sq * diag(1, n_obs)
  
  list(
    tau_p_sq = tau_p_sq,
    sigma2_p_g = sigma2_p_g,
    sigma2_p_w = sigma2_p_w,
    sigma2_p_N = sigma2_p_N,
    theta_p_g = theta_p_g,
    theta_p_w = theta_p_w,
    theta_p_N = theta_p_N,
    Sigma_p_N = Sigma_p_N,
    Sigma_p_g = Sigma_p_g,
    Sigma_p_w = Sigma_p_w,
    Sigma_obs = Sigma_obs
  )
}


stage2_make_logdensities <- function(
    o_p,
    D_s,
    D_u,
    G_p,
    W_p,
    L_p
) {
  n_obs <- length(o_p)
  
  loglik_stage2 <- function(theta_vec) {
    cov_obj <- stage2_build_covariances(
      theta_vec = theta_vec,
      D_s = D_s,
      D_u = D_u,
      G_p = G_p,
      W_p = W_p,
      L_p = L_p,
      n_obs = n_obs
    )
    
    mvtnorm::dmvnorm(
      x = o_p,
      mean = rep(0, n_obs),
      sigma = cov_obj$Sigma_obs,
      log = TRUE
    )
  }
  
  logpost_stage2 <- function(theta_vec) {
    cov_obj <- stage2_build_covariances(
      theta_vec = theta_vec,
      D_s = D_s,
      D_u = D_u,
      G_p = G_p,
      W_p = W_p,
      L_p = L_p,
      n_obs = n_obs
    )
    
    loglik_val <- mvtnorm::dmvnorm(
      x = o_p,
      mean = rep(0, n_obs),
      sigma = cov_obj$Sigma_obs,
      log = TRUE
    )
    
    log_prior_tau_p_sq <- invgamma::dinvgamma(
      cov_obj$tau_p_sq, shape = 1, scale = 2, log = TRUE
    ) + theta_vec[1]
    
    log_prior_sigma2_p_g <- invgamma::dinvgamma(
      cov_obj$sigma2_p_g, shape = 1, scale = 2, log = TRUE
    ) + theta_vec[2]
    
    log_prior_sigma2_p_w <- invgamma::dinvgamma(
      cov_obj$sigma2_p_w, shape = 1, scale = 2, log = TRUE
    ) + theta_vec[3]
    
    log_prior_sigma2_p_N <- invgamma::dinvgamma(
      cov_obj$sigma2_p_N, shape = 1, scale = 2, log = TRUE
    ) + theta_vec[4]
    
    loglik_val +
      log_prior_tau_p_sq +
      log_prior_sigma2_p_g +
      log_prior_sigma2_p_w +
      log_prior_sigma2_p_N
  }
  
  list(
    loglik_stage2 = loglik_stage2,
    logpost_stage2 = logpost_stage2
  )
}

stage2_run_hyperparameter_mcmc <- function(
    loglik_stage2,
    logpost_stage2,
    theta_init = c(log(10000), log(0.0265), log(567), log(0.005),
                   log(50067), log(782), log(2.35)),
    n_mcmc = 15000,
    burn_in = 10000,
    thin = 5,
    rw_sd = 0.1,
    verbose = FALSE
) {
  keep_iter <- seq(burn_in + thin, n_mcmc, by = thin)
  n_keep <- length(keep_iter)
  
  theta_current <- theta_init
  store_theta <- matrix(0, nrow = n_keep, ncol = 7)
  store_idx <- 0
  
  for (iter_id in 1:n_mcmc) {
    
    # ---- Step 1: ESS-style update for log-length-scale block ----
    nu_vec <- rnorm(3)
    log_y <- loglik_stage2(theta_current) + log(runif(1))
    
    phi <- runif(1, 0, 2 * pi)
    phi_min <- phi - 2 * pi
    phi_max <- phi
    
    theta_var_block <- theta_current[1:4]
    theta_len_block <- theta_current[5:7]
    
    theta_len_prop <- cos(phi) * theta_len_block + sin(phi) * nu_vec
    theta_prop <- c(theta_var_block, theta_len_prop)
    
    while (loglik_stage2(theta_prop) <= log_y) {
      if (phi < 0) {
        phi_min <- phi
      } else {
        phi_max <- phi
      }
      phi <- runif(1, phi_min, phi_max)
      theta_len_prop <- cos(phi) * theta_len_block + sin(phi) * nu_vec
      theta_prop <- c(theta_var_block, theta_len_prop)
    }
    
    theta_current <- theta_prop
    
    # ---- Step 2: random-walk MH update for log-variance block ----
    theta_var_block <- theta_current[1:4]
    theta_len_block <- theta_current[5:7]
    
    theta_var_prop <- theta_var_block + rnorm(4, 0, rw_sd)
    theta_prop <- c(theta_var_prop, theta_len_block)
    
    log_accept_ratio <- logpost_stage2(theta_prop) - logpost_stage2(theta_current)
    if (runif(1) <= exp(log_accept_ratio)) {
      theta_current <- theta_prop
    }
    
    # ---- store retained draws ----
    if (iter_id %in% keep_iter) {
      store_idx <- store_idx + 1
      store_theta[store_idx, ] <- theta_current
    }
    
    if (verbose && (iter_id %% 100 == 0)) {
      message("MCMC iteration: ", iter_id)
    }
  }
  
  list(
    store_theta = store_theta,
    keep_iter = keep_iter
  )
}


stage2_sample_latent_blocks <- function(
    o_p,
    G_p,
    W_p,
    L_p,
    s_p,
    u_p,
    store_theta,
    n_keep_use = 1000
) {
  V_p <- nrow(s_p)
  n_obs <- length(o_p)
  n_subject <- nrow(u_p)
  
  D_s <- rdist::pdist(s_p)
  D_u <- rdist::pdist(u_p)
  I_obs <- diag(1, n_obs)
  
  beta_mean_p_g_accum <- rep(0, V_p)
  beta_mean_p_w_accum <- rep(0, V_p)
  f_mean_p_accum <- rep(0, n_subject)
  
  n_keep_use <- min(n_keep_use, nrow(store_theta))
  if (n_keep_use < 1) {
    stop("No retained posterior draws available. Check n_mcmc, burn_in, and thin.")
  }
  opp_mat <- matrix(0, nrow = n_keep_use, ncol = n_obs)
  for (m in seq_len(n_keep_use)) {
    theta_vec <- store_theta[m, ]
    
    cov_obj <- stage2_build_covariances(
      theta_vec = theta_vec,
      D_s = D_s,
      D_u = D_u,
      G_p = G_p,
      W_p = W_p,
      L_p = L_p,
      n_obs = n_obs
    )
    
    tau_p_sq  <- cov_obj$tau_p_sq
    Sigma_p_N <- cov_obj$Sigma_p_N
    Sigma_p_g <- cov_obj$Sigma_p_g
    Sigma_p_w <- cov_obj$Sigma_p_w
    
    # ---- 1) Sample f_p | o_p, Delta_p ----
    Sigma_p_gw <- G_p %*% Sigma_p_g %*% t(G_p) +
      W_p %*% Sigma_p_w %*% t(W_p) +
      tau_p_sq * I_obs
    
    Sigma_p_N_inv <- chol2inv(chol(Sigma_p_N))
    
    Sigma_p_gw_inv <- chol2inv(chol(Sigma_p_gw))
    
    Sigma_p_N_O_inv <- Sigma_p_N_inv + t(L_p) %*% Sigma_p_gw_inv %*% L_p
    Sigma_p_N_O <- chol2inv(chol(Sigma_p_N_O_inv))
    mu_f_p <- c(Sigma_p_N_O %*% t(L_p) %*% Sigma_p_gw_inv %*% o_p)
    
    f_p_sim <- MASS::mvrnorm(1, mu_f_p, Sigma_p_N_O)
    f_mean_p_accum <- f_mean_p_accum + f_p_sim
    
    # ---- 2) Sample beta_{p,g} | o_p, Delta_p ----
    Sigma_p_Nw <- L_p %*% Sigma_p_N %*% t(L_p) +
      W_p %*% Sigma_p_w %*% t(W_p) +
      tau_p_sq * I_obs
    
    Sigma_p_g_inv  <- chol2inv(chol(Sigma_p_g))
    Sigma_p_Nw_inv <- chol2inv(chol(Sigma_p_Nw))
    
    Sigma_p_g_O_inv <- Sigma_p_g_inv + t(G_p) %*% Sigma_p_Nw_inv %*% G_p
    Sigma_p_g_O <- chol2inv(chol(Sigma_p_g_O_inv))
    mu_beta_p_g <- c(Sigma_p_g_O %*% t(G_p) %*% Sigma_p_Nw_inv %*% o_p)
    
    beta_p_g_sim <- MASS::mvrnorm(1, mu_beta_p_g, Sigma_p_g_O)
    beta_mean_p_g_accum <- beta_mean_p_g_accum + beta_p_g_sim
    
    # ---- 3) Sample beta_{p,w} | o_p, Delta_p ----
    Sigma_p_Ng <- L_p %*% Sigma_p_N %*% t(L_p) +
      G_p %*% Sigma_p_g %*% t(G_p) +
      tau_p_sq * I_obs
    
    Sigma_p_w_inv  <- chol2inv(chol(Sigma_p_w))
    Sigma_p_Ng_inv <- chol2inv(chol(Sigma_p_Ng))
    
    Sigma_p_w_O_inv <- Sigma_p_w_inv + t(W_p) %*% Sigma_p_Ng_inv %*% W_p
    Sigma_p_w_O <- chol2inv(chol(Sigma_p_w_O_inv))
    mu_beta_p_w <- c(Sigma_p_w_O %*% t(W_p) %*% Sigma_p_Ng_inv %*% o_p)
    
    beta_p_w_sim <- MASS::mvrnorm(1, mu_beta_p_w, Sigma_p_w_O)
    beta_mean_p_w_accum <- beta_mean_p_w_accum + beta_p_w_sim
    
    # ---- 4) Posterior predictive draw ----
    opp_mat[m, ] <- c(L_p %*% f_p_sim + G_p %*% beta_p_g_sim + W_p %*% beta_p_w_sim)
  }
  
  list(
    f_mean_p = f_mean_p_accum / n_keep_use,
    beta_mean_p_g = beta_mean_p_g_accum / n_keep_use,
    beta_mean_p_w = beta_mean_p_w_accum / n_keep_use,
    opp_mat = opp_mat
  )
}


# -----------------------------------------------------------------------------
# STAGE 2: truth-free predictive metrics
# -----------------------------------------------------------------------------
################################################################################
# METRICS: no truth metrics, includes R2
################################################################################

compute_predictive_metrics_from_opp <- function(o_p, opp_mat) {
  
  o_p_mean <- colMeans(opp_mat)
  o_p_var  <- apply(opp_mat, 2, var)
  
  g_model <- sum((o_p_mean - o_p)^2)
  p_model <- sum(o_p_var)
  d_model <- g_model + p_model
  
  l25  <- apply(opp_mat, 2, quantile, probs = 0.025)
  l975 <- apply(opp_mat, 2, quantile, probs = 0.975)
  
  coverage <- mean((o_p >= l25) & (o_p <= l975))
  CI <- mean(l975 - l25)
  
  ss_res <- sum((o_p - o_p_mean)^2)
  ss_tot <- sum((o_p - mean(o_p))^2)
  R2 <- 1 - ss_res / ss_tot
  
  list(
    sevlen = nrow(opp_mat),
    g_model = g_model,
    p_model = p_model,
    d_model = d_model,
    coverage = coverage,
    CI = CI,
    R2 = R2,
    o_p_mean = o_p_mean,
    o_p_var = o_p_var,
    l25 = l25,
    l975 = l975
  )
}


stage2_compute_predictive_metrics <- function(o_p, opp_mat) {
  
  pred_obj <- compute_predictive_metrics_from_opp(
    o_p = o_p,
    opp_mat = opp_mat
  )
  
  list(
    predictive_metrics = list(
      sevlen = pred_obj$sevlen,
      g_model = pred_obj$g_model,
      p_model = pred_obj$p_model,
      d_model = pred_obj$d_model,
      coverage = pred_obj$coverage,
      CI = pred_obj$CI,
      R2 = pred_obj$R2
    ),
    observed = list(
      o_p = o_p,
      o_p_mean = pred_obj$o_p_mean,
      o_p_var = pred_obj$o_p_var,
      l25 = pred_obj$l25,
      l975 = pred_obj$l975
    )
  )
}


# -----------------------------------------------------------------------------
# BLOCK 7: Top-level Stage 2 fitting function
#
# User only passes:
#   data_stage2 = list(o_p, G_p, W_p, s_p, u_p)
# and MCMC parameters.
#
# L_p is constructed internally.
# -----------------------------------------------------------------------------
fit_stage2_subnetwork <- function(
    data_stage2,
    theta_init = c(log(10000), log(0.0265), log(567), log(0.005),
                   log(50067), log(782), log(2.35)),
    n_mcmc = 15000,
    burn_in = 10000,
    thin = 5,
    rw_sd = 0.1,
    n_keep_use = 1000,
    verbose = FALSE
) {
  
  prepared_data <- stage2_validate_and_prepare_data(data_stage2)
  
  o_p <- prepared_data$o_p
  G_p <- prepared_data$G_p
  W_p <- prepared_data$W_p
  s_p <- prepared_data$s_p
  u_p <- prepared_data$u_p
  L_p <- prepared_data$L_p
  
  D_s <- rdist::pdist(s_p)
  D_u <- rdist::pdist(u_p)
  
  logdens_obj <- stage2_make_logdensities(
    o_p = o_p,
    D_s = D_s,
    D_u = D_u,
    G_p = G_p,
    W_p = W_p,
    L_p = L_p
  )
  
  mcmc_obj <- stage2_run_hyperparameter_mcmc(
    loglik_stage2 = logdens_obj$loglik_stage2,
    logpost_stage2 = logdens_obj$logpost_stage2,
    theta_init = theta_init,
    n_mcmc = n_mcmc,
    burn_in = burn_in,
    thin = thin,
    rw_sd = rw_sd,
    verbose = verbose
  )
  
  store_theta <- mcmc_obj$store_theta
  
  latent_obj <- stage2_sample_latent_blocks(
    o_p = o_p,
    G_p = G_p,
    W_p = W_p,
    L_p = L_p,
    s_p = s_p,
    u_p = u_p,
    store_theta = store_theta,
    n_keep_use = n_keep_use
  )
  
  datakeep <- stage2_compute_predictive_metrics(
    o_p = o_p,
    opp_mat = latent_obj$opp_mat
  )
  
  list(
    datakeep = datakeep,
    L_p = L_p,
    store_theta = store_theta,
    tau_p_sq_vec = exp(store_theta[, 1]),
    sigma2_p_g_vec = exp(store_theta[, 2]),
    sigma2_p_w_vec = exp(store_theta[, 3]),
    sigma2_p_N_vec = exp(store_theta[, 4]),
    theta_p_g_vec = exp(store_theta[, 5]),
    theta_p_w_vec = exp(store_theta[, 6]),
    theta_p_N_vec = exp(store_theta[, 7]),
    f_mean_p = latent_obj$f_mean_p,
    beta_mean_p_g = latent_obj$beta_mean_p_g,
    beta_mean_p_w = latent_obj$beta_mean_p_w,
    opp_mat = latent_obj$opp_mat
  )
}

write_log_line <- function(log_file, text) {
  cat(
    paste0(format(Sys.time(), "%Y-%m-%d %H:%M:%S"), " | ", text, "\n"),
    file = log_file,
    append = TRUE
  )
}








################################################################################
################################################################################
################################################################################
######################## GENERAL USER-FACING PIPELINE ###########################
################################################################################
################################################################################
################################################################################


validate_amogp_data <- function(data) {
  
  required <- c("Y", "A", "G", "W", "coords", "subnetwork_ids")
  missing <- setdiff(required, names(data))
  
  if (length(missing) > 0) {
    stop("data is missing required elements: ", paste(missing, collapse = ", "))
  }
  
  P <- length(data$subnetwork_ids)
  n <- length(data$A)
  
  if (!is.list(data$Y)) stop("data$Y must be a list.")
  if (!is.list(data$A)) stop("data$A must be a list.")
  if (!is.list(data$G)) stop("data$G must be a list.")
  if (!is.list(data$W)) stop("data$W must be a list.")
  if (!is.list(data$coords)) stop("data$coords must be a list.")
  
  if (length(data$Y) != P) stop("length(data$Y) must equal length(subnetwork_ids).")
  if (length(data$G) != P) stop("length(data$G) must equal length(subnetwork_ids).")
  if (length(data$W) != P) stop("length(data$W) must equal length(subnetwork_ids).")
  if (length(data$coords) != P) stop("length(data$coords) must equal length(subnetwork_ids).")
  
  for (i in seq_len(n)) {
    if (!is.matrix(data$A[[i]])) stop("Each data$A[[i]] must be a matrix.")
    
    if (!all(dim(data$A[[i]]) == c(P, P))) {
      stop("Each adjacency matrix in data$A must be P x P.")
    }
    
    if (max(abs(data$A[[i]] - t(data$A[[i]])), na.rm = TRUE) > 1e-8) {
      stop("Adjacency matrix ", i, " is not symmetric.")
    }
  }
  
  for (p in seq_len(P)) {
    Yp <- data$Y[[p]]
    Gp <- data$G[[p]]
    Wp <- data$W[[p]]
    Cp <- data$coords[[p]]
    
    if (!is.matrix(Yp)) stop("data$Y[[", p, "]] must be a matrix.")
    if (!is.matrix(Gp)) stop("data$G[[", p, "]] must be a matrix.")
    if (!is.matrix(Wp)) stop("data$W[[", p, "]] must be a matrix.")
    if (!is.matrix(Cp)) stop("data$coords[[", p, "]] must be a matrix.")
    
    if (nrow(Yp) != n) {
      stop("nrow(data$Y[[", p, "]]) must equal number of subjects.")
    }
    
    if (!all(dim(Gp) == dim(Yp))) {
      stop("data$G[[", p, "]] must have same dimension as data$Y[[", p, "]]).")
    }
    
    if (!all(dim(Wp) == dim(Yp))) {
      stop("data$W[[", p, "]] must have same dimension as data$Y[[", p, "]]).")
    }
    
    if (nrow(Cp) != ncol(Yp)) {
      stop("nrow(data$coords[[", p, "]]) must equal ncol(data$Y[[", p, "]]).")
    }
  }
  
  invisible(TRUE)
}


make_adjacency_array <- function(A_list) {
  n <- length(A_list)
  P <- nrow(A_list[[1]])
  
  amat <- array(NA_real_, dim = c(n, P, P))
  
  for (i in seq_len(n)) {
    amat[i, , ] <- A_list[[i]]
  }
  
  amat
}


write_metrics_csv <- function(metric_row, metrics_file) {
  write.table(
    metric_row,
    file = metrics_file,
    sep = ",",
    row.names = FALSE,
    col.names = !file.exists(metrics_file),
    append = file.exists(metrics_file)
  )
}

split_amogp_data <- function(
    data,
    train_frac = 0.8,
    train_ids = NULL,
    test_ids = NULL,
    seed = 100
) {
  validate_amogp_data(data)
  
  n <- length(data$A)
  
  if (is.null(train_ids) && is.null(test_ids)) {
    set.seed(seed)
    train_ids <- sort(sample(seq_len(n), size = floor(train_frac * n)))
    test_ids <- setdiff(seq_len(n), train_ids)
  }
  
  if (is.null(train_ids) || is.null(test_ids)) {
    stop("Either provide both train_ids and test_ids, or provide neither.")
  }
  
  subset_amogp_subjects <- function(ids) {
    list(
      Y = lapply(data$Y, function(x) x[ids, , drop = FALSE]),
      A = data$A[ids],
      G = lapply(data$G, function(x) x[ids, , drop = FALSE]),
      W = lapply(data$W, function(x) x[ids, , drop = FALSE]),
      coords = data$coords,
      subnetwork_ids = data$subnetwork_ids
    )
  }
  
  list(
    train = subset_amogp_subjects(train_ids),
    test = subset_amogp_subjects(test_ids),
    train_ids = train_ids,
    test_ids = test_ids
  )
}

run_amogp_pipeline <- function(
    data,
    logs_metrics_dir,
    test_data = NULL,
    dim0 = 6,
    stage1_iter = 5000,
    stage1_burn_in = 3000,
    stage2_n_mcmc = 2000,
    stage2_burn_in = 1000,
    stage2_thin = 5,
    stage2_n_keep_use = 200,
    seed = 100,
    n_cores = 4,
    verbose = TRUE,
    save_fit = TRUE,
    fit_file_name = "AMOGP_fit.RData",
    metrics_file_name = "AMOGP_metrics.csv",
    log_file_name = "AMOGP_log.txt"
) {
  
  ## ----------------------------
  ## Setup
  ## ----------------------------
  dir.create(logs_metrics_dir, recursive = TRUE, showWarnings = FALSE)
  
  log_file <- file.path(logs_metrics_dir, log_file_name)
  metrics_file <- file.path(logs_metrics_dir, metrics_file_name)
  fit_file <- file.path(logs_metrics_dir, fit_file_name)
  
  if (file.exists(log_file)) file.remove(log_file)
  if (file.exists(metrics_file)) file.remove(metrics_file)
  
  write_log_line(log_file, "Starting AMO-GP pipeline")
  
  if (!is.list(data)) {
    stop("`data` must be a list with Y, A, G, W, coords, subnetwork_ids.")
  }
  
  has_test <- !is.null(test_data)
  
  if (has_test && !is.list(test_data)) {
    stop("`test_data` must be NULL or a list with Y, A, G, W, coords, subnetwork_ids.")
  }
  
  set.seed(seed)
  
  ## ----------------------------
  ## Validate data
  ## ----------------------------
  validate_amogp_data(data)
  
  if (has_test) {
    validate_amogp_data(test_data)
    
    if (length(data$subnetwork_ids) != length(test_data$subnetwork_ids)) {
      stop("Train and test data must have the same number of subnetworks.")
    }
    
    for (p in seq_along(data$subnetwork_ids)) {
      if (!all(dim(data$coords[[p]]) == dim(test_data$coords[[p]]))) {
        stop("Train and test coords dimensions do not match for subnetwork ", p, ".")
      }
      
      if (!all(data$coords[[p]] == test_data$coords[[p]])) {
        stop("Train and test coords must be identical for subnetwork ", p, ".")
      }
      
      if (ncol(data$Y[[p]]) != ncol(test_data$Y[[p]])) {
        stop("Train and test ROI dimensions must match for subnetwork ", p, ".")
      }
    }
  }
  
  network_names <- as.character(data$subnetwork_ids)
  P <- length(network_names)
  n_train <- length(data$A)
  n_test <- if (has_test) length(test_data$A) else 0
  
  if (dim0 >= P) {
    stop(
      "dim0 must be smaller than the number of subnetworks. ",
      "Received dim0 = ", dim0, " and P = ", P, "."
    )
  }
  
  write_log_line(log_file, paste0("Number of training subjects: ", n_train))
  write_log_line(log_file, paste0("Number of subnetworks: ", P))
  
  if (has_test) {
    write_log_line(log_file, paste0("Number of test subjects: ", n_test))
  }
  
  ## ----------------------------
  ## Stage 1 for training data
  ## ----------------------------
  amat_train <- make_adjacency_array(data$A)
  
  write_log_line(log_file, "Starting Stage 1 on training data")
  
  uhat_train_list <- AMO_stage1(
    amat = amat_train,
    dim0 = dim0,
    iter = stage1_iter,
    burn_in = stage1_burn_in,
    seed = seed,
    verbose = verbose
  )
  
  write_log_line(log_file, "Finished Stage 1 on training data")
  
  ## ----------------------------
  ## Stage 1 for test data, if supplied
  ## ----------------------------
  uhat_test_list <- NULL
  
  if (has_test) {
    amat_test <- make_adjacency_array(test_data$A)
    
    write_log_line(log_file, "Starting Stage 1 on test data")
    
    uhat_test_list <- AMO_stage1(
      amat = amat_test,
      dim0 = dim0,
      iter = stage1_iter,
      burn_in = stage1_burn_in,
      seed = seed + 1,
      verbose = verbose
    )
    
    write_log_line(log_file, "Finished Stage 1 on test data")
  }
  
  ## ----------------------------
  ## Stage 2
  ## ----------------------------
  n_cores_use <- min(n_cores, P)
  
  write_log_line(
    log_file,
    paste0("Starting Stage 2 with ", n_cores_use, " cores")
  )
  
  for (p in seq_len(P)) {
    write_log_line(
      log_file,
      paste0("Queued Stage 2 for subnetwork: ", network_names[p])
    )
  }
  
  cl <- parallel::makeCluster(n_cores_use)
  on.exit({
    try(parallel::stopCluster(cl), silent = TRUE)
  }, add = TRUE)
  doParallel::registerDoParallel(cl)
  doRNG::registerDoRNG(seed)
  
  results_stage2 <- foreach::foreach(
    p = seq_len(P),
    .packages = c("MASS", "mvtnorm", "invgamma", "rdist", "expm"),
    .export = c(
      "build_stage2_data",
      "stage2_validate_and_prepare_data",
      "stage2_build_covariances",
      "stage2_make_logdensities",
      "stage2_run_hyperparameter_mcmc",
      "stage2_sample_latent_blocks",
      "compute_predictive_metrics_from_opp",
      "stage2_compute_predictive_metrics",
      "fit_stage2_subnetwork",
      "write_log_line"
    )
  ) %dopar% {
    
    worker_messages <- character(0)
    
    add_worker_message <- function(msg) {
      full_msg <- paste0(
        format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
        " | ",
        msg
      )
      
      worker_messages <<- c(worker_messages, full_msg)
      cat(full_msg, "\n", file = log_file, append = TRUE)
      
      invisible(NULL)
    }
    
    net <- network_names[p]
    start_time <- Sys.time()
    
    add_worker_message(
      paste0("Started Stage 2 for subnetwork: ", net)
    )
    
    fit_net <- tryCatch(
      {
        train_stage2_data <- build_stage2_data(
          data = data,
          p = p,
          u_p = uhat_train_list[[p]]
        )
        
        fit_stage2_subnetwork(
          data_stage2 = train_stage2_data,
          n_mcmc = stage2_n_mcmc,
          burn_in = stage2_burn_in,
          thin = stage2_thin,
          n_keep_use = stage2_n_keep_use,
          verbose = FALSE
        )
      },
      error = function(e) {
        list(error = TRUE, message = conditionMessage(e))
      }
    )
    
    end_time_train <- Sys.time()
    train_runtime_sec <- as.numeric(
      difftime(end_time_train, start_time, units = "secs")
    )
    
    if (isTRUE(fit_net$error)) {
      
      add_worker_message(
        paste0(
          "Finished Stage 2 for subnetwork: ",
          net,
          " with ERROR | runtime_sec = ",
          round(train_runtime_sec, 2),
          " | error = ",
          fit_net$message
        )
      )
      
      train_metric_row <- data.frame(
        subnetwork = net,
        sample = "train",
        status = "ERROR",
        g_model = NA_real_,
        p_model = NA_real_,
        d_model = NA_real_,
        coverage = NA_real_,
        CI = NA_real_,
        R2 = NA_real_,
        runtime_sec = train_runtime_sec,
        error_message = fit_net$message,
        stringsAsFactors = FALSE
      )
      
      test_fit_net <- NULL
      
      if (has_test) {
        test_metric_row <- data.frame(
          subnetwork = net,
          sample = "test",
          status = "ERROR",
          g_model = NA_real_,
          p_model = NA_real_,
          d_model = NA_real_,
          coverage = NA_real_,
          CI = NA_real_,
          R2 = NA_real_,
          runtime_sec = NA_real_,
          error_message = paste0(
            "Training fit failed; test metrics not computed. Train error: ",
            fit_net$message
          ),
          stringsAsFactors = FALSE
        )
      } else {
        test_metric_row <- NULL
      }
      
    } else {
      
      add_worker_message(
        paste0(
          "Finished Stage 2 for subnetwork: ",
          net,
          " successfully | runtime_sec = ",
          round(train_runtime_sec, 2)
        )
      )
      
      pm <- fit_net$datakeep$predictive_metrics
      
      train_metric_row <- data.frame(
        subnetwork = net,
        sample = "train",
        status = "OK",
        g_model = pm$g_model,
        p_model = pm$p_model,
        d_model = pm$d_model,
        coverage = pm$coverage,
        CI = pm$CI,
        R2 = pm$R2,
        runtime_sec = train_runtime_sec,
        error_message = "",
        stringsAsFactors = FALSE
      )
      
      test_fit_net <- NULL
      test_metric_row <- NULL
      
      if (has_test) {
        
        add_worker_message(
          paste0("Started test metrics for subnetwork: ", net)
        )
        
        test_start_time <- Sys.time()
        
        test_fit_net <- tryCatch(
          {
            test_stage2_data <- build_stage2_data(
              data = test_data,
              p = p,
              u_p = uhat_test_list[[p]]
            )
            
            prepared_test <- stage2_validate_and_prepare_data(test_stage2_data)
            
            o_test <- prepared_test$o_p
            G_test <- prepared_test$G_p
            W_test <- prepared_test$W_p
            L_test <- prepared_test$L_p
            
            n_test_local <- nrow(prepared_test$u_p)
            n_obs_test <- length(o_test)
            
            ## Use fitted posterior summaries from training fit.
            beta_g_hat <- fit_net$beta_mean_p_g
            beta_w_hat <- fit_net$beta_mean_p_w
            
            ## Predict the test network effect using the fitted network GP.
            ## We condition on the posterior mean of the training network effect
            ## and use each retained hyperparameter draw to propagate uncertainty.
            prepared_train <- stage2_validate_and_prepare_data(train_stage2_data)
            u_train <- prepared_train$u_p
            u_test <- prepared_test$u_p
            f_train_hat <- fit_net$f_mean_p
            
            if (length(f_train_hat) != nrow(u_train)) {
              stop("Training network-effect length does not match training subjects.")
            }
            
            n_keep_test <- min(stage2_n_keep_use, nrow(fit_net$store_theta))
            opp_test_mat <- matrix(NA_real_, nrow = n_keep_test, ncol = n_obs_test)
            
            D_train <- fields::rdist(u_train)
            D_test  <- fields::rdist(u_test)
            D_cross <- fields::rdist(u_test, u_train)
            
            for (m in seq_len(n_keep_test)) {
              theta_vec <- fit_net$store_theta[m, ]
              tau_p_sq <- exp(theta_vec[1])
              sigma2_p_N <- exp(theta_vec[4])
              theta_p_N <- exp(theta_vec[7])
              
              K_train <- sigma2_p_N * exp(-theta_p_N * D_train) + 1e-8 * diag(nrow(u_train))
              K_test <- sigma2_p_N * exp(-theta_p_N * D_test) + 1e-8 * diag(nrow(u_test))
              K_cross <- sigma2_p_N * exp(-theta_p_N * D_cross)
              
              K_train_inv <- chol2inv(chol(K_train))
              f_test_mean <- as.numeric(K_cross %*% K_train_inv %*% f_train_hat)
              f_test_cov <- K_test - K_cross %*% K_train_inv %*% t(K_cross)
              f_test_cov <- (f_test_cov + t(f_test_cov)) / 2 + 1e-8 * diag(nrow(u_test))
              
              f_test_draw <- MASS::mvrnorm(1, mu = f_test_mean, Sigma = f_test_cov)
              
              pred_mean_m <- as.numeric(
                L_test %*% f_test_draw +
                  G_test %*% beta_g_hat +
                  W_test %*% beta_w_hat
              )
              
              opp_test_mat[m, ] <- pred_mean_m +
                rnorm(n_obs_test, mean = 0, sd = sqrt(tau_p_sq))
            }
            
            datakeep_test <- stage2_compute_predictive_metrics(
              o_p = o_test,
              opp_mat = opp_test_mat
            )
            
            list(
              datakeep = datakeep_test,
              opp_mat = opp_test_mat
            )
          },
          error = function(e) {
            list(error = TRUE, message = conditionMessage(e))
          }
        )
        
        test_end_time <- Sys.time()
        test_runtime_sec <- as.numeric(
          difftime(test_end_time, test_start_time, units = "secs")
        )
        
        if (isTRUE(test_fit_net$error)) {
          
          add_worker_message(
            paste0(
              "Finished test metrics for subnetwork: ",
              net,
              " with ERROR | runtime_sec = ",
              round(test_runtime_sec, 2),
              " | error = ",
              test_fit_net$message
            )
          )
          
          test_metric_row <- data.frame(
            subnetwork = net,
            sample = "test",
            status = "ERROR",
            g_model = NA_real_,
            p_model = NA_real_,
            d_model = NA_real_,
            coverage = NA_real_,
            CI = NA_real_,
            R2 = NA_real_,
            runtime_sec = test_runtime_sec,
            error_message = test_fit_net$message,
            stringsAsFactors = FALSE
          )
          
        } else {
          
          add_worker_message(
            paste0(
              "Finished test metrics for subnetwork: ",
              net,
              " successfully | runtime_sec = ",
              round(test_runtime_sec, 2)
            )
          )
          
          pm_test <- test_fit_net$datakeep$predictive_metrics
          
          test_metric_row <- data.frame(
            subnetwork = net,
            sample = "test",
            status = "OK",
            g_model = pm_test$g_model,
            p_model = pm_test$p_model,
            d_model = pm_test$d_model,
            coverage = pm_test$coverage,
            CI = pm_test$CI,
            R2 = pm_test$R2,
            runtime_sec = test_runtime_sec,
            error_message = "",
            stringsAsFactors = FALSE
          )
        }
      }
    }
    
    if (has_test) {
      metric_rows <- rbind(train_metric_row, test_metric_row)
    } else {
      metric_rows <- train_metric_row
    }
    
    list(
      subnetwork = net,
      fit = fit_net,
      test_fit = test_fit_net,
      metrics = metric_rows,
      worker_messages = worker_messages
    )
  }
  
  parallel::stopCluster(cl)
  
  ## ----------------------------
  ## Collect results
  ## ----------------------------
  stage2_results <- list()
  stage2_test_results <- list()
  metrics_df <- data.frame()
  
  for (obj in results_stage2) {
    stage2_results[[obj$subnetwork]] <- obj$fit
    
    if (has_test) {
      stage2_test_results[[obj$subnetwork]] <- obj$test_fit
    }
    
    metrics_df <- rbind(metrics_df, obj$metrics)
  }
  
  write.csv(metrics_df, metrics_file, row.names = FALSE)
  
  ## ----------------------------
  ## Output object
  ## ----------------------------
  out <- list(
    train_data = data,
    test_data = test_data,
    has_test = has_test,
    dim0 = dim0,
    stage1_iter = stage1_iter,
    stage1_burn_in = stage1_burn_in,
    stage2_n_mcmc = stage2_n_mcmc,
    stage2_burn_in = stage2_burn_in,
    stage2_thin = stage2_thin,
    stage2_n_keep_use = stage2_n_keep_use,
    seed = seed,
    n_cores = n_cores_use,
    uhat_train_list = uhat_train_list,
    uhat_test_list = uhat_test_list,
    stage2_results = stage2_results,
    stage2_test_results = stage2_test_results,
    metrics = metrics_df,
    log_file = log_file,
    metrics_file = metrics_file
  )
  
  if (save_fit) {
    save(out, file = fit_file)
    write_log_line(log_file, paste0("Saved fit object: ", fit_file))
  }
  
  write_log_line(log_file, "Finished AMO-GP pipeline")
  
  ## ----------------------------
  ## Reprint worker messages
  ## ----------------------------
  write_log_line(log_file, "Parallel worker message summary")
  
  for (obj in results_stage2) {
    if (!is.null(obj$worker_messages)) {
      for (msg in obj$worker_messages) {
        cat(msg, "\n", file = log_file, append = TRUE)
      }
    }
  }
  
  write_log_line(log_file, "End parallel worker message summary")
  
  return(out)
}