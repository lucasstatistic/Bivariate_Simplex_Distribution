#--------------------------------------------------------------------
# IMPLEMENTATION OF THE SIMPLEX DISTRIBUTION
#--------------------------------------------------------------------

# Simplex distribution density function
dSimplex <- function(x, mu, sigma) {
  # Check limits
  if (any(x <= 0) || any(x >= 1)) return(1e-12)
  if (mu <= 0 || mu >= 1) return(1e-12)
  if (sigma <= 0) return(1e-12)
  
  # Normalization constant
  c <- 1 / sqrt(2 * pi * sigma^2)
  
  # Simplex density
  dens <- c * (x * (1 - x))^(-3/2) * exp(-((x - mu)^2) / (2 * sigma^2 * x * (1 - x) * mu^2 * (1 - mu)^2))
  
  # Avoid problematic numerical values
  dens <- pmax(dens, 1e-12)
  return(dens)
}

# Simplex cumulative distribution function (approximation)
pSimplex <- function(q, mu, sigma) {
  n <- length(q)
  result <- numeric(n)
  
  for(i in 1:n) {
    if (q[i] <= 0) {
      result[i] <- 0
    } else if (q[i] >= 1) {
      result[i] <- 1
    } else {
      # Numerical integration for the CDF
      result[i] <- integrate(dSimplex, lower = 1e-12, upper = q[i], 
                             mu = mu, sigma = sigma)$value
    }
  }
  
  # Ensure values are between 0 and 1
  result <- pmin(pmax(result, 1e-8), 1 - 1e-8)
  return(result)
}

#--------------------------------------------------------------------
# Bivariate Distribution Copula Negative Log-Likelihood
# with custom Simplex implementation
#--------------------------------------------------------------------
densitBSB_simplex <- function(par, y1, y2, copula, marginal1, marginal2) {
  
  # --- Separate marginal and copula parameters ---
  np1 <- 2  # Both use 2 parameters (mu, sigma)
  np2 <- 2
  
  theta1 <- par[1:np1]
  theta2 <- par[(np1 + 1):(np1 + np2)]
  lambda <- par[length(par)]
  
  # ------------------------------------------------------------
  # 1. Check copula domain restrictions
  # ------------------------------------------------------------
  if (copula == "FGM" && abs(lambda) > 1) return(1e6)
  
  # ------------------------------------------------------------
  # 2. Marginal densities 
  # ------------------------------------------------------------
  dens_marginal <- function(y, marginal, theta) {
    mu <- plogis(theta[1])    # Ensure mu between 0 and 1
    sigma <- exp(theta[2])    # Ensure sigma > 0
    
    if (marginal == "Simplex") {
      dens <- dSimplex(y, mu = mu, sigma = sigma)
    } else if (marginal == "Beta") {
      dens <- gamlss.dist::dBE(y, mu = mu, sigma = sigma)
    } else {
      stop("Invalid marginal distribution.")
    }
    
    return(pmax(dens, 1e-12))
  }
  
  dist_marginal <- function(y, marginal, theta) {
    mu <- plogis(theta[1])    
    sigma <- exp(theta[2])    
    
    if (marginal == "Simplex") {
      cdf <- pSimplex(y, mu = mu, sigma = sigma)
    } else if (marginal == "Beta") {
      cdf <- gamlss.dist::pBE(y, mu = mu, sigma = sigma)
    } else {
      stop("Invalid marginal distribution.")
    }
    
    return(pmin(pmax(cdf, 1e-8), 1 - 1e-8))
  }
  
  # ------------------------------------------------------------
  # 3. Compute u and v (marginal CDFs)
  # ------------------------------------------------------------
  u <- dist_marginal(y1, marginal1, theta1)
  v <- dist_marginal(y2, marginal2, theta2)
  
  # ------------------------------------------------------------
  # 4. FGM copula density (in log)
  # ------------------------------------------------------------
  term <- lambda * (1 - 2 * u) * (1 - 2 * v)
  if (any(abs(term) >= 1)) return(1e6)
  dens_cop <- log(1 + term)
  
  # ------------------------------------------------------------
  # 5. Joint total density
  # ------------------------------------------------------------
  dens_y1 <- dens_marginal(y1, marginal1, theta1)
  dens_y2 <- dens_marginal(y2, marginal2, theta2)
  
  loglik <- sum(log(dens_y1) + log(dens_y2) + dens_cop)
  
  # Return negative log-likelihood for minimization
  return(-loglik)
}

#--------------------------------------------------------------------
# Maximum Likelihood Estimation for FGM copula
#--------------------------------------------------------------------
estimBSB_FGM <- function(y, dist = c("Simplex", "Beta")) {
  
  # Validate inputs
  valid_dists <- c("Simplex", "Beta")
  if (!dist %in% valid_dists) stop("Invalid distribution. Use 'Simplex' or 'Beta'")
  
  # Prepare data
  if (any(is.na(y))) {
    y_complete <- y[complete.cases(y), ]
    message("Removed ", nrow(y) - nrow(y_complete), " observations with missing values")
  } else {
    y_complete <- y
  }
  
  y1 <- y_complete[,1]
  y2 <- y_complete[,2]
  n <- length(y1)
  
  # --- Initialization ---
  get_initial_values <- function(y1, y2, dist) {
    mu1 <- mean(y1)
    mu2 <- mean(y2)
    
    # Conservative initial estimates for sigma
    sigma1 <- if (dist == "Simplex") sd(y1) / 3 else sd(y1) / 2
    sigma2 <- if (dist == "Simplex") sd(y2) / 3 else sd(y2) / 2
    
    # Ensure limits
    mu1 <- pmin(pmax(mu1, 0.05), 0.95)
    mu2 <- pmin(pmax(mu2, 0.05), 0.95)
    sigma1 <- pmax(sigma1, 0.01)
    sigma2 <- pmax(sigma2, 0.01)
    
    # Kendall’s tau for initializing FGM copula
    tau <- cor(y1, y2, method = "kendall")
    lambda_init <- tau * 3  # Approximate relationship for FGM
    lambda_init <- pmin(pmax(lambda_init, -0.8), 0.8)
    
    init <- c(
      qlogis(mu1),        
      log(sigma1),        
      qlogis(mu2),        
      log(sigma2),        
      lambda_init         
    )
    
    return(init)
  }
  
  init <- get_initial_values(y1, y2, dist)
  
  cat("=== Fitting FGM Copula with", dist, "Marginals ===\n")
  cat("Sample size: n =", n, "\n")
  cat("Kendall's tau =", round(cor(y1, y2, method = "kendall"), 4), "\n\n")
  
  # --- Bounds for optimization ---
  lower <- c(-5, -5, -5, -5, -0.99)
  upper <- c(5, 5, 5, 5, 0.99)
  
  # --- Optimization ---
  fit <- nlminb(
    start = init,
    objective = densitBSB_simplex,
    y1 = y1,
    y2 = y2,
    copula = "FGM",
    marginal1 = dist,
    marginal2 = dist,
    lower = lower,
    upper = upper,
    control = list(eval.max = 1000, iter.max = 1000, trace = 0)
  )
  
  # --- Compute Standard Errors via Hessian ---
  compute_standard_errors <- function(fit, y1, y2, dist) {
    H <- try({
      numDeriv::hessian(function(par) {
        densitBSB_simplex(par, y1 = y1, y2 = y2, copula = "FGM", 
                          marginal1 = dist, marginal2 = dist)
      }, fit$par)
    }, silent = TRUE)
    
    if (inherits(H, "try-error") || any(is.na(H))) {
      message("Warning: Hessian computation failed")
      return(rep(NA, 5))
    }
    
    # Regularization if necessary
    eigen_vals <- eigen(H, only.values = TRUE)$values
    if (min(eigen_vals) <= 0) {
      ridge <- abs(min(eigen_vals)) + 1e-6
      H <- H + diag(nrow(H)) * ridge
    }
    
    cov_mat <- try(solve(H), silent = TRUE)
    if (inherits(cov_mat, "try-error")) {
      message("Warning: Matrix inversion failed")
      return(rep(NA, 5))
    }
    
    # Parameters in natural scale
    est_natural <- c(
      mu1 = plogis(fit$par[1]),
      sigma1 = exp(fit$par[2]),
      mu2 = plogis(fit$par[3]),
      sigma2 = exp(fit$par[4]),
      lambda = fit$par[5]
    )
    
    # Jacobian matrix for delta method
    J <- diag(c(
      est_natural["mu1"] * (1 - est_natural["mu1"]),
      est_natural["sigma1"],
      est_natural["mu2"] * (1 - est_natural["mu2"]),
      est_natural["sigma2"],
      1
    ))
    
    cov_transf <- J %*% cov_mat %*% t(J)
    se <- sqrt(pmax(diag(cov_transf), 0))
    
    return(se)
  }
  
  se <- compute_standard_errors(fit, y1, y2, dist)
  
  # --- Results in natural scale ---
  est <- c(
    mu1 = plogis(fit$par[1]),
    sigma1 = exp(fit$par[2]),
    mu2 = plogis(fit$par[3]),
    sigma2 = exp(fit$par[4]),
    lambda = fit$par[5]
  )
  
  # --- Compute information criteria ---
  logLik <- -fit$objective
  k <- length(fit$par)
  AIC <- 2 * k - 2 * logLik
  BIC <- log(n) * k - 2 * logLik
  
  # --- Create results table ---
  results_table <- data.frame(
    Parameter = c("μ₁", "σ₁", "μ₂", "σ₂", "λ"),
    Estimate = round(est, 6),
    Std_Error = round(se, 6),
    CI95_Lower = round(est - 1.96 * se, 6),
    CI95_Upper = round(est + 1.96 * se, 6),
    stringsAsFactors = FALSE
  )
  
  # --- Formatted output ---
  cat("PARAMETER ESTIMATES (FGM Copula with", dist, "Marginals)\n")
  cat("==========================================================\n")
  print(results_table, row.names = FALSE)
  cat("\n")
  
  cat("MODEL FIT STATISTICS\n")
  cat("==========================================================\n")
  cat(sprintf("Log-Likelihood: %10.3f\n", logLik))
  cat(sprintf("AIC:            %10.3f\n", AIC))
  cat(sprintf("BIC:            %10.3f\n", BIC))
  cat(sprintf("Convergence:    %10s\n", ifelse(fit$convergence == 0, "Yes", "No")))
  cat(sprintf("Observations:   %10d\n", n))
  cat("\n")
  
  # --- Return full results ---
  return(list(
    distribution = dist,
    copula = "FGM",
    parameters = est,
    standard_errors = se,
    table = results_table,
    logLik = logLik,
    AIC = AIC,
    BIC = BIC,
    convergence = fit$convergence,
    n_obs = n
  ))
}
#
#-------------------------------------------------------------------------------
#
#--------------------------------------------------------------------
# Function to Compare Simplex vs Beta with FGM Copula
#--------------------------------------------------------------------
compare_FGM_models <- function(y) {
  cat("COMPARING FGM COPULA MODELS\n")
  cat("===========================\n\n")
  
  # Fit Simplex model
  cat("1. FGM Copula with Simplex Marginals:\n")
  cat("--------------------------------------\n")
  model_simplex <- tryCatch({
    estimBSB_FGM(y, dist = "Simplex")
  }, error = function(e) {
    cat("Error:", e$message, "\n\n")
    return(NULL)
  })
  
  # Fit Beta model
  cat("2. FGM Copula with Beta Marginals:\n")
  cat("-----------------------------------\n")
  model_beta <- tryCatch({
    estimBSB_FGM(y, dist = "Beta")
  }, error = function(e) {
    cat("Error:", e$message, "\n\n")
    return(NULL)
  })
  
  # Final comparison
  if (!is.null(model_simplex) && !is.null(model_beta)) {
    cat("FINAL COMPARISON\n")
    cat("================\n")
    
    comp_table <- data.frame(
      Model = c("Simplex", "Beta"),
      LogLik = c(model_simplex$logLik, model_beta$logLik),
      AIC = c(model_simplex$AIC, model_beta$AIC),
      BIC = c(model_simplex$BIC, model_beta$BIC),
      stringsAsFactors = FALSE
    )
    
    comp_table <- comp_table[order(comp_table$AIC), ]
    print(comp_table, row.names = FALSE)
    
    best_model <- comp_table$Model[1]
    cat("\nBest model:", best_model, "(lower AIC)\n")
    
    return(list(Simplex = model_simplex, Beta = model_beta, comparison = comp_table))
  }
  
  return(list(Simplex = model_simplex, Beta = model_beta))
}

#--------------------------------------------------------------------
# IMPROVED PLOTTING FUNCTIONS - PROFESSIONAL VISUALIZATION
#--------------------------------------------------------------------

# Helper function to limit values between (0,1)
clamp01 <- function(x) pmin(pmax(x, 1e-12), 1 - 1e-12)

# Function for joint density (FIXED) for Simplex
fxy <- function(y1, y2, param,
                dist = c("Simplex","Beta"),
                copula_type = c("FGM")) {
  
  dist <- match.arg(dist)
  copula_type <- match.arg(copula_type)
  
  # Extract parameters - CORRECT ORDER: mu1, sigma1, mu2, sigma2, lambda
  mu1 <- param[1]; sigma1 <- param[2]
  mu2 <- param[3]; sigma2 <- param[4]
  lambda <- param[5]
  
  if (length(y1) != length(y2)) {
    stop("y1 and y2 must have the same length")
  }
  
  # --- SAFE MARGINAL CALCULATION ---
  if (dist == "Simplex") {
    # For Simplex, use more stable approximation
    u <- pmin(pmax(pSimplex(y1, mu1, sigma1), 1e-8), 1-1e-8)
    v <- pmin(pmax(pSimplex(y2, mu2, sigma2), 1e-8), 1-1e-8)
    f1 <- dSimplex(y1, mu1, sigma1)
    f2 <- dSimplex(y2, mu2, sigma2)
  } else { # Beta
    u <- pmin(pmax(gamlss.dist::pBE(y1, mu = mu1, sigma = sigma1), 1e-8), 1-1e-8)
    v <- pmin(pmax(gamlss.dist::pBE(y2, mu = mu2, sigma = sigma2), 1e-8), 1-1e-8)
    f1 <- gamlss.dist::dBE(y1, mu = mu1, sigma = sigma1)
    f2 <- gamlss.dist::dBE(y2, mu = mu2, sigma = sigma2)
  }
  
  # --- CRITICAL NUMERICAL SAFEGUARDS ---
  f1 <- pmax(f1, 1e-300)
  f2 <- pmax(f2, 1e-300)
  
  # --- FGM COPULA DENSITY ---
  # Correct formula: c(u,v) = 1 + λ(1-2u)(1-2v)
  C_density <- 1 + lambda * (1 - 2*u) * (1 - 2*v)
  
  # ESSENTIAL safeguard against negative densities
  C_density <- pmax(C_density, 1e-12)
  
  # --- JOINT DENSITY ---
  joint_density <- f1 * f2 * C_density
  
  return(joint_density)
}

# BSD Joint Density Plot - IMPROVED VERSION
plotBSD <- function(y1, y2, param,
                    dist = c("Simplex","Beta"),
                    copula_type = c("FGM"),
                    plot_type = c("surface3d","contour"),
                    title = NULL,
                    n_grid = 100) {
  
  plot_type <- match.arg(plot_type)
  dist <- match.arg(dist)
  copula_type <- match.arg(copula_type)
  
  # --- OPTIMIZED GRID ---
  y1_range <- range(y1, na.rm = TRUE)
  y2_range <- range(y2, na.rm = TRUE)
  
  # Expand limits for better visualization
  y1_padding <- diff(y1_range) * 0.15
  y2_padding <- diff(y2_range) * 0.15
  
  y1_seq <- seq(max(0.01, y1_range[1] - y1_padding), 
                min(0.99, y1_range[2] + y1_padding), 
                length.out = n_grid)
  y2_seq <- seq(max(0.01, y2_range[1] - y2_padding), 
                min(0.99, y2_range[2] + y2_padding), 
                length.out = n_grid)
  
  grid <- expand.grid(y1 = y1_seq, y2 = y2_seq)
  
  # --- SAFE CALCULATION ---
  old_warn <- getOption("warn")
  options(warn = -1)
  
  tryCatch({
    grid$z <- fxy(grid$y1, grid$y2, param, dist, copula_type)
  }, error = function(e) {
    message("Error in fxy calculation: ", e$message)
    grid$z <- rep(0, nrow(grid))
  })
  
  options(warn = old_warn)
  
  # --- CLEANING AND NORMALIZATION ---
  grid$z[is.na(grid$z) | is.infinite(grid$z)] <- 0
  grid$z <- pmax(grid$z, 0)
  
  # Light smoothing for visualization
  if (sum(grid$z > 0) > 20) {
    z_matrix <- matrix(grid$z, nrow = length(y1_seq), ncol = length(y2_seq))
    z_smooth <- apply(z_matrix, 2, function(col) {
      stats::filter(col, rep(1/3, 3), sides = 2)
    })
    grid$z <- as.vector(z_smooth)
    grid$z[is.na(grid$z)] <- 0
  }
  
  # Normalize to [0,1]
  max_z <- max(grid$z, na.rm = TRUE)
  if (max_z > 0) {
    grid$z <- grid$z / max_z
  }
  
  # --- MATRIX FOR PLOTTING ---
  zmat <- matrix(grid$z, nrow = length(y1_seq), ncol = length(y2_seq), byrow = FALSE)
  
  # --- PROFESSIONAL PLOTTING ---
  if (plot_type == "surface3d") {
    plot_3d_improved(y1_seq, y2_seq, zmat, title, dist)
  } else {
    plot_contour_improved(y1_seq, y2_seq, zmat, y1, y2, title, dist)
  }
}

# Improved 3D Plot Function
plot_3d_improved <- function(x_seq, y_seq, zmat, title, dist) {
  # Professional color palette
  if (dist == "Simplex") {
    colors <- colorRampPalette(c("#F7FBFF", "#DEEBF7", "#9ECAE1", "#4292C6", 
                                 "#08519C", "#08306B"))(100)
  } else {
    colors <- colorRampPalette(c("#FFF7EC", "#FEE8C8", "#FDD49E", "#FDBB84", 
                                 "#FC8D59", "#E34A33", "#B30000"))(100)
  }
  
  z_colors <- cut(zmat, breaks = 100)
  
  # 3D Plot with professional appearance
  persp(x_seq, y_seq, zmat,
        theta = 45, phi = 25, expand = 0.6,
        col = colors[z_colors],
        border = NA,
        xlab = "y1", # \n\ny1 (Depression)", 
        ylab = "y2", # \n\ny2 (Alcohol Use Disorders)", 
        zlab = "\n\nDensity",
        main = paste(" ", title),
        ticktype = "detailed",
        cex.axis = 0.8,
        cex.lab = 1.3,
        cex.main = 1.1,
        ltheta = 120,
        lphi = 45,
        shade = 0.6)
}

# Improved contour plot function
plot_contour_improved <- function(x_seq, y_seq, zmat, y1_obs, y2_obs, title, dist) {
  if (dist == "Simplex") {
    color_palette <- colorRampPalette(c("#F7FBFF", "#DEEBF7", "#9ECAE1", "#4292C6", "#08519C", "#08306B"))
    contour_color <- "#2166AC"
  } else {
    color_palette <- colorRampPalette(c("#FFF7EC", "#FEE8C8", "#FDD49E", "#FDBB84", "#FC8D59", "#E34A33", "#B30000"))
    contour_color <- "#D73027"
  }
  
  par(mar = c(4.5, 4.5, 4, 2.5))
  
  filled.contour(x_seq, y_seq, zmat,
                 color.palette = color_palette,
                 plot.title = title(main = " ",
                                    xlab = "y1", #y1 (Depression)", 
                                    ylab = "y2", #y2 (Alcohol Use Disorders)",
                                    cex.main = 1.2,
                                    cex.lab = 1.3,
                                    font.main = 2),
                 plot.axes = {
                   axis(1, cex.axis = 0.8, tck = -0.02, mgp = c(3, 0.5, 0))
                   axis(2, cex.axis = 0.8, tck = -0.02, mgp = c(3, 0.5, 0))
                   points(y1_obs, y2_obs, 
                          pch = 21, 
                          col = "black",
                          bg = ifelse(dist == "Simplex", "#2166AC", "#D73027"),
                          cex = 0.8)
                   contour(x_seq, y_seq, zmat, 
                           add = TRUE, 
                           col = contour_color,
                           lwd = 1.5,
                           drawlabels = TRUE,
                           labcex = 0.7,
                           method = "flattest",
                           nlevels = 50)
                   grid(col = "gray80", lty = "dotted", lwd = 0.5)
                 },
                 key.axes = {
                   axis(4, 
                        cex.axis = 0.7, 
                        tck = -0.02,
                        mgp = c(3, 0.5, 0),
                        las = 1)
                 },
                 key.title = {
                   mtext("Density", 
                         side = 3, 
                         line = 0.5, 
                         cex = 0.8,
                         font = 2)
                 })
}

# Updated convenience plotting functions
plot_simplex_FGM <- function(y, result_simplex, plot_type = "contour") {
  y1 <- y[,1]
  y2 <- y[,2]
  
  if (any(is.na(result_simplex$parameters))) {
    stop("Simplex model parameters contain NA")
  }
  
  cat("Plotting Simplex FGM with parameters:\n")
  print(round(result_simplex$parameters, 4))
  
  plotBSD(y1, y2, 
          param = result_simplex$parameters,
          dist = "Simplex",
          copula_type = "FGM",
          plot_type = plot_type,
          title = " ",
          n_grid = 100)
}

plot_beta_FGM <- function(y, result_beta, plot_type = "contour") {
  y1 <- y[,1]
  y2 <- y[,2]
  
  cat("Plotting Beta FGM with parameters:\n")
  print(round(result_beta$parameters, 4))
  
  plotBSD(y1, y2,
          param = result_beta$parameters, 
          dist = "Beta",
          copula_type = "FGM",
          plot_type = plot_type,
          title = " ",
          n_grid = 100)
}

#--------------------------------------------------------------------
# IMPROVED COMPARATIVE PLOTTING FUNCTION
#--------------------------------------------------------------------

plot_comparison_improved <- function(y, result_simplex, result_beta) {
  old_par <- par(no.readonly = TRUE)
  on.exit(par(old_par))
  
  # Plot comparative contour plots
  par(mfrow = c(1, 2), mar = c(4, 4, 3, 2), oma = c(0, 0, 2, 0))
  
  plot_simplex_FGM(y, result_simplex, "contour")
  plot_beta_FGM(y, result_beta, "contour")
  
  mtext("Comparison of FGM Copula Models with Different Marginals", 
        outer = TRUE, 
        cex = 1.3, 
        font = 2,
        line = 0.5)
  
  # Plot comparative 3D surfaces
  dev.new() # New window for 3D plots
  par(mfrow = c(1, 2), mar = c(2, 2, 3, 1))
  
  plot_simplex_FGM(y, result_simplex, "surface3d")
  plot_beta_FGM(y, result_beta, "surface3d")
}
#
#-------------------------------------------------------------------------------
#
# Bivariate Simplex Joint Expectation (FGM Copula)
#
# Calculates the joint expectation E[X*Y] for the Bivariate Simplex
# distribution with the FGM copula, using either Bessel function integration
# or Struve function approximations.
#
eBsimplex <- function(theta,
                      method = c("struve","bessel"),
                      tol_struve = 1e-12,
                      maxk = 2000,
                      int_rel_tol = 1e-8,
                      int_abs_tol = 0,
                      int_subdivisions = 500) {
  
  method <- match.arg(method)
  
  mu_x <- theta[1]; mu_y <- theta[2]
  sigma_x <- theta[3]; sigma_y <- theta[4]
  lambda <- theta[5]
  
  # --- Parameter checks ---
  if (!(0 <= mu_x && mu_x <= 1)) stop("mu_x out of range [0,1]")
  if (!(0 <= mu_y && mu_y <= 1)) stop("mu_y out of range [0,1]")
  if (!(sigma_x > 0)) stop("sigma_x must be > 0")
  if (!(sigma_y > 0)) stop("sigma_y must be > 0")
  if (!(-1 <= lambda && lambda <= 1)) stop("lambda out of range [-1,1]")
  
  # --- Pre-calculations ---
  # ... (ex, ey, cx, cy, ax, ay as in your original code) ...
  ex <- 1/mu_x - 1
  ey <- 1/mu_y - 1
  
  cx <- 1 / (sigma_x * sqrt(2*pi))
  cy <- 1 / (sigma_y * sqrt(2*pi))
  
  ax <- (ex + 1)^2 / (sigma_x^2 * ex)
  ay <- (ey + 1)^2 / (sigma_y^2 * ey)
  
  K <- function(x, v) base::besselK(x, v)
  
  # --- Bessel Method ---
  if (method == "bessel") {
    # ... (Bessel integration logic from your original code) ...
    # Assumes safe_integrate is defined locally or available (using stats::integrate)
    safe_integrate <- function(f) {
      val <- tryCatch(
        integrate(f, lower = 1, upper = Inf,
                  rel.tol = int_rel_tol, abs.tol = int_abs_tol,
                  subdivisions = int_subdivisions)$value,
        error = function(e) NA_real_
      )
      return(val)
    }
    
    J0x <- safe_integrate(function(x) K(ax * (x^2 + 1) / x, -1))
    J1x <- safe_integrate(function(x) (1/x) * K(ax * (x^2 + 1) / x, 0))
    J0y <- safe_integrate(function(y) K(ay * (y^2 + 1) / y, -1))
    J1y <- safe_integrate(function(y) (1/y) * K(ay * (y^2 + 1) / y, 0))
    
    if (any(is.na(c(J0x, J1x, J0y, J1y)))) {
      warning("Bessel integrals failed; result returned as NA")
      return(NA_real_)
    }
    
    E <- mu_x*mu_y + lambda * (2*cx^2*exp(2*ax)*(1/ex * J1x + J0x) - mu_x) *
      (2*cy^2*exp(2*ay)*(1/ey * J1y + J0y) - mu_y)
    
    # Numerical safeguard
    E <- min(max(E, 0), 1)
    
    return(E)
  }
  
  # --- Struve Method (Approximation) ---
  if (method == "struve") {
    # The modified_struve helper function must be defined within the package scope.
    # ... (Struve approximation logic from your original code, including RandomFieldsUtils check) ...
    
    # Helper: modified_struve via series (for internal use if RFUtils not available)
    modified_struve <- function(z, nu, tol = 1e-12, max.iter = 2000) {
      if (length(z) > 1) {
        return(sapply(z, modified_struve, nu = nu, tol = tol, max.iter = max.iter))
      }
      if (z == 0) return(0)
      
      k <- 0L
      term <- ((-1)^0 * (z/2)^(2*0 + nu + 1)) / (gamma(1.5) * gamma(nu + 1.5))
      s <- term
      while (abs(term) > tol && k < max.iter) {
        k <- k + 1L
        term <- ((-1)^k * (z/2)^(2*k + nu + 1)) / (gamma(k + 1.5) * gamma(k + nu + 1.5))
        s <- s + term
      }
      return(s)
    }
    
    
    if (requireNamespace("RandomFieldsUtils", quietly = TRUE)) {
      L <- function(x, v) RandomFieldsUtils::struveH(x, v)
    } else {
      L <- function(x, v) modified_struve(x, v, tol = tol_struve, max.iter = maxk)
    }
    
    # Calculate Struve and Bessel values at 2*ax and 2*ay
    K0_2ax <- K(2*ax, 0); K1_2ax <- K(2*ax, 1)
    K0_2ay <- K(2*ay, 0); K1_2ay <- K(2*ay, 1)
    Lm1_2ax <- L(2*ax, -1); L0_2ax <- L(2*ax, 0)
    Lm1_2ay <- L(2*ay, -1); L0_2ay <- L(2*ay, 0)
    
    # Revised E expression
    Ax <- (K0_2ax * Lm1_2ax + K1_2ax * L0_2ax)
    Ay <- (K0_2ay * Lm1_2ay + K1_2ay * L0_2ay)
    
    E <- mu_x*mu_y + lambda * ((cx^2 * pi * Ax) - mu_x) * ((cy^2 * pi * Ay) - mu_y)
    
    # Numerical safeguard
    E <- min(max(E, 0), 1)
    
    return(E)
  }
}
#
#-------------------------------------------------------------------------------
#
# Simulate Data from BSBC Models
#
# Generates random samples from a Bivariate Simplex or Beta distribution
# with a specified copula structure.
#
rBSBC <- function(n, copula = c("FGM","Clayton","Frank","Gumbel","Gaussian"),
                  theta = 0.5,
                  dist = c("Simplex","Beta"),
                  par1 = c(0.5, 0.3),
                  par2 = c(0.5, 0.3)) {
  
  # Friendly copula validation
  valid_copulas <- c("FGM","Clayton","Frank","Gumbel","Gaussian")
  if (!copula %in% valid_copulas) {
    message("Invalid copula: '", copula, "'")
    message("Valid copulas: ", paste(valid_copulas, collapse = ", "))
    return(invisible(NULL))
  }
  
  # Friendly distribution validation
  valid_dists <- c("Simplex", "Beta")
  if (!dist %in% valid_dists) {
    message("Invalid distribution: '", dist, "'")
    message("Valid distributions: ", paste(valid_dists, collapse = ", "))
    return(invisible(NULL))
  }
  
  # --- Theta range checks ---
  is_valid <- TRUE; msg <- ""
  if (copula == "FGM" && (theta < -1 || theta > 1)) {
    is_valid <- FALSE
    msg <- paste0("For FGM copula, theta must be in [-1, 1]. Value provided: ", theta)
  } else if (copula == "Clayton" && theta <= 0) {
    is_valid <- FALSE
    msg <- paste0("For Clayton copula, theta must be > 0. Value provided: ", theta)
  } else if (copula == "Frank" && theta == 0) {
    is_valid <- FALSE
    msg <- paste0("For Frank copula, theta cannot be 0. Value provided: ", theta)
  } else if (copula == "Gumbel" && theta < 1) {
    is_valid <- FALSE
    msg <- paste0("For Gumbel copula, theta must be ≥ 1. Value provided: ", theta)
  } else if (copula == "Gaussian" && (theta <= -1 || theta >= 1)) {
    is_valid <- FALSE
    msg <- paste0("For Gaussian copula, theta must be in (-1, 1). Value provided: ", theta)
  }
  
  if (!is_valid) {
    message("Invalid theta value: ", msg)
    return(invisible(NULL))
  }
  
  # --- Package check ---
  if (!requireNamespace("copula", quietly = TRUE)) {
    message("Package 'copula' is required for simulation")
    return(invisible(NULL))
  }
  if (!requireNamespace("gamlss.dist", quietly = TRUE)) {
    message("Package 'gamlss.dist' is required for Simplex/Beta quantiles")
    return(invisible(NULL))
  }
  
  # --- Define Copula Object ---
  cop_obj <- switch(copula,
                    "FGM"     = copula::fgmCopula(theta, dim = 2),
                    "Clayton" = copula::claytonCopula(theta, dim = 2),
                    "Frank"   = copula::frankCopula(theta, dim = 2),
                    "Gumbel"  = copula::gumbelCopula(theta, dim = 2),
                    "Gaussian"= copula::normalCopula(theta, dim = 2)
  )
  
  # --- Generate Uniform Samples from Copula ---
  U <- copula::rCopula(n, copula = cop_obj)
  
  # --- Transform by Marginal Quantile Functions ---
  if (dist == "Beta") {
    # Check if Beta functions are available
    if (!exists("qBE")) {
      message("Beta quantile function (qBE) not found. Please load gamlss.dist package")
      return(invisible(NULL))
    }
    Y1 <- gamlss.dist::qBE(U[,1], mu = par1[1], sigma = par1[2])
    Y2 <- gamlss.dist::qBE(U[,2], mu = par2[1], sigma = par2[2])
  } else if (dist == "Simplex") {
    # Check if Simplex functions are available
    if (!exists("qSIMPLEX")) {
      message("Simplex quantile function (qSIMPLEX) not found. Please load gamlss.dist package")
      return(invisible(NULL))
    }
    Y1 <- gamlss.dist::qSIMPLEX(U[,1], mu = par1[1], sigma = par1[2])
    Y2 <- gamlss.dist::qSIMPLEX(U[,2], mu = par2[1], sigma = par2[2])
  }
  
  return(data.frame(y1 = Y1, y2 = Y2))
}
#
#-------------------------------------------------------------------------------