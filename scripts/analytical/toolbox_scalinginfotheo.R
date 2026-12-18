# Information neutrality generates robust biological scaling in stochastic systems
# Andrea Tabi

# Model calibration (hours, J/h per cell).
N_grid <- 10^(10:16)
alpha_grid <- seq(1, 2, length.out = 100)
phi_grid <- 10^seq(-6, -2, length.out = 101)
k_grid <- c(1, 2, 4, 8, 16, 32, Inf)

R_ratio <- function(Nmax, alpha, phi, gamma = 1,
                    Bc = 3e-11 * 3600, dt = 0.1) {
  gamma * phi / Bc * Nmax^(alpha / 2 - 1) * sqrt(dt / 2)
}

# Signed density of the log ratio of two independent metabolic observations.
p_R <- function(r, R, log = FALSE) {
  u <- exp(abs(r))
  lp <- abs(r) + log1p((1 + u) / R) -
    2 * log1p(u) - expm1(abs(r)) / R
  if (log) lp else exp(lp)
}

# KL against a fixed, discrete reference ensemble. Equal weights by default.
kl_curve <- function(N0, alpha_grid, phi, weights = rep(1, length(alpha_grid))) {
  stopifnot(length(alpha_grid) >= 2, all(diff(alpha_grid) > 0),
            length(weights) == length(alpha_grid), all(weights > 0),
            sum(weights) > 0)
  weights <- weights / sum(weights)
  R_grid <- R_ratio(N0, alpha_grid, phi)

  p_pool <- function(r) {
    as.vector(outer(r, R_grid, p_R) %*% weights)
  }

  # Integrate using x = (exp(|r|)-1)/R and t = log(x).
  KL <- function(a) {
    R <- R_ratio(N0, a, phi)
    integrate(function(t) {
      x <- exp(t)
      r <- log1p(R * x)
      lp <- p_R(r, R, log = TRUE)
      2 * exp(lp) * (lp - log(p_pool(r))) / log(2) * R*x / (1 + R*x)
    }, log(min(1, 1/R, min(R_grid)/R)) - 30, log(40),
    rel.tol = 1e-8, abs.tol = 1e-10, subdivisions = 500L)$value
  }

  D <- vapply(alpha_grid, KL, numeric(1))
  i <- which.min(D)
  opt <- optimize(KL, range(alpha_grid[max(1,i-1):min(length(alpha_grid),i+1)]),
                  tol = 1e-8)
  a <- if (opt$objective < D[i]) opt$minimum else alpha_grid[i]
  R <- R_ratio(N0, a, phi)
  out <- data.frame(Nmax = N0, phi = phi, alpha = alpha_grid, D_KL = D)
  attr(out, "minimum") <- data.frame(
    Nmax = N0, phi = phi, alpha_min = a,
    D_KL_min = min(D[i], opt$objective), R = R, f = R/(1+R),
    beta_min = (1 + a/2*R)/(1+R), C = N0^(a-2)
  )
  out
}

kl_minimum <- function(N0, alpha_grid, phi, weights = rep(1, length(alpha_grid))) {
  attr(kl_curve(N0, alpha_grid, phi, weights), "minimum")
}

# Fisher information with respect to alpha at fixed N and phi.
fisher_alpha <- function(N0, alpha_grid, phi) {
  FI <- vapply(alpha_grid, function(a) {
    R <- R_ratio(N0, a, phi)
    integrate(function(t) {
      x <- exp(t)
      r <- log1p(R*x)
      u <- 1 + R*x
      score <- log(N0)/2 * (x - (1+u)/(1+u+R))
      2 * p_R(r, R) * score^2 * R*x/(1+R*x)
    }, log(min(1, 1/R)) - 30, log(40),
    rel.tol = 1e-8, abs.tol = 1e-10, subdivisions = 500L)$value
  }, numeric(1))
  data.frame(Nmax = N0, phi = phi, alpha = alpha_grid, FI_r = FI)
}

# Sweep phi, then maximize alpha_min along the KL-selected valley.
# 'minimum' is a function of N and phi returning one data frame row.
structural_ridge <- function(N_grid, phi_grid, minimum, tol = 1e-5,
                             refine_span = NULL, refine_boundary = TRUE) {
  valleys <- ridges <- vector("list", length(N_grid))
  for (j in seq_along(N_grid)) {
    N <- N_grid[j]
    message("log10(N) = ", log10(N))
    dd <- do.call(rbind, lapply(phi_grid, function(phi) minimum(N, phi)))
    i <- which.max(dd$alpha_min)
    best <- dd[i, , drop = FALSE]
    at_boundary <- i %in% c(1, length(phi_grid))
    if (refine_boundary || !at_boundary) {
      interval <- log10(phi_grid[max(1,i-1):min(length(phi_grid),i+1)])
      if (!is.null(refine_span)) {
        interval <- log10(phi_grid[i]) + c(-1,1)*refine_span
        interval <- pmax(min(log10(phi_grid)), pmin(max(log10(phi_grid)), interval))
      }
      opt <- optimize(function(lp) minimum(N, 10^lp)$alpha_min,
                      interval, maximum = TRUE, tol = tol)
      candidate <- minimum(N, 10^opt$maximum)
      if (candidate$alpha_min > best$alpha_min) best <- candidate
    }
    best$boundary <- best$phi == min(phi_grid) | best$phi == max(phi_grid)
    valleys[[j]] <- dd
    ridges[[j]] <- best
  }
  list(valley = do.call(rbind, valleys), ridge = do.call(rbind, ridges))
}

# Temporal coarse-graining: Bbar = Bc*N*(1 + R*Zk), Zk ~ Gamma(k, rate=k).
# For finite k, return the signed density of r = log(Bbar_next/Bbar).
# For k = Inf, return the Gaussian limiting density of q = sqrt(k)*r.
p_cg <- function(r, R, k) {
  stopifnot(length(R) == 1, R > 0, k >= 1)
  if (is.infinite(k)) return(dnorm(r, sd = sqrt(2)*R/(1+R)))
  stopifnot(k == as.integer(k))
  if (k == 1) return(p_R(r, R))

  r <- abs(r)
  u <- exp(r)
  x <- expm1(r)/R
  q <- k*(1+u)
  lp0 <- r - log(R) + 2*k*log(k) - 2*lgamma(k) - k*x
  ans <- numeric(length(r))
  for (j in 0:(k-1)) {
    m <- k-1-j
    lx <- if (m == 0) rep(0, length(x)) else m*log(x)
    lp <- lp0 + lchoose(k-1,j) + j*r + lx + lgamma(k+j) -
      (k+j)*log(q) + log1p(R*(k+j)/q)
    ans <- ans + exp(lp)
  }
  ans
}

# Common quadrature in log absolute return; for Inf use log absolute q.
# Folding and the common rescaling at a fixed k preserve KL divergence.
cg_analysis <- function(N_grid, phi_grid, alpha_grid, k_grid, n_t = 2800L) {
  R_lo <- min(R_ratio(max(N_grid), min(alpha_grid), min(phi_grid)),
              R_ratio(min(N_grid), min(alpha_grid), min(phi_grid)))
  t <- seq(log(min(R_lo,1)/sqrt(max(k_grid[is.finite(k_grid)])))-18,
           log(35), length.out = n_t)
  r <- exp(t)
  w <- rep(diff(t)[1], n_t)
  w[c(1,n_t)] <- w[c(1,n_t)]/2

  density_grid <- function(R, k) {
    P <- vapply(R, function(Ri) 2*r*p_cg(r, Ri, k), numeric(n_t))
    mass <- as.vector(crossprod(w, P))
    stopifnot(all(is.finite(P)), all(abs(mass-1) < 1e-4))
    sweep(P, 2, mass, "/")
  }

  minimum <- function(N, phi, k) {
    P <- density_grid(R_ratio(N, alpha_grid, phi), k)
    lp <- log(pmax(rowMeans(P), 1e-300))
    KL <- function(Q) {
      as.vector(crossprod(w, Q*(log(pmax(Q, 1e-300))-lp)))/log(2)
    }
    D <- KL(P)
    i <- which.min(D)
    opt <- optimize(function(a) KL(density_grid(R_ratio(N,a,phi), k)),
                    range(alpha_grid[max(1,i-1):min(length(alpha_grid),i+1)]),
                    tol = 1e-10)
    a <- if (opt$objective < D[i]) opt$minimum else alpha_grid[i]
    R <- R_ratio(N,a,phi)
    data.frame(Nmax=N, phi=phi, k=k, alpha_min=a,
               D_KL_min=min(D[i],opt$objective), R=R, f=R/(1+R),
               beta=(1+a/2*R)/(1+R), C=N^(a-2))
  }

  results <- lapply(k_grid, function(k) {
    message("Block size k = ", k)
    structural_ridge(N_grid, phi_grid, function(N, phi) minimum(N, phi, k),
                     tol = 1e-8)
  })
  list(valley = do.call(rbind, lapply(results, "[[", "valley")),
       ridge = do.call(rbind, lapply(results, "[[", "ridge")))
}


# Display infinity as a separate final category, not as a finite block size.
block_position <- function(k) match(k, k_grid)
block_labels <- c("1", "2", "4", "8", "16", "32", "Inf")
