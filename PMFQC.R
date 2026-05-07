

## ────────────────────────────────────────────────────────────────────────────
## Partial CEEMDAN Quantile Correlation (single control Z) — FULL SCRIPT
## Author: Shujaat Abbas;  Narasingha das; Tomiwa Sunday Adebayo
## Notes:
##   - Prefers ICEEMDAN (if available), else CEEMDAN, else EEMD (fallback).
##   - Computes local (kernel-weighted) quantile correlations between X and Y,
##     partially controlling for Z within each ICEEMDAN/CEEMDAN band (High/Mid/Low).
##   - Adds bootstrap-based p-values and plots a heatmap with significance stars.
## ────────────────────────────────────────────────────────────────────────────

rm(list = ls(all = TRUE))
options(warn = -1)

## ── Libraries ───────────────────────────────────────────────────────────────
library(readxl)      # read_excel
library(Rlibeemd)    # iceemdan()/ceemdan()/eemd()
library(lattice)     # levelplot
library(parallel)    # detectCores
options(mc.cores = detectCores())
set.seed(123)

## ── Load data ───────────────────────────────────────────────────────────────
# Expect a workbook with columns: COAL (Y), CPU (X), Z (control)
Data <- read_excel("DATA BRIC.xlsx")

## Pick series
Y <- Data$SM
X <- Data$ESGUI
Z <- Data$EPU     # single control variable named Z

## Clean NAs jointly across Y, X, Z
cc <- complete.cases(Y, X, Z)
Y  <- as.numeric(Y[cc])
X  <- as.numeric(X[cc])
Z  <- as.numeric(Z[cc])

## ── Quantiles grid ─────────────────────────────────────────────────────────
tau <- c(0.01, 0.05, 0.10, 0.20, 0.30,
         0.40, 0.50, 0.60, 0.70, 0.80,
         0.90, 0.95, 0.99)

## ── Decomposition helper: ICEEMDAN → CEEMDAN → EEMD ────────────────────────
decompose_bands <- function(series,
                            noise_strength = 0.2,
                            ensemble_size  = 250L,
                            num_siftings   = 50L,
                            num_imfs       = 0L,    # 0 = all IMFs for CEEMDAN/ICEEMDAN
                            verbose        = TRUE) {
  # sanitize
  num_imfs      <- as.integer(max(0L, num_imfs))
  ensemble_size <- as.integer(max(1L, ensemble_size))
  num_siftings  <- as.integer(max(1L, num_siftings))
  
  method_used <- NA_character_
  res <- NULL
  
  # Try ICEEMDAN first (if available)
  if (exists("iceemdan", mode = "function")) {
    res <- try(
      iceemdan(series,
               num_imfs        = num_imfs,
               noise_strength  = noise_strength,
               num_siftings    = num_siftings,
               ensemble_size   = ensemble_size),
      silent = TRUE
    )
    if (!inherits(res, "try-error")) {
      method_used <- "ICEEMDAN"
    } else {
      if (verbose) message("iceemdan() failed; falling back to ceemdan().")
      res <- NULL
    }
  } else {
    if (verbose) message("iceemdan() not found; using ceemdan() instead.")
  }
  
  # CEEMDAN second
  if (is.null(res) && exists("ceemdan", mode = "function")) {
    res <- try(
      ceemdan(series,
              num_imfs        = num_imfs,        # must be >= 0
              noise_strength  = noise_strength,
              num_siftings    = num_siftings,
              ensemble_size   = ensemble_size),
      silent = TRUE
    )
    if (!inherits(res, "try-error")) {
      method_used <- "CEEMDAN"
    } else {
      if (verbose) message("ceemdan() failed; falling back to eemd().")
      res <- NULL
    }
  }
  
  # Last resort: EEMD
  if (is.null(res)) {
    if (verbose) message("Using eemd() as last resort.")
    res <- eemd(series, ensemble_size = ensemble_size, noise_strength = noise_strength)
    method_used <- "EEMD"
  }
  
  # res is [T x (IMFs + residual)], keep IMFs only
  k <- max(1L, ncol(res) - 1L)
  d <- as.data.frame(res[, 1:k, drop = FALSE])
  colnames(d) <- paste0("IMF", seq_len(k))
  
  # Band indices with safeguards
  pick_idx <- function(from, to, maxk) {
    idx <- intersect(seq_len(maxk), from:to)
    if (!length(idx)) idx <- maxk
    idx
  }
  idx_high <- pick_idx(1, 2, k)              # IMF1–2 (high freq)
  idx_mid  <- pick_idx(3, 4, k)              # IMF3–4 (mid freq)
  idx_low  <- pick_idx(5, min(6, k), k)      # IMF5–6 (low freq)
  
  agg <- function(df, idx) rowSums(df[, idx, drop = FALSE])
  
  list(
    High    = agg(d, idx_high),
    Mid     = agg(d, idx_mid),
    Low     = agg(d, idx_low),
    .method = method_used
  )
}

## ── Decompose Y, X, Z ───────────────────────────────────────────────────────
bands_Y <- decompose_bands(Y, noise_strength = 0.2, ensemble_size = 250L, num_siftings = 50L, num_imfs = 0L, verbose = TRUE)
bands_X <- decompose_bands(X, noise_strength = 0.2, ensemble_size = 250L, num_siftings = 50L, num_imfs = 0L, verbose = TRUE)
bands_Z <- decompose_bands(Z, noise_strength = 0.2, ensemble_size = 250L, num_siftings = 50L, num_imfs = 0L, verbose = TRUE)

method_label <- bands_Y$.method   # for plot labels

## ── Local kernel & utilities ────────────────────────────────────────────────
K_epan <- function(z) { out <- 0.75 * (1 - z^2); out[abs(z) > 1] <- 0; out }

wcor <- function(x, y, w) {
  w <- w / sum(w)
  mx <- sum(w * x); my <- sum(w * y)
  vx <- sum(w * (x - mx)^2); vy <- sum(w * (y - my)^2)
  cv <- sum(w * (x - mx) * (y - my))
  if (vx <= .Machine$double.eps || vy <= .Machine$double.eps) return(NA_real_)
  cv / sqrt(vx * vy)
}

## Weighted residualization (partial-out Z) using WLS
wls_resid <- function(y, z, w) {
  Xmat <- cbind(1, z)   # intercept + Z
  W <- w / sum(w)
  WX <- sqrt(W) * Xmat
  Wy <- sqrt(W) * y
  QR <- qr(WX)
  beta <- qr.coef(QR, Wy)
  y - drop(Xmat %*% beta)
}

## Local partial quantile correlation at taus with weighted bootstrap
get_partial_qcorr <- function(yb, xb, zb, taus, Rboot = 500, h = 0.10) {
  n <- length(yb)
  Fy <- ecdf(yb)(yb)  # local window anchored on y-quantiles
  out <- t(sapply(taus, function(t) {
    z  <- (Fy - t) / h
    w  <- K_epan(z)
    if (sum(w) == 0) w <- K_epan((Fy - t) / (h * 1.5))
    if (sum(w) == 0) return(c(r = NA_real_, pval = NA_real_))
    
    # Partial residualization
    y_res <- wls_resid(yb, zb, w)
    x_res <- wls_resid(xb, zb, w)
    r_hat <- wcor(x_res, y_res, w)
    
    # Weighted bootstrap
    prob <- w / sum(w)
    boot_corr <- replicate(Rboot, {
      idx <- sample.int(n, size = n, replace = TRUE, prob = prob)
      yb_res <- wls_resid(yb[idx], zb[idx], w[idx])
      xb_res <- wls_resid(xb[idx], zb[idx], w[idx])
      suppressWarnings(cor(xb_res, yb_res, use = "complete.obs"))
    })
    boot_corr <- boot_corr[is.finite(boot_corr)]
    se <- sd(boot_corr)
    pval <- if (!is.finite(se) || se <= .Machine$double.eps) 1 else {
      zval <- r_hat / se
      2 * pnorm(-abs(zval))
    }
    c(r = r_hat, pval = pval)
  }))
  as.data.frame(out)
}

## ── Compute band-wise partial q-corr ────────────────────────────────────────
band_labels <- c("High","Mid","Low")
res_list <- lapply(band_labels, function(bl) {
  get_partial_qcorr(bands_Y[[bl]], bands_X[[bl]], bands_Z[[bl]],
                    taus = tau, Rboot = 500, h = 0.10)
})
names(res_list) <- band_labels

result_df <- data.frame(
  Quantile = tau,
  High     = res_list$High$r,
  Mid      = res_list$Mid$r,
  Low      = res_list$Low$r,
  pH       = res_list$High$pval,
  pM       = res_list$Mid$pval,
  pL       = res_list$Low$pval
)

## ── Plotting matrix with significance stars ─────────────────────────────────
beta_mat <- as.matrix(result_df[, c("High", "Mid", "Low")])
rownames(beta_mat) <- sprintf("%.2f", result_df$Quantile)
colnames(beta_mat) <- c("High", "Mid", "Low")

sig_mat <- matrix("", nrow = nrow(beta_mat), ncol = ncol(beta_mat),
                  dimnames = dimnames(beta_mat))
for (i in seq_len(nrow(beta_mat))) {
  for (j in seq_len(ncol(beta_mat))) {
    pval <- result_df[i, c("pH","pM","pL")[j]]
    if (is.finite(pval)) {
      if (pval < 0.05)      sig_mat[i,j] <- "**"
      else if (pval < 0.10) sig_mat[i,j] <- "*"
    }
  }
}

palette <- colorRampPalette(c("darkred","indianred","moccasin","lightblue","steelblue"))(25)
ylab_txt <- sprintf("Frequency Bands (%s)", method_label)

levelplot(beta_mat,
          col.regions = palette,
          panel = function(...) {
            panel.levelplot(...)
            for (i in 1:nrow(beta_mat)) {
              for (j in 1:ncol(beta_mat)) {
                if (sig_mat[i,j] != "") {
                  panel.text(i, j, sig_mat[i,j], cex = 1.4)
                }
              }
            }
          },
          xlab = "Quantiles (τ)",
          ylab = ylab_txt,
          main = sprintf("SM—ESGUI (control = EPU)", method_label)
)

## ── (Optional) Save results ─────────────────────────────────────────────────
# write.csv(result_df, "partial_ICEEMDAN_qcorr_results.csv", row.names = FALSE)
