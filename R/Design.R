## =============================================================================
## Sampling design for estimating the mean reversion rate of an OUSSM
##
## Model:  x(t) is an OU process with mean reversion rate theta and stationary
##         variance s; y = mu + x(t) + eps, eps ~ N(0, H).
## The asymptotic variance of log(theta-hat) depends on the design only through
## theta * (time gaps) and on the parameters only through theta and the noise
## ratio r = H / s, so every function here works with (theta, noise.ratio).
## Technical replicates are repeated sampling times (time gap 0).
## =============================================================================

## ---- Exact Fisher information through the Kalman filter --------------------
## For a Gaussian state-space model the innovations v_n ~ N(0, F_n) are
## independent, and the expected information is
##   I_kl = sum_n [ dF_n/dk dF_n/dl / (2 F_n^2) + E(dv_n/dk dv_n/dl) / F_n ],
## where F_n and its derivatives are deterministic and dv_n/dk = -da_n/dk is a
## linear function of the data.  We carry the joint covariance of
## (x_n, a_n, da_n/dk, k = 1..3) through the filter, so the information is
## exact (equal to 0.5 tr(V^-1 dV_k V^-1 dV_l)) and costs O(N) instead of
## O(N^3).  Parameters: (log theta, log s, log H); mu is orthogonal to them.
.oussm_info <- function(times, theta, noise.ratio) {
  times <- sort(as.numeric(times))
  N  <- length(times)
  dt <- diff(times)
  s  <- 1; H <- noise.ratio
  ds <- c(0, s, 0)                              # d s / d(log theta, log s, log H)
  dH <- c(0, 0, H)
  P  <- s; dP <- ds
  S  <- matrix(0, 5, 5); S[1, 1] <- s          # Cov of (x, a, d1, d2, d3)
  I  <- matrix(0, 3, 3)
  for (n in seq_len(N)) {
    F  <- P + H; dF <- dP + dH
    I  <- I + outer(dF, dF) / (2 * F^2) + S[3:5, 3:5] / F
    if (n == N) break
    K  <- P / F; dK <- (dP * F - P * dF) / F^2
    c0 <- exp(-theta * dt[n])
    dc <- c(-theta * dt[n] * c0, 0, 0)
    q  <- s * (1 - c0^2)
    dq <- ds * (1 - c0^2) - 2 * s * c0 * dc
    ## linear map z' = A z + b eps + e1 w
    A <- matrix(0, 5, 5)
    A[1, 1] <- c0
    A[2, 1] <- c0 * K; A[2, 2] <- c0 * (1 - K)
    b <- c(0, c0 * K, 0, 0, 0)
    for (k in 1:3) {
      g <- dc[k] * K + c0 * dK[k]               # coefficient of (x + eps)
      A[2 + k, 1] <- g
      A[2 + k, 2] <- dc[k] * (1 - K) - c0 * dK[k]
      A[2 + k, 2 + k] <- c0 * (1 - K)
      b[2 + k] <- g
    }
    S <- A %*% S %*% t(A) + H * outer(b, b)
    S[1, 1] <- S[1, 1] + q
    dP <- 2 * c0 * dc * P * (1 - K) + c0^2 * dP * (1 - K) - c0^2 * P * dK + dq
    P  <- c0^2 * P * (1 - K) + q
  }
  I
}

## Vectorised version: L problems at once (L = number of designs x parameter
## sets), all with the same number of samples N.  dt is an (N-1) x L matrix of
## time gaps (or a vector of length N-1, recycled), theta and noise.ratio have
## length L.  Returns the variance of log(theta-hat) for each problem (Inf
## when theta is not identified).  Algebraically identical to .oussm_info().
.var_logtheta_vec <- function(dt, theta, noise.ratio) {
  L <- max(length(theta), length(noise.ratio), if (is.matrix(dt)) ncol(dt) else 1)
  theta <- rep_len(theta, L); H <- rep_len(noise.ratio, L)
  if (!is.matrix(dt)) dt <- matrix(dt, ncol = 1)
  N <- nrow(dt) + 1
  one <- rep(1, L); zero <- rep(0, L)
  s <- one
  ds <- list(zero, s, zero); dH <- list(zero, zero, H)
  P <- s; dP <- ds
  ## covariance of z = (x, a, d1, d2, d3); only the upper triangle is used
  S <- vector("list", 25); dim(S) <- c(5, 5)
  for (i in 1:5) for (j in i:5) S[[i, j]] <- zero
  S[[1, 1]] <- s
  I <- matrix(list(zero), 3, 3)
  Sget <- function(i, j) if (i <= j) S[[i, j]] else S[[j, i]]
  for (n in seq_len(N)) {
    F <- P + H
    dF <- list(dP[[1]] + dH[[1]], dP[[2]] + dH[[2]], dP[[3]] + dH[[3]])
    for (k in 1:3) for (l in k:3)
      I[[k, l]] <- I[[k, l]] + dF[[k]] * dF[[l]] / (2 * F^2) + Sget(2 + k, 2 + l) / F
    if (n == N) break
    K  <- P / F
    dK <- lapply(1:3, function(k) (dP[[k]] * F - P * dF[[k]]) / F^2)
    d  <- if (ncol(dt) == 1) rep(dt[n, 1], L) else dt[n, ]
    c0 <- exp(-theta * d)
    dc <- list(-theta * d * c0, zero, zero)
    q  <- s * (1 - c0^2)
    dq <- lapply(1:3, function(k) ds[[k]] * (1 - c0^2) - 2 * s * c0 * dc[[k]])
    m  <- c0 * (1 - K)
    g  <- lapply(1:3, function(k) dc[[k]] * K + c0 * dK[[k]])
    h  <- lapply(1:3, function(k) dc[[k]] * (1 - K) - c0 * dK[[k]])
    ## rows of the linear map z' = A z + b eps + e1 w
    rows <- list(list(1, list(c0)),
                 list(c(1, 2), list(c0 * K, m)))
    for (k in 1:3) rows[[2 + k]] <- list(c(1, 2, 2 + k), list(g[[k]], h[[k]], m))
    b <- list(zero, c0 * K, g[[1]], g[[2]], g[[3]])
    Snew <- S
    for (i in 1:5) for (j in i:5) {
      ri <- rows[[i]]; rj <- rows[[j]]
      acc <- H * b[[i]] * b[[j]]
      for (u in seq_along(ri[[1]])) {
        p <- ri[[1]][u]; cp <- ri[[2]][[u]]
        for (v in seq_along(rj[[1]])) acc <- acc + cp * rj[[2]][[v]] * Sget(p, rj[[1]][v])
      }
      Snew[[i, j]] <- acc
    }
    Snew[[1, 1]] <- Snew[[1, 1]] + q
    S <- Snew
    dP <- lapply(1:3, function(k) 2 * c0 * dc[[k]] * P * (1 - K) + c0^2 * dP[[k]] * (1 - K) -
                   c0^2 * P * dK[[k]] + dq[[k]])
    P <- c0^2 * P * (1 - K) + q
  }
  a11 <- I[[1, 1]]; a12 <- I[[1, 2]]; a13 <- I[[1, 3]]
  a22 <- I[[2, 2]]; a23 <- I[[2, 3]]; a33 <- I[[3, 3]]
  cof <- a22 * a33 - a23^2
  det <- a11 * cof - a12 * (a12 * a33 - a23 * a13) + a13 * (a12 * a23 - a22 * a13)
  v <- cof / det
  bad <- !is.finite(v) | v <= 0 | det <= 1e-10 * a11 * a22 * a33
  v[bad] <- Inf
  v
}

## Variance of log(theta-hat) for one design and one parameter set.
.var_logtheta <- function(times, theta, noise.ratio)
  .var_logtheta_vec(diff(sort(as.numeric(times))), theta, noise.ratio)

## time gaps of equally spaced designs with n.rep replicates: (N-1) x length(gap)
.equal_dt <- function(N, gap, n.rep, rep.at) {
  pattern <- diff(design.equal(N, 1, n.rep = n.rep, rep.at = rep.at))
  outer(pattern, gap)
}

## ---- Parameter table -------------------------------------------------------
#' Parameter table for sampling design
#'
#' Builds the table of parameter values used by [design.optimal()],
#' [design.compare()] and [design.var()]. Each row is one series (an OTU, a
#' taxon, or whatever is measured), or one plausible parameter value for a
#' series; give several rows with weights to express uncertainty about a
#' series' parameters.
#'
#' Only the mean reversion rate and the noise ratio matter for the design:
#' the variance of \eqn{\log\hat\theta} does not depend on the scale of the
#' data or on the mean.
#'
#' @param theta Mean reversion rate(s), per unit of time. Give either `theta`
#'   or `half.life`.
#' @param half.life Half-life(s) of the process, \eqn{\log 2/\theta}, in the
#'   same time unit as the design.
#' @param noise.ratio Measurement error variance divided by the stationary
#'   variance of the process, \eqn{\sigma_\varepsilon^2/\sigma^2_{\eta_\infty}}.
#'   Must be positive.
#' @param weight Relative weight of each row in the common design (default
#'   equal weights). Weights are normalised to sum to one.
#' @param name Optional names of the rows.
#' @return A data frame with columns `name`, `theta`, `half.life`,
#'   `noise.ratio` and `weight`.
#' @examples
#' design.params(half.life = c(1, 3, 10), noise.ratio = c(0.25, 0.5, 1),
#'               name = c("fast", "medium", "slow"))
#' @export
design.params <- function(theta = NULL, half.life = NULL, noise.ratio,
                          weight = NULL, name = NULL) {
  if (is.null(theta) == is.null(half.life))
    stop("give exactly one of 'theta' and 'half.life'")
  if (is.null(theta)) theta <- log(2) / half.life
  n <- max(length(theta), length(noise.ratio))
  theta <- rep_len(theta, n); noise.ratio <- rep_len(noise.ratio, n)
  if (is.null(weight)) weight <- rep(1, n)
  weight <- rep_len(weight, n)
  if (is.null(name)) name <- paste0("series", seq_len(n))
  if (any(!is.finite(theta) | theta <= 0)) stop("'theta' must be positive")
  if (any(!is.finite(noise.ratio) | noise.ratio <= 0))
    stop("'noise.ratio' must be positive (use a small value such as 0.01 for nearly error-free data)")
  if (any(weight < 0) || sum(weight) <= 0) stop("weights must be non-negative and not all zero")
  data.frame(name = as.character(name), theta = theta, half.life = log(2) / theta,
             noise.ratio = noise.ratio, weight = weight / sum(weight),
             stringsAsFactors = FALSE)
}

.check_params <- function(params) {
  if (!is.data.frame(params) || !all(c("theta", "noise.ratio") %in% names(params)))
    stop("'params' must be a data frame from design.params() (columns theta and noise.ratio)")
  if (is.null(params$name)) params$name <- paste0("series", seq_len(nrow(params)))
  if (is.null(params$weight)) params$weight <- 1
  params$weight <- params$weight / sum(params$weight)
  params
}

## ---- Designs ---------------------------------------------------------------
#' Equally spaced sampling design with technical replicates
#'
#' Sampling times for `N` samples in total, of which `n.rep` are technical
#' replicates (repeated measurements of an existing sample) and the rest are
#' taken at distinct times `gap` apart.
#'
#' @param N Total number of samples (measurements), including replicates.
#' @param gap Time between consecutive distinct sampling times.
#' @param n.rep Number of replicates. Alternatively give `rep.ratio`.
#' @param rep.ratio Fraction of the `N` samples used as replicates.
#' @param rep.at Where the replicates go: `"end"` (all at the last time point,
#'   the default and the design studied in the paper), `"start"`, or
#'   `"spread"` (one replicate at each of `n.rep` time points spread evenly
#'   over the study).
#' @param start Time of the first sample.
#' @return A sorted numeric vector of length `N`; repeated values are
#'   replicates.
#' @examples
#' design.equal(N = 20, gap = 2, n.rep = 3)
#' @export
design.equal <- function(N, gap, n.rep = NULL, rep.ratio = 0,
                         rep.at = c("end", "start", "spread"), start = 0) {
  rep.at <- match.arg(rep.at)
  if (is.null(n.rep)) n.rep <- round(rep.ratio * N)
  n.rep <- as.integer(n.rep)
  Nt <- N - n.rep
  if (Nt < 3) stop("at least three distinct sampling times are needed")
  tt <- start + (0:(Nt - 1)) * gap
  if (n.rep == 0) return(tt)
  extra <- switch(rep.at,
                  end    = rep(tt[Nt], n.rep),
                  start  = rep(tt[1], n.rep),
                  spread = tt[unique(round(seq(1, Nt, length.out = n.rep)))])
  if (rep.at == "spread" && length(extra) < n.rep)
    extra <- c(extra, rep(tt[Nt], n.rep - length(extra)))
  sort(c(tt, extra))
}

#' Variance of the estimated mean reversion rate for given designs
#'
#' Asymptotic variance of \eqn{\log\hat\theta} (from the exact Fisher
#' information) for each design and each row of the parameter table. This is
#' approximately the squared relative error of \eqn{\hat\theta}.
#'
#' @param designs A numeric vector of sampling times (repeated times are
#'   replicates), or a named list of such vectors.
#' @param params A parameter table from [design.params()].
#' @return A matrix with one row per design and one column per parameter row.
#' @examples
#' p <- design.params(half.life = c(1, 5), noise.ratio = 0.5)
#' design.var(list(daily = design.equal(60, 1), weekly = design.equal(60, 7)), p)
#' @export
design.var <- function(designs, params) {
  params <- .check_params(params)
  if (!is.list(designs)) designs <- list(design = designs)
  if (is.null(names(designs))) names(designs) <- paste0("design", seq_along(designs))
  out <- t(sapply(designs, function(tt)
    mapply(function(th, r) .var_logtheta(tt, th, r), params$theta, params$noise.ratio)))
  if (nrow(params) == 1) out <- t(out)
  dimnames(out) <- list(names(designs), params$name)
  out
}

## weighted geometric mean of the variances
.gm <- function(v, w) if (any(!is.finite(v[w > 0]))) Inf else exp(sum(w * log(v)))

## ---- Optimal equal-gap design ---------------------------------------------
## Variances of all K series for equally spaced designs with n.rep replicates
## and the gaps in `gap`: a length(gap) x K matrix.
.equal_var_matrix <- function(N, gap, n.rep, rep.at, params) {
  G <- length(gap); K <- nrow(params)
  dt <- .equal_dt(N, rep(gap, times = K), n.rep, rep.at)
  matrix(.var_logtheta_vec(dt, rep(params$theta, each = G), rep(params$noise.ratio, each = G)), G, K)
}

## Minimise f(log gap) on [a, b] starting from a bracketing grid point.
.refine <- function(f, a, b) {
  if (b - a < 1e-9) return(list(x = a, value = f(a)))
  o <- optimize(function(x) { y <- f(x); if (is.finite(y)) log(y) else 1e300 }, c(a, b), tol = 1e-4)
  list(x = o$minimum, value = exp(o$objective))
}

#' Optimal equally spaced sampling design
#'
#' Finds the equally spaced design with technical replicates that minimises
#' the asymptotic variance of \eqn{\log\hat\theta}, for each row of the
#' parameter table separately and for all rows together. The common design
#' minimises the weighted geometric mean of the variances,
#' \eqn{\exp\{\sum_k w_k \log \mathrm{Var}_k(\log\hat\theta)\}}, which gives
#' each series the same weight on the relative scale.
#'
#' @param params A parameter table from [design.params()].
#' @param N Total number of samples, including replicates.
#' @param max.duration Longest possible study, in the time unit of `theta`
#'   (default no limit). A design with gap `g` and `n.rep` replicates spans
#'   `(N - n.rep - 1) * g`.
#' @param min.gap Shortest feasible time between samples (default
#'   `0.01 / max(theta)`, far below any optimal gap).
#' @param rep.ratios Replicate fractions to consider (default 0 to 0.5 in
#'   steps of 0.05). Use `0` for designs without replicates.
#' @param rep.at Where the replicates go; see [design.equal()].
#' @param tol Designs whose criterion is within this fraction of the best
#'   are reported as nearly optimal (default 0.1, i.e. 10 percent).
#' @param n.grid Number of gaps evaluated for each replicate fraction before
#'   the optimum is refined.
#' @param common.only If `TRUE`, only the best common design is computed
#'   (faster; used internally).
#' @return An object of class `"oussm_design"`: a list with `common` (the best
#'   common design), `individual` (the best design for each row),
#'   `lower.bound` (the criterion if every row had its own best design),
#'   `near` (gaps and replicate fractions within `tol` of the best common
#'   design), `grid` (the criterion over the evaluated designs), `schedule`
#'   (sampling times of the best common design) and the inputs.
#' @importFrom stats optimize setNames uniroot
#' @importFrom utils head
#' @examples
#' p <- design.params(half.life = c(2, 5, 20), noise.ratio = c(0.3, 0.5, 1))
#' d <- design.optimal(p, N = 60, max.duration = 120)
#' d
#' head(design.schedule(d))
#' @export
design.optimal <- function(params, N, max.duration = Inf, min.gap = NULL,
                           rep.ratios = seq(0, 0.5, by = 0.05),
                           rep.at = c("end", "start", "spread"),
                           tol = 0.1, n.grid = 40, common.only = FALSE) {
  rep.at <- match.arg(rep.at)
  params <- .check_params(params)
  K <- nrow(params); w <- params$weight
  if (N < 4) stop("N must be at least 4")
  if (is.null(min.gap)) min.gap <- 0.01 / max(params$theta)
  n.reps <- sort(unique(pmin(round(rep.ratios * N), N - 3)))
  gap.hi <- function(nr) {               # duration limit, else 20 time scales of the slowest series
    hi <- 20 / min(params$theta)
    if (is.finite(max.duration)) hi <- min(hi, max.duration / (N - nr - 1))
    hi
  }
  if (gap.hi(max(n.reps)) < min.gap) stop("'max.duration' is too short for 'min.gap' with this many samples")

  ## grid of (n.rep, gap); keep each series' variance
  grid <- list(); Vg <- list()
  for (nr in n.reps) {
    hi <- gap.hi(nr); if (hi < min.gap) next
    gaps <- exp(seq(log(min.gap), log(hi), length.out = n.grid))
    V <- .equal_var_matrix(N, gaps, nr, rep.at, params)
    crit <- apply(V, 1, .gm, w = w)
    grid[[length(grid) + 1]] <- data.frame(n.rep = nr, rep.ratio = nr / N, gap = gaps, criterion = crit)
    Vg[[length(Vg) + 1]] <- list(n.rep = nr, gaps = gaps, V = V, crit = crit)
  }
  grid <- do.call(rbind, grid)
  if (!any(is.finite(grid$criterion))) stop("no design with a finite variance was found; check the parameters and limits")

  ## refine the gap for one n.rep around its best grid point
  refine_nr <- function(cell, f) {
    vals <- vapply(seq_along(cell$gaps), function(j) f(j), numeric(1))
    j <- which.min(vals); lg <- log(cell$gaps)
    r <- .refine(function(x) f(x, exact = TRUE), lg[max(1, j - 1)], lg[min(length(lg), j + 1)])
    if (r$value < vals[j]) list(gap = exp(r$x), value = r$value) else list(gap = cell$gaps[j], value = vals[j])
  }
  common_f <- function(cell) function(x, exact = FALSE) {
    if (!exact) return(cell$crit[x])
    .gm(.equal_var_matrix(N, exp(x), cell$n.rep, rep.at, params)[1, ], w)
  }
  ## common design: refine the best two replicate numbers
  ord <- order(vapply(Vg, function(c) min(c$crit), numeric(1)))
  best <- NULL
  for (i in head(ord, 2)) {
    r <- refine_nr(Vg[[i]], common_f(Vg[[i]]))
    if (is.null(best) || r$value < best$criterion)
      best <- list(n.rep = Vg[[i]]$n.rep, rep.ratio = Vg[[i]]$n.rep / N, gap = r$gap, criterion = r$value)
  }
  tt.best <- design.equal(N, best$gap, n.rep = best$n.rep, rep.at = rep.at)
  best$duration <- diff(range(tt.best))
  best$var <- setNames(.equal_var_matrix(N, best$gap, best$n.rep, rep.at, params)[1, ], params$name)
  best$at.duration.limit <- is.finite(max.duration) && best$duration >= 0.999 * max.duration
  if (common.only)
    return(structure(list(common = best, grid = grid, schedule = tt.best, params = params, N = N,
                          max.duration = max.duration, min.gap = min.gap, rep.at = rep.at,
                          near = list(tol = tol)), class = "oussm_design"))
  i0 <- which(vapply(Vg, `[[`, numeric(1), "n.rep") == 0)
  best$no.rep <- if (length(i0)) {
    r0 <- refine_nr(Vg[[i0]], common_f(Vg[[i0]])); list(gap = r0$gap, criterion = r0$value)
  } else list(gap = NA, criterion = NA)

  ## best design for each series
  ind <- do.call(rbind, lapply(seq_len(K), function(k) {
    mins <- vapply(Vg, function(c) min(c$V[, k]), numeric(1))
    bk <- NULL
    for (i in head(order(mins), 2)) {
      cell <- Vg[[i]]
      f <- function(x, exact = FALSE) {
        if (!exact) return(cell$V[x, k])
        .equal_var_matrix(N, exp(x), cell$n.rep, rep.at, params[k, , drop = FALSE])[1, 1]
      }
      r <- refine_nr(cell, f)
      if (is.null(bk) || r$value < bk$var) bk <- list(n.rep = cell$n.rep, gap = r$gap, var = r$value)
    }
    data.frame(name = params$name[k], theta = params$theta[k],
               noise.ratio = params$noise.ratio[k], weight = w[k],
               gap = bk$gap, theta.gap = params$theta[k] * bk$gap,
               n.rep = bk$n.rep, rep.ratio = bk$n.rep / N, var = bk$var,
               var.common = best$var[k], efficiency.common = bk$var / best$var[k],
               stringsAsFactors = FALSE)
  }))
  bound <- .gm(ind$var, w)

  ## nearly optimal designs: for each n.rep, the gap interval where the
  ## criterion is within tol of the best (end points by root finding)
  target <- log((1 + tol) * best$criterion)
  near.rows <- lapply(Vg, function(cell) {
    lc <- log(cell$crit); lg <- log(cell$gaps); inside <- which(lc <= target)
    if (!length(inside)) return(NULL)
    f <- function(x) log(.gm(.equal_var_matrix(N, exp(x), cell$n.rep, rep.at, params)[1, ], w)) - target
    j1 <- min(inside); j2 <- max(inside)
    lo <- if (j1 > 1) exp(uniroot(f, lg[c(j1 - 1, j1)])$root) else cell$gaps[1]
    hi <- if (j2 < length(lg)) exp(uniroot(f, lg[c(j2, j2 + 1)])$root) else cell$gaps[length(lg)]
    data.frame(n.rep = cell$n.rep, rep.ratio = cell$n.rep / N, gap.lo = lo, gap.hi = hi)
  })
  near.tab <- do.call(rbind, near.rows)
  near <- list(tol = tol, gap = c(min(near.tab$gap.lo), max(near.tab$gap.hi)),
               rep.ratio = range(near.tab$rep.ratio), table = near.tab)

  structure(list(common = best, individual = ind, lower.bound = bound, near = near,
                 grid = grid, schedule = tt.best, params = params, N = N,
                 max.duration = max.duration, min.gap = min.gap, rep.at = rep.at),
            class = "oussm_design")
}

#' @export
print.oussm_design <- function(x, digits = 3, ...) {
  b <- x$common
  cat("Optimal equally spaced design for", x$N, "samples and", nrow(x$params), "series\n")
  if (is.finite(x$max.duration)) cat("  limited to a study length of", format(x$max.duration), "\n")
  cat("\nBest common design (weighted geometric mean of Var(log theta-hat)):\n")
  cat(sprintf("  gap %s, %d replicates (%.0f%%) at the %s, study length %s\n",
              format(signif(b$gap, digits)), b$n.rep, 100 * b$rep.ratio,
              if (x$rep.at == "spread") "spread over the study" else x$rep.at,
              format(signif(b$duration, digits))))
  if (isTRUE(b$at.duration.limit))
    cat("  (the study-length limit is binding: a longer study would allow a longer gap)\n")
  cat(sprintf("  criterion %s; without replicates the best gap is %s (criterion %s, %.0f%% larger)\n",
              format(signif(b$criterion, digits)), format(signif(b$no.rep$gap, digits)),
              format(signif(b$no.rep$criterion, digits)), 100 * (b$no.rep$criterion / b$criterion - 1)))
  if (is.null(x$individual)) return(invisible(x))
  cat(sprintf("  within %.0f%% of the best: gaps %s to %s, replicate fractions %.2f to %.2f\n",
              100 * x$near$tol, format(signif(x$near$gap[1], digits)),
              format(signif(x$near$gap[2], digits)), x$near$rep.ratio[1], x$near$rep.ratio[2]))
  cat(sprintf("  %.0f%% above the bound attained if every series had its own best design\n",
              100 * (b$criterion / x$lower.bound - 1)))
  cat("\nBest design for each series:\n")
  ind <- x$individual[, c("name", "theta", "noise.ratio", "weight", "gap", "theta.gap",
                          "n.rep", "var", "efficiency.common")]
  print(format(ind, digits = digits), row.names = FALSE)
  cat("\n(efficiency.common = own best variance / variance under the common design)\n")
  invisible(x)
}

#' Sampling schedule of a design
#'
#' Returns the sampling times of the best common design, or of the best design
#' for one series, as a data frame with one row per sample.
#'
#' @param x An object from [design.optimal()].
#' @param which `"common"` (default) or the name of a series.
#' @return A data frame with columns `sample`, `time` and `replicate`
#'   (`TRUE` for a technical replicate of the previous sample).
#' @export
design.schedule <- function(x, which = "common") {
  stopifnot(inherits(x, "oussm_design"))
  tt <- if (identical(which, "common")) x$schedule else {
    r <- x$individual[x$individual$name == which, ]
    if (!nrow(r)) stop("no series called '", which, "'")
    design.equal(x$N, r$gap, n.rep = r$n.rep, rep.at = x$rep.at)
  }
  data.frame(sample = seq_along(tt), time = tt, replicate = c(FALSE, diff(tt) == 0))
}

#' @export
plot.oussm_design <- function(x, ...) {
  g <- x$grid[is.finite(x$grid$criterion), ]
  ratios <- sort(unique(g$rep.ratio))
  gaps <- sort(unique(signif(g$gap, 8)))
  op <- graphics::par(mfrow = c(1, 2), mar = c(4.2, 4.2, 2, 1)); on.exit(graphics::par(op))
  ## (a) criterion against gap, one line per replicate fraction
  cols <- grDevices::hcl.colors(length(ratios), "viridis")
  graphics::plot(g$gap, g$criterion, type = "n", log = "xy", xlab = "time gap",
                 ylab = "GM of Var(log theta-hat)", main = "Common criterion")
  for (i in seq_along(ratios)) {
    s <- g[g$rep.ratio == ratios[i], ]
    graphics::lines(s$gap, s$criterion, col = cols[i], lwd = 1.5)
  }
  graphics::points(x$common$gap, x$common$criterion, pch = 4, cex = 1.5, lwd = 2, col = "red")
  graphics::abline(h = x$lower.bound, lty = 3)
  graphics::legend("topright", legend = sprintf("%.0f%% reps", 100 * ratios[c(1, length(ratios))]),
                   col = cols[c(1, length(ratios))], lwd = 1.5, bty = "n", cex = 0.8)
  ## (b) each series' variance against gap, without replicates
  p <- x$params
  gmax <- max(g$gap[g$n.rep == x$common$n.rep])
  gg <- exp(seq(log(min(g$gap)), log(gmax), length.out = 40))
  V <- sapply(seq_len(nrow(p)), function(k)
    vapply(gg, function(gp) .var_logtheta(design.equal(x$N, gp, n.rep = x$common$n.rep, rep.at = x$rep.at),
                                          p$theta[k], p$noise.ratio[k]), numeric(1)))
  V <- matrix(V, nrow = length(gg))
  V[!is.finite(V)] <- NA
  graphics::matplot(gg, V, type = "l", lty = 1, col = "grey50", log = "xy", xlab = "time gap",
                    ylab = "Var(log theta-hat)", main = sprintf("Each series (%.0f%% reps)", 100 * x$common$rep.ratio))
  graphics::abline(v = x$common$gap, col = "red", lty = 2)
  invisible(x)
}

## ---- Comparing designs ------------------------------------------------------
#' Compare sampling designs
#'
#' Evaluates user-supplied designs, for example a design forced by practical
#' constraints or one the user thinks will work better, and reports how much
#' precision is lost relative to the best equally spaced design with the same
#' number of samples.
#'
#' @param designs A numeric vector of sampling times (repeated times are
#'   replicates), or a named list of such vectors.
#' @param params A parameter table from [design.params()].
#' @param best Optional result of [design.optimal()] to compare with. If not
#'   given, the best design is computed for each distinct number of samples,
#'   with the study length limited to `max.duration`.
#' @param max.duration,min.gap,... Passed to [design.optimal()] when `best` is
#'   not given.
#' @return A list with `var` (variance of \eqn{\log\hat\theta} for each design
#'   and series) and `summary`, one row per design: number of samples and
#'   replicates, study length, weighted geometric-mean variance (`criterion`),
#'   the criterion of the best design with the same number of samples, and
#'   their ratio (`loss`; 1.25 means 25 percent larger variance).
#' @examples
#' p <- design.params(half.life = c(2, 5, 20), noise.ratio = c(0.3, 0.5, 1))
#' design.compare(list(daily = design.equal(60, 1), every3 = design.equal(60, 3)), p)
#' @export
design.compare <- function(designs, params, best = NULL, max.duration = Inf, min.gap = NULL, ...) {
  params <- .check_params(params)
  if (!is.list(designs)) designs <- list(design = designs)
  if (is.null(names(designs))) names(designs) <- paste0("design", seq_along(designs))
  V <- design.var(designs, params)
  crit <- apply(V, 1, .gm, w = params$weight)
  Ns <- vapply(designs, length, integer(1))
  bests <- list()
  if (!is.null(best)) {
    stopifnot(inherits(best, "oussm_design"))
    for (n in unique(Ns)) bests[[as.character(n)]] <- best
    if (any(Ns != best$N)) warning("some designs have a different number of samples from 'best'")
  } else for (n in unique(Ns))
    bests[[as.character(n)]] <- design.optimal(params, N = n, max.duration = max.duration,
                                               min.gap = min.gap, common.only = TRUE, ...)
  bc <- vapply(as.character(Ns), function(n) bests[[n]]$common$criterion, numeric(1))
  summ <- data.frame(design = names(designs), N = Ns,
                     n.rep = vapply(designs, function(tt) sum(duplicated(sort(tt))), integer(1)),
                     duration = vapply(designs, function(tt) diff(range(tt)), numeric(1)),
                     criterion = crit, best.criterion = bc, loss = crit / bc,
                     row.names = NULL, stringsAsFactors = FALSE)
  structure(list(var = V, summary = summ, best = bests), class = "oussm_design_comparison")
}

#' @export
print.oussm_design_comparison <- function(x, digits = 3, ...) {
  cat("Variance of log(theta-hat) for each design and series:\n")
  print(signif(x$var, digits))
  cat("\nSummary (criterion = weighted geometric mean of the variances;\n",
      "loss = criterion / criterion of the best equally spaced design with the same N):\n", sep = "")
  print(format(x$summary, digits = digits), row.names = FALSE)
  invisible(x)
}
