## =============================================================================
## Parameters for sampling design from pilot or published data
## =============================================================================

## Kalman filter for the OUSSM, with replicates as zero time gaps and the filter
## started from the stationary distribution.  par = (log theta, log H,
## log sigma2, mu), sigma2 = diffusion variance (stationary variance
## sigma2 / (2 theta)).  Returns the negative log-likelihood or the
## innovations.
.oussm_filter <- function(par, y, dt, innovations = FALSE) {
  theta <- exp(par[1]); H <- exp(par[2]); sigma2 <- exp(par[3]); mu <- par[4]
  N <- length(y)
  Ct <- exp(-theta * dt); Qt <- sigma2 * (1 - Ct^2) / (2 * theta)
  a <- 0; P <- sigma2 / (2 * theta); ll <- 0
  v.all <- F.all <- numeric(N)
  for (n in seq_len(N)) {
    F <- P + H; v <- y[n] - mu - a
    ll <- ll + log(F) + v^2 / F
    v.all[n] <- v; F.all[n] <- F
    if (n < N) {
      K <- P / F
      a <- Ct[n] * (a + K * v)
      P <- Ct[n]^2 * P * (1 - K) + Qt[n]
    }
  }
  if (innovations) return(v.all / sqrt(F.all))
  0.5 * (ll + N * log(2 * pi))
}

## Bounded multi-start maximum likelihood fit.
.oussm_fit_bounded <- function(y, times, theta.bounds, theta.starts) {
  dt <- diff(times); v0 <- stats::var(y)
  lower <- c(log(theta.bounds[1]), log(1e-6 * v0), -Inf, min(y))
  upper <- c(log(theta.bounds[2]), log(10 * v0), Inf, max(y))
  best <- NULL
  for (th in theta.starts) for (fr in c(0.2, 0.5)) {
    ## sigma2 is bounded through the stationary variance: [1e-6, 10] x var(y)
    lw <- lower; up <- upper
    lw[3] <- log(1e-6 * v0 * 2 * theta.bounds[1]); up[3] <- log(10 * v0 * 2 * theta.bounds[2])
    p0 <- c(log(th), log(fr * v0), log((1 - fr) * v0 * 2 * th), mean(y))
    p0 <- pmin(pmax(p0, lw + 1e-8), up - 1e-8)
    o <- try(stats::optim(p0, .oussm_filter, y = y, dt = dt, method = "L-BFGS-B",
                          lower = lw, upper = up, control = list(maxit = 2000, factr = 1e5)),
             silent = TRUE)
    if (inherits(o, "try-error") || !is.finite(o$value)) next
    if (is.null(best) || o$value < best$value) best <- o
  }
  if (is.null(best)) return(NULL)
  p <- best$par
  list(theta = exp(p[1]), H = exp(p[2]), sigma2 = exp(p[3]), mu = p[4],
       stat.var = exp(p[3]) / (2 * exp(p[1])), par = p, nll = best$value,
       lower = lw, upper = up, y = y, times = times,
       at.bound = c(theta = p[1] - lw[1] < 0.01 || up[1] - p[1] < 0.01,
                    H = p[2] - lw[2] < 0.01 || up[2] - p[2] < 0.01))
}

## Profile-likelihood interval for theta within the theta bounds; an end that
## is not reached before the bound is returned as 0 or Inf.
.oussm_profile_ci <- function(fit, level = 0.95, n.grid = 30) {
  y <- fit$y; dt <- diff(fit$times); cut <- stats::qchisq(level, 1) / 2
  prof <- function(lt, start) {
    o <- try(stats::optim(start, function(p) .oussm_filter(c(lt, p), y, dt), method = "L-BFGS-B",
                          lower = fit$lower[2:4], upper = fit$upper[2:4]), silent = TRUE)
    if (inherits(o, "try-error")) list(value = Inf, par = start) else o
  }
  side <- function(direction) {
    lt.hat <- log(fit$theta)
    end <- if (direction < 0) fit$lower[1] else fit$upper[1]
    if (abs(end - lt.hat) < 1e-6) return(if (direction < 0) 0 else Inf)
    grid <- seq(lt.hat, end, length.out = n.grid)[-1]
    start <- fit$par[2:4]; prev.lt <- lt.hat; prev.d <- 0
    for (lt in grid) {
      o <- prof(lt, start)
      d <- max(0, o$value - fit$nll)
      if (d > cut) { w <- (cut - prev.d) / (d - prev.d); return(exp(prev.lt + w * (lt - prev.lt))) }
      start <- o$par; prev.lt <- lt; prev.d <- d
    }
    if (direction < 0) 0 else Inf
  }
  c(lower = side(-1), upper = side(+1))
}

## Innovation statistics: Q1 (Ljung-Box, innovations), Q2 (Ljung-Box, squared
## innovations), JB (Jarque-Bera); asymptotic p-values.
.innov_stats <- function(e, lags = 10) {
  e <- e[is.finite(e)]; n <- length(e)
  lb <- function(x) stats::Box.test(x, lag = min(lags, n - 2), type = "Ljung-Box")$statistic
  z <- (e - mean(e)) / sqrt(mean((e - mean(e))^2))
  sk <- mean(z^3); ku <- mean(z^4)
  c(Q1 = unname(lb(e)), Q2 = unname(lb(e^2)), JB = n / 6 * (sk^2 + (ku - 3)^2 / 4),
    skewness = sk, kurtosis = ku - 3)
}

.simulate_oussm <- function(fit) {
  tt <- fit$times; N <- length(tt); dt <- diff(tt)
  x <- numeric(N); x[1] <- stats::rnorm(1, 0, sqrt(fit$stat.var))
  for (n in seq_len(N - 1)) {
    c0 <- exp(-fit$theta * dt[n])
    x[n + 1] <- c0 * x[n] + stats::rnorm(1, 0, sqrt(fit$stat.var * (1 - c0^2)))
  }
  fit$mu + x + stats::rnorm(N, 0, sqrt(fit$H))
}

#' Estimate design parameters from pilot or published data
#'
#' Fits an OUSSM to each series of a pilot study or of published data from a
#' similar system, checks the fitted models, and returns the parameter table
#' needed by [design.optimal()]. Technical replicates are given as repeated
#' sampling times.
#'
#' Each series is fitted by bounded maximum likelihood with several starting
#' values. A 95\% profile-likelihood interval is computed for \eqn{\theta}.
#' The standardised one-step innovations are checked for serial dependence
#' (Ljung-Box statistic \eqn{Q_1}, lags 1-10), changing variance (\eqn{Q_2},
#' the same statistic for the squared innovations) and non-normality
#' (Jarque-Bera), with Benjamini-Hochberg correction over the series. With
#' `B > 0` the p-values are parametric-bootstrap p-values, as in Li, Kenney
#' and Gu; this refits every series `B` times and can be slow.
#'
#' A series is marked as used (`use = TRUE`) only if it passes all three
#' checks, its estimate of the measurement error variance is not on the
#' boundary, and its interval for \eqn{\theta} is bounded: the data must
#' determine \eqn{\theta}, because a single poorly determined fast rate can
#' dominate a common design.
#'
#' @param data A data frame in long format, one row per measurement.
#' @param series,time Names of the columns holding the series identifier and
#'   the sampling time.
#' @param value Name of the column holding the measurement on the scale of the
#'   model (for example log relative abundance). Alternatively give `counts`
#'   and `depth`.
#' @param counts,depth Names of columns holding read counts and the total read
#'   count of the sample. The value is then the log relative abundance, with
#'   zero counts replaced by 0.3 (Kenney, Gao and Gu, 2020).
#' @param theta.bounds Bounds for \eqn{\theta}, per unit of time (default
#'   `0.01 / span` to `5 / gap`, where `span` and `gap` are the median study
#'   length and median positive time gap of the series).
#' @param B Number of parametric-bootstrap replicates for the checks (default
#'   0: asymptotic p-values).
#' @param alpha Level of the checks after the Benjamini-Hochberg correction.
#' @return A list with `params` (the parameter table of the series used, ready
#'   for [design.optimal()]), `table` (one row per series with the estimates,
#'   interval, checks and the reason for any exclusion) and `fits`.
#' @examples
#' set.seed(1)
#' sim <- function(theta, H, n = 80) {
#'   x <- numeric(n); x[1] <- rnorm(1)
#'   for (i in 2:n) x[i] <- exp(-theta) * x[i - 1] + rnorm(1, 0, sqrt(1 - exp(-2 * theta)))
#'   x + rnorm(n, 0, sqrt(H))
#' }
#' pilot <- rbind(data.frame(taxon = "A", day = 1:80, y = sim(0.3, 0.3)),
#'                data.frame(taxon = "B", day = 1:80, y = sim(0.1, 0.5)))
#' est <- design.params.fit(pilot, series = "taxon", time = "day", value = "y")
#' est$table
#' design.optimal(est$params, N = 60)
#' @export
design.params.fit <- function(data, series, time, value = NULL, counts = NULL, depth = NULL,
                              theta.bounds = NULL, B = 0, alpha = 0.05) {
  stopifnot(is.data.frame(data), series %in% names(data), time %in% names(data))
  if (is.null(value)) {
    if (is.null(counts) || is.null(depth)) stop("give 'value', or 'counts' and 'depth'")
    yv <- log(ifelse(data[[counts]] == 0, 0.3, data[[counts]]) / data[[depth]])
  } else yv <- data[[value]]
  d <- data.frame(s = as.character(data[[series]]), t = as.numeric(data[[time]]), y = as.numeric(yv))
  d <- d[is.finite(d$t) & is.finite(d$y), ]
  d <- d[order(d$s, d$t), ]
  sp <- split(d, d$s)
  sp <- sp[vapply(sp, function(z) length(unique(z$t)) >= 10, logical(1))]
  if (!length(sp)) stop("no series with at least 10 distinct sampling times")
  if (is.null(theta.bounds)) {
    span <- stats::median(vapply(sp, function(z) diff(range(z$t)), numeric(1)))
    gp <- stats::median(unlist(lapply(sp, function(z) { g <- diff(unique(z$t)); g[g > 0] })))
    theta.bounds <- c(0.01 / span, 5 / gp)
  }
  starts <- exp(seq(log(theta.bounds[1]) + 1, log(theta.bounds[2]) - 1, length.out = 3))

  fits <- lapply(sp, function(z) .oussm_fit_bounded(z$y, z$t, theta.bounds, starts))
  rows <- lapply(names(sp), function(nm) {
    f <- fits[[nm]]
    if (is.null(f)) return(data.frame(name = nm, n = nrow(sp[[nm]]), n.rep = NA, theta = NA, theta.lo = NA,
                                      theta.hi = NA, half.life = NA, noise.ratio = NA, H.at.bound = NA,
                                      theta.at.bound = NA, p.Q1 = NA, p.Q2 = NA, p.JB = NA, skewness = NA,
                                      kurtosis = NA, stringsAsFactors = FALSE))
    ci <- .oussm_profile_ci(f)
    e <- .oussm_filter(f$par, f$y, diff(f$times), innovations = TRUE)
    st <- .innov_stats(e)
    if (B > 0) {
      Tb <- t(replicate(B, {
        fb <- f; fb$y <- .simulate_oussm(f)
        g <- .oussm_fit_bounded(fb$y, f$times, theta.bounds, f$theta)
        if (is.null(g)) rep(NA, 3) else .innov_stats(.oussm_filter(g$par, g$y, diff(g$times), TRUE))[1:3]
      }))
      p <- vapply(1:3, function(j) (1 + sum(Tb[, j] >= st[j], na.rm = TRUE)) / (1 + sum(is.finite(Tb[, j]))), numeric(1))
    } else {
      df <- min(10, length(e) - 2)
      p <- c(stats::pchisq(st[1], df, lower.tail = FALSE), stats::pchisq(st[2], df, lower.tail = FALSE),
             stats::pchisq(st[3], 2, lower.tail = FALSE))
    }
    data.frame(name = nm, n = length(f$y), n.rep = sum(diff(f$times) == 0),
               theta = f$theta, theta.lo = ci[1], theta.hi = ci[2],
               half.life = log(2) / f$theta, noise.ratio = f$H / f$stat.var,
               H.at.bound = f$at.bound["H"], theta.at.bound = f$at.bound["theta"],
               p.Q1 = p[1], p.Q2 = p[2], p.JB = p[3], skewness = st["skewness"], kurtosis = st["kurtosis"],
               stringsAsFactors = FALSE, row.names = NULL)
  })
  tab <- do.call(rbind, rows)
  ok <- is.finite(tab$theta) & !tab$H.at.bound
  for (cc in c("p.Q1", "p.Q2", "p.JB")) {
    adj <- rep(NA_real_, nrow(tab)); adj[ok] <- stats::p.adjust(tab[[cc]][ok], "BH")
    tab[[sub("p\\.", "padj.", cc)]] <- adj
  }
  reason <- character(nrow(tab))
  add <- function(cond, txt) reason[cond] <<- ifelse(reason[cond] == "", txt, paste(reason[cond], txt, sep = "; "))
  add(!is.finite(tab$theta), "fit failed")
  add(is.finite(tab$theta) & tab$H.at.bound, "measurement error on the boundary")
  add(ok & tab$padj.Q1 <= alpha, "serial dependence (Q1)")
  add(ok & tab$padj.Q2 <= alpha, "changing variance (Q2)")
  add(ok & tab$padj.JB <= alpha, "non-normal innovations (JB)")
  add(ok & !(tab$theta.lo > 0 & is.finite(tab$theta.hi)), "theta not determined (unbounded interval)")
  tab$use <- reason == ""
  tab$reason <- reason
  if (!any(tab$use)) warning("no series passed all checks; inspect $table")
  used <- tab[tab$use, ]
  params <- if (nrow(used)) design.params(theta = used$theta, noise.ratio = used$noise.ratio, name = used$name) else NULL
  list(params = params, table = tab, fits = fits, theta.bounds = theta.bounds)
}

#' Sensitivity of a design to the assumed rates
#'
#' A design chosen from estimated parameters is only as good as the
#' estimates. This function rescales all mean reversion rates by the given
#' factors and reports, for each factor, the best common design for the
#' rescaled rates and how much worse the chosen design is under them.
#'
#' @param x An object from [design.optimal()].
#' @param factors Factors by which all rates are multiplied (default 1/2,
#'   2/3, 3/2 and 2).
#' @return A data frame with one row per factor: the best common gap and
#'   replicate fraction under the rescaled rates, and `loss`, the criterion of
#'   the chosen design divided by that of the best design under the rescaled
#'   rates.
#' @examples
#' p <- design.params(half.life = c(2, 5, 20), noise.ratio = c(0.3, 0.5, 1))
#' d <- design.optimal(p, N = 60)
#' design.sensitivity(d)
#' @export
design.sensitivity <- function(x, factors = c(1 / 2, 2 / 3, 3 / 2, 2)) {
  stopifnot(inherits(x, "oussm_design"))
  rr <- sort(unique(x$grid$rep.ratio))
  do.call(rbind, lapply(factors, function(f) {
    p <- x$params; p$theta <- p$theta * f
    b <- design.optimal(p, N = x$N, max.duration = x$max.duration, min.gap = x$min.gap,
                        rep.ratios = rr, rep.at = x$rep.at, common.only = TRUE)
    chosen <- .gm(design.var(x$schedule, p)[1, ], p$weight)
    data.frame(factor = f, best.gap = b$common$gap, best.rep.ratio = b$common$rep.ratio,
               loss = chosen / b$common$criterion)
  }))
}
