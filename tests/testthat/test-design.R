## Fisher information by the full covariance matrix, for comparison
dense_var <- function(times, theta, r) {
  D <- abs(outer(times, times, "-")); Tm <- exp(-theta * D)
  V <- Tm + diag(r, length(times)); Vi <- solve(V)
  dV <- list(-(Tm + theta * D * Tm), Tm, diag(r, length(times)))  # log theta, log s, log H
  W <- lapply(dV, function(M) Vi %*% M)
  I <- matrix(0, 3, 3)
  for (a in 1:3) for (b in 1:3) I[a, b] <- 0.5 * sum(W[[a]] * t(W[[b]]))
  solve(I)[1, 1]
}

test_that("filter information equals the matrix formula", {
  set.seed(2)
  tt <- list(design.equal(40, 0.5, n.rep = 6), design.equal(50, 2),
             sort(c(runif(30, 0, 20), rep(3, 2), rep(9, 3))),
             design.equal(30, 1, n.rep = 5, rep.at = "spread"))
  for (x in tt) for (th in c(0.2, 1.5)) for (r in c(0.05, 1, 3))
    expect_equal(design.var(x, design.params(theta = th, noise.ratio = r))[1, 1],
                 dense_var(x, th, r), tolerance = 1e-8)
})

test_that("variance depends on theta and gaps only through their product", {
  p1 <- design.params(theta = 1, noise.ratio = 0.5)
  p2 <- design.params(theta = 0.1, noise.ratio = 0.5)
  expect_equal(design.var(design.equal(60, 0.4, n.rep = 6), p1),
               design.var(design.equal(60, 4, n.rep = 6), p2), ignore_attr = TRUE)
})

test_that("design.equal gives N samples with the replicates where asked", {
  x <- design.equal(20, 2, n.rep = 4)
  expect_length(x, 20); expect_equal(sum(duplicated(x)), 4); expect_equal(max(x), 2 * 15)
  expect_equal(sum(duplicated(design.equal(20, 2, rep.ratio = 0.25, rep.at = "spread"))), 5)
  expect_error(design.equal(4, 1, n.rep = 2))
})

test_that("optimal gap without replicates is close to 0.3 / theta at low noise", {
  d <- design.optimal(design.params(theta = 2, noise.ratio = 0.01), N = 200, rep.ratios = 0)
  expect_gt(d$common$gap * 2, 0.2); expect_lt(d$common$gap * 2, 0.4)
})

test_that("common design of one series equals its own design", {
  d <- design.optimal(design.params(half.life = 5, noise.ratio = 0.5), N = 60)
  expect_equal(d$common$criterion, d$individual$var, tolerance = 1e-3)
  expect_equal(d$lower.bound, d$common$criterion, tolerance = 1e-3)
})

test_that("duration limit is respected", {
  p <- design.params(half.life = c(5, 50), noise.ratio = 0.5)
  d <- design.optimal(p, N = 50, max.duration = 60)
  expect_lte(d$common$duration, 60 + 1e-8)
  expect_true(d$common$at.duration.limit)
})

test_that("design.compare reports the loss of a user design", {
  p <- design.params(half.life = c(2, 10), noise.ratio = c(0.3, 1))
  cmp <- design.compare(list(a = design.equal(50, 1), b = design.equal(50, 4)), p)
  expect_true(all(cmp$summary$loss >= 1 - 1e-6))
})

test_that("parameters are recovered from simulated data", {
  set.seed(3)
  sim <- function(theta, H, n) {
    x <- numeric(n); x[1] <- rnorm(1)
    for (i in 2:n) x[i] <- exp(-theta) * x[i - 1] + rnorm(1, 0, sqrt(1 - exp(-2 * theta)))
    x + rnorm(n, 0, sqrt(H))
  }
  pilot <- rbind(data.frame(s = "A", t = 1:300, y = sim(0.3, 0.3, 300)),
                 data.frame(s = "B", t = 1:300, y = sim(0.1, 0.3, 300)))
  est <- design.params.fit(pilot, series = "s", time = "t", value = "y")
  expect_equal(est$table$theta, c(0.3, 0.1), tolerance = 0.5)
  expect_true(all(est$table$theta.lo < est$table$theta & est$table$theta.hi > est$table$theta))
  expect_equal(est$table$noise.ratio, c(0.3, 0.3), tolerance = 1)
})
