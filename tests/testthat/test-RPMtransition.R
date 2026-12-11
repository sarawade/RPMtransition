test_that("output is a data frame with one row per sample size", {
  out <- RPMtransition(n = c(50, 100, 500), loss = "MAP", model = "DP")
  
  expect_s3_class(out, "data.frame")
  expect_equal(nrow(out), 3)
  expect_named(
    out,
    c("n", "loss", "model", "parameter", "parameter_name", "method", "message")
  )
})

test_that("MAP / DP asymptotic transition is n / e", {
  out <- RPMtransition(n = 100, loss = "MAP", model = "DP")
  expect_equal(out$parameter, 100 / exp(1))
  expect_equal(out$parameter_name, "alpha")
  expect_equal(out$method, "asymptotic")
})

test_that("Binder / DP transition is a / b", {
  out <- RPMtransition(n = 100, loss = "Binder", model = "DP", a = 2, b = 1)
  expect_equal(out$parameter, 2)
})

test_that("Binder / PY transition matches the closed form", {
  out <- RPMtransition(n = 100, loss = "Binder", model = "PY", sigma = 0.25)
  expect_equal(out$parameter, 0.5)
})

test_that("Binder / OM transition matches the closed form", {
  out <- RPMtransition(n = 100, loss = "Binder", model = "OM", Lmax = 10)
  expect_equal(out$parameter, 1 / 8)
  expect_equal(out$parameter_name, "gamma")
})

test_that("VI lower bound / DP asymptotic transition is n^(a / (a + b))", {
  out <- RPMtransition(n = 100, loss = "VI.lb", model = "DP")
  expect_equal(out$parameter, 10)
})

test_that("a vector L must have length 1 or length(n)", {
  expect_error(
    RPMtransition(n = c(10, 20), loss = "MAP", model = "DP", L = c(10, 20, 30)),
    "length"
  )
})

test_that("required arguments are checked", {
  expect_error(RPMtransition(n = 100, loss = "MAP", model = "PY"), "sigma")
  expect_error(RPMtransition(n = 100, loss = "MAP", model = "OM"), "Lmax")
  expect_error(RPMtransition(n = 100, loss = "MAP", model = "MFM"), "prior")
})

test_that("invalid loss or model is rejected", {
  expect_error(RPMtransition(n = 100, loss = "nonsense", model = "DP"))
  expect_error(RPMtransition(n = 100, loss = "MAP", model = "nonsense"))
})
