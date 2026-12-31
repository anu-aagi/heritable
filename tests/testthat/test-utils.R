test_that("Helper functions working with asreml", {
  skip_if_not_installed("asreml")
  skip_on_ci()
  skip_on_cran()

  asreml_model_random <- readRDS(test_path("fixtures/asreml_model_random.rds"))
  asreml_model_grm <- readRDS(test_path("fixtures/asreml_model_grm.rds"))
  asreml_model_fixed <- fit_counterpart_model(
    asreml_model_random,
    target = "gen"
  )

  # Can we pull out the correct terms?
  # Can we fit the counter model?
  expect_named(
    pull_terms_without_specials(asreml_model_random),
    c("fixed", "random")
  )
  expect_true(
    "gen" %in% pull_terms_without_specials(asreml_model_random)$random
  )
  expect_true("gen" %in% pull_terms_without_specials(asreml_model_fixed)$fixed)
  expect_true("gen" %in% pull_terms_without_specials(asreml_model_grm)$random)
})


test_that("Helper functions working with lme4", {
  skip_on_cran()
  skip_if_not_installed("lme4")

  lme4_lettuce <- readRDS(test_path("fixtures/lettuce_lme4.rds"))
  lmer_model_random <- readRDS(test_path("fixtures/lmer_model_random.rds"))
  lmer_model_fixed <- fit_counterpart_model(lmer_model_random, target = "gen")

  # Can we pull out the correct terms?
  # Can we fit the counter model
  expect_named(
    pull_terms_without_specials(lmer_model_random),
    c("fixed", "random")
  )
  expect_true("gen" %in% pull_terms_without_specials(lmer_model_random)$random)
  expect_true("gen" %in% pull_terms_without_specials(lmer_model_fixed)$fixed)

  lm_model <- fit_counterpart_model(lme4_lettuce, target = "gen")
  expect_named(lm_model)
})


test_that("ginv_sym_sparse exact_psd_inv is scale-equivariant and handles rank-deficient/zero matrices", {
  # Full-rank SPD matrix and scale equivariance (including below sqrt(eps))
  A <- matrix(c(2, 1, 1, 2), nrow = 2, ncol = 2)
  A_inv <- solve(A)

  expect_equal(
    ginv_sym_sparse(A, exact_psd_inv = TRUE),
    A_inv,
    tolerance = 1e-12
  )

  for (scale in c(1e-12, 1e-6, 1, 1e6)) {
    expect_equal(
      ginv_sym_sparse(scale * A, exact_psd_inv = TRUE),
      A_inv / scale,
      tolerance = 1e-10
    )
  }

  # Rank-deficient PSD matrix (unscaled and small-scale)
  v <- c(1, 2, 3)
  B <- tcrossprod(v)
  B_pinv <- B / sum(v^2)^2

  for (scale in c(1, 1e-12)) {
    res <- ginv_sym_sparse(scale * B, exact_psd_inv = TRUE)
    expect_equal(res, B_pinv / scale, tolerance = 1e-10)
    expect_equal(
      (scale * B) %*% res %*% (scale * B),
      scale * B,
      tolerance = 1e-10
    )
  }

  # Zero matrix
  Z <- matrix(0, nrow = 3, ncol = 3)
  expect_equal(ginv_sym_sparse(Z, exact_psd_inv = TRUE), Z)
})
