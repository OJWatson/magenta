context("vector density")

# reference runs made with magenta 1.5.5, before mosquito density and Q followed interventions
ref <- readRDS(test_path("fixtures", "vector_density_master.rds"))

test_that("relative mosquito density and Q from the deterministic model", {
  eq <- equilibrium_init_create(
    age_vector = c(seq(0, 10, 0.5), seq(11, 100, 2)), het_brackets = 5,
    ft = 0.3, EIR = 20, model_param_list = model_param_list_create(), quiet = TRUE
  )

  # no interventions
  none <- mu_fv_create(eq, ft = 0.3, itn_cov = 0, irs_cov = 0, years = 1)
  expect_true(all(none$rel_mv == 1))
  expect_true(all(none$Q == eq$Q0))

  # zero coverage through the deterministic model
  zero <- suppressMessages(mu_fv_create(eq, ft = 0.3, itn_cov = c(0, 0), irs_cov = c(0, 0), years = 2))
  expect_equal(zero$rel_mv, rep(1, 730), tolerance = 1e-6)
  expect_equal(zero$Q, rep(eq$Q0, 730), tolerance = 1e-10)

  # spraying from the second year lowers density and Q
  irs <- suppressMessages(mu_fv_create(eq, ft = 0.3, itn_cov = c(0, 0), irs_cov = c(0, 0.8), years = 2))
  expect_equal(irs$rel_mv[1:364], rep(1, 364), tolerance = 1e-6)
  expect_lt(mean(irs$rel_mv[366:730]), 0.9)
  expect_true(all(irs$Q[400:730] < eq$Q0))
})

test_that("outputs without interventions are unchanged", {
  out <- suppressMessages(pipeline(EIR = 20, N = 1000, years = 1, num_loci = 2, seed = 31L))
  expect_equal(out$Loggers, ref$none)
})

test_that("spraying gives fewer infectious bites than before", {
  out <- suppressMessages(pipeline(EIR = 20, N = 1000, years = 1, num_loci = 2, seed = 31L, irs_cov = 0.8))
  expect_lt(out$Loggers$Treatments$daily_infectious_bite_counters, 0.7 * ref$irs_infectious_bites)
})
