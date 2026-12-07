context("malariasimulation biting options")

hk <- housekeeping_list_create(quiet = TRUE, quiet_test = TRUE, cluster = TRUE)

test_that("both options are off by default and turning them off changes nothing", {
  skip_on_cran()

  mpl <- model_param_list_create()
  expect_null(mpl$zeta_groups)
  expect_false(mpl$bite_once_a_day)

  a <- pipeline(EIR = 20, N = 500, years = 0.5, num_loci = 2, seed = 21L,
                housekeeping_list = hk)
  b <- pipeline(EIR = 20, N = 500, years = 0.5, num_loci = 2, seed = 21L,
                housekeeping_list = hk, biting_groups = NULL, bite_once_a_day = FALSE)
  expect_identical(a$Loggers, b$Loggers)
})

test_that("biting groups are the Gauss-Hermite nodes with their weights", {
  skip_on_cran()

  expect_error(model_param_list_create(biting_groups = 2.5))
  expect_error(model_param_list_create(biting_groups = 0))

  mpl <- model_param_list_create(biting_groups = 5)
  h <- statmod::gauss.quad.prob(5, dist = "normal")
  expect_equal(mpl$zeta_groups, exp(-1.67 / 2 + sqrt(1.67) * h$nodes))
  expect_equal(mpl$zeta_group_weights, h$weights)
  expect_equal(sum(mpl$zeta_group_weights * mpl$zeta_groups), 1, tolerance = 1e-3)

  # each group's zeta lies in its own equilibrium bracket, so a person's bracket is their group
  for (n in c(3, 5, 7)) {
    mpl <- model_param_list_create(biting_groups = n)
    eq <- equilibrium_init_create(age_vector = c(0, 5, 20, 60), het_brackets = n, ft = 0.2,
                                  EIR = 10, model_param_list = mpl)
    expect_equal(findInterval(mpl$zeta_groups, eq$het_bounds) + 1, seq_len(n))
  }

  # the initial population and the newborns of a year only have the groups' biting rates
  fs <- pipeline(EIR = 20, N = 3000, years = 1, num_loci = 2, seed = 22L, full_save = TRUE,
                 housekeeping_list = hk, biting_groups = 5)
  z <- fs$population_List$Zetas
  mpl <- model_param_list_create(biting_groups = 5)
  expect_setequal(unique(z), mpl$zeta_groups)
  p <- as.numeric(table(factor(z, levels = mpl$zeta_groups)))
  expect_equal(p / sum(p), mpl$zeta_group_weights, tolerance = 0.05)

  # the groups must match the equilibrium's
  mpl <- model_param_list_create(biting_groups = 3)
  eqSS <- equilibrium_ss_create(equilibrium_init_create(
    age_vector = c(0, 5, 20, 60), het_brackets = 5, ft = 0.2, EIR = 10, model_param_list = mpl))
  pl <- param_list_simulation_init_create(
    N = 100, eqSS = eqSS, barcode_list = barcode_list_create(num_loci = 2, plaf = rep(0.5, 2),
                                                             prob_crossover = rep(0.5, 2)),
    spatial_list = spl_create(), housekeeping_list = hk, drug_list = drug_list_create(),
    nmf_list = nmf_list_create(), vector_adaptation_list = vector_adaptation_list_create(2),
    mpl = mpl)
  expect_error(simulation_R(pl, seed = 1L), "biting_groups")
})

test_that("bite_once_a_day draws at most one infection per person a day", {
  skip_on_cran()

  expect_equal(test_bites_in_a_day(5L, FALSE), 5L)
  expect_equal(test_bites_in_a_day(5L, TRUE), 1L)
  expect_equal(test_bites_in_a_day(1L, TRUE), 1L)
  expect_equal(test_bites_in_a_day(0L, TRUE), 0L)

  # it is kept in saved states
  fs <- pipeline(EIR = 20, N = 300, years = 0.2, num_loci = 2, seed = 23L, full_save = TRUE,
                 housekeeping_list = hk, bite_once_a_day = TRUE)
  expect_true(fs$parameters_List$g_bite_once_a_day)
})
