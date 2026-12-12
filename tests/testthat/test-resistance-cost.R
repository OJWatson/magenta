context("fitness cost of resistance")

test_that("cost tables are built for one, two and three loci", {

  cost <- function(n, c) {
    drug_list_create(resistance_flag = TRUE, number_of_resistance_loci = n,
                     cost_of_resistance = c)$cost_of_resistance
  }

  # bit 0 is the first resistance locus
  expect_equal(cost(1, 0.5), c(1, 0.5))
  expect_equal(cost(2, c(0.9, 0.5)), c(1, 0.9, 0.5, 0.45))
  expect_equal(cost(3, c(0.9, 0.5, 0.8)),
               c(1, 0.9, 0.5, 0.45, 0.8, 0.72, 0.4, 0.36))
})

test_that("a strain's relative contribution reads every resistance locus", {

  # one resistance locus at position 0
  rc1 <- function(b) test_relative_contribution(as.raw(b), 3L, 0L, c(1, 0.5))
  expect_equal(rc1(c(0, 0, 0)), 1)
  expect_equal(rc1(c(1, 0, 0)), 0.5)
  expect_equal(rc1(c(0, 1, 1)), 1)

  # two resistance loci next to each other, at positions 0 and 1
  tab <- c(1, 0.9, 0.5, 0.45)
  rc2 <- function(b) test_relative_contribution(as.raw(b), 4L, c(0L, 1L), tab)
  expect_equal(rc2(c(0, 0, 0, 0)), 1)
  expect_equal(rc2(c(1, 0, 0, 0)), 0.9)
  expect_equal(rc2(c(0, 1, 0, 0)), 0.5)
  expect_equal(rc2(c(1, 1, 0, 0)), 0.45)
  expect_equal(rc2(c(0, 0, 1, 1)), 1)

  # two resistance loci apart, at positions 1 and 3, so position 2 must be ignored
  rc3 <- function(b) test_relative_contribution(as.raw(b), 5L, c(1L, 3L), tab)
  expect_equal(rc3(c(1, 0, 1, 0, 1)), 1)
  expect_equal(rc3(c(0, 1, 0, 0, 0)), 0.9)
  expect_equal(rc3(c(0, 0, 0, 1, 0)), 0.5)
  expect_equal(rc3(c(0, 1, 1, 1, 0)), 0.45)
})

test_that("a fitness cost at a single resistance locus changes a run", {
  skip_on_cran()

  hk <- housekeeping_list_create(quiet = TRUE, quiet_test = TRUE, cluster = TRUE)
  run <- function(cost) {
    dl <- drug_list_create(resistance_flag = TRUE, number_of_resistance_loci = 1,
                           cost_of_resistance = cost, absolute_fitness_cost_flag = TRUE)
    pipeline(EIR = 20, N = 300, years = 0.5, num_loci = 2, plaf = c(0.5, 0.5),
             drug_list = dl, seed = 5L, housekeeping_list = hk)
  }
  expect_false(identical(run(1)$Loggers, run(0.1)$Loggers))
})

test_that("the default drug has an lpf value for each genotype at its locus", {
  drug <- drug_create_default_no_resistance()
  expect_equal(drug$lpf, c(1, 1))
  expect_length(drug$lpf, 2^length(drug$barcode_positions))
})

test_that("a drug whose lpf table does not cover its barcode positions is refused", {
  drug <- drug_create(prob_of_lpf = 1, barcode_res_pos = 0, prophylactic_pos = 0)
  expect_error(drug_list_create(drugs = list(drug)), "lpf values")
  expect_silent(drug_list_create(drugs = list(drug_create_dhappq(), drug_create_al(),
                                              drug_create_asaq())))
})
