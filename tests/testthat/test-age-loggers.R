test_that("by age loggers add up to the all age loggers", {
  skip_on_cran()

  hk <- housekeeping_list_create(quiet = TRUE, quiet_test = TRUE, cluster = TRUE)
  out <- pipeline(EIR = 20, N = 1000, years = 0.5, num_loci = 2, seed = 9L,
                  housekeeping_list = hk)
  lg <- out$Loggers

  by_age <- c("Infections_by_age", "Clinical_by_age", "Severe_by_age",
              "Treated_by_age", "N_by_age")
  expect_equal(lg$Age_band_breaks, c(0, 1, 2, 5, 10, 15, 20, 40) * 365)
  for (x in by_age) expect_length(lg[[x]], 8)

  expect_equal(sum(lg$Clinical_by_age), lg$Incidence)
  expect_equal(sum(lg$Severe_by_age), lg$Severe)
  expect_equal(sum(lg$N_by_age), 1000)
  expect_gt(sum(lg$Infections_by_age), 0)
  expect_gt(sum(lg$Treated_by_age), 0)

  # every clinical case is an infection and, without nmf, every treatment a clinical case
  expect_true(all(lg$Clinical_by_age <= lg$Infections_by_age))
  expect_true(all(lg$Treated_by_age <= lg$Clinical_by_age))

})

test_that("age bands can be set and each update period is logged on its own", {
  skip_on_cran()

  expect_error(housekeeping_list_create(age_band_breaks = c(1, 5)))
  expect_error(housekeeping_list_create(age_band_breaks = c(0, 5, 2)))

  hk <- housekeeping_list_create(quiet = TRUE, quiet_test = TRUE, cluster = TRUE,
                                 age_band_breaks = c(0, 5))
  out <- pipeline(EIR = 20, N = 500, years = 0.5, num_loci = 2, seed = 10L,
                  update_save = TRUE, update_length = 61, housekeeping_list = hk)
  lgs <- lapply(out, function(x) if (is.null(x$Loggers)) x else x$Loggers)

  for (lg in lgs) {
    expect_equal(lg$Age_band_breaks, c(0, 5 * 365))
    expect_length(lg$Clinical_by_age, 2)
    expect_equal(sum(lg$Clinical_by_age), lg$Incidence)
    expect_equal(sum(lg$Severe_by_age), lg$Severe)
    expect_equal(sum(lg$N_by_age), 500)
  }

})

test_that("saved states keep their age bands and older ones use the defaults", {
  skip_on_cran()

  hk <- housekeeping_list_create(quiet = TRUE, quiet_test = TRUE, cluster = TRUE,
                                 age_band_breaks = c(0, 2, 10))
  fs <- pipeline(EIR = 10, N = 300, years = 0.5, num_loci = 2, full_save = TRUE,
                 seed = 11L, housekeeping_list = hk)
  expect_equal(fs$parameter_housekeeping_List$g_age_band_breaks, c(0, 2, 10) * 365)

  tf <- tempfile(fileext = ".rds")
  saveRDS(fs, tf)
  re <- pipeline(EIR = 10, N = 300, years = 0.5, num_loci = 2,
                 saved_state_path = tf, seed = 12L, housekeeping_list = hk)
  expect_equal(re$Loggers$Age_band_breaks, c(0, 2, 10) * 365)
  expect_equal(sum(re$Loggers$N_by_age), 300)

  # a saved state made before the by age loggers were added
  fs$parameter_housekeeping_List$g_age_band_breaks <- NULL
  fs$saved_inputs$housekeeping_list$age_band_breaks <- NULL
  saveRDS(fs, tf)
  re <- pipeline(EIR = 10, N = 300, years = 0.5, num_loci = 2,
                 saved_state_path = tf, seed = 12L, housekeeping_list = hk)
  expect_equal(re$Loggers$Age_band_breaks, c(0, 1, 2, 5, 10, 15, 20, 40) * 365)
  expect_equal(sum(re$Loggers$Clinical_by_age), re$Loggers$Incidence)
  expect_equal(sum(re$Loggers$N_by_age), 300)

})
