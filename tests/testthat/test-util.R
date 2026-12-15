context("util")

test_that("bitset roundtrip", {
  for (i in 1:10) {
    x <- as.raw(sample(c(1, 0), 24, replace = TRUE))
    y <- expect_output(test_bitset_serialisation(x, length(x)),
                       paste(as.integer(x), collapse = ""))
    expect_identical(y, x)
  }
  
  for (i in 1:10) {
    x <- as.raw(sample(c(1, 0), 48, replace = TRUE))
    y <- expect_output(test_bitset_serialisation(x, length(x)),
                       paste(as.integer(x), collapse = ""))
    expect_identical(y, x)
  }
  
})

test_that("microscopy_detected counts only ages 2 to 10", {
  ages <- c(100, 400, 1000, 2000, 5000) # days
  states <- c(1, 1, 1, 4, 1)             # 1 and 4 are always detected
  expect_equal(microscopy_detected(ages, rep(0, 5), states), 1)
  expect_equal(microscopy_detected(ages, rep(0, 5), c(1, 1, 0, 0, 1)), 0)
})
