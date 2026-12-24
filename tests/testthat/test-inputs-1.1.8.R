ts_data <- function() {
  set.seed(5)
  data.frame(a = cumsum(rnorm(80)), b = cumsum(rnorm(80)))
}

test_that("a missing value inside the sample stops every test", {
  d <- ts_data()
  d$b[40] <- NA
  for (k in 1:7) {
    expect_error(caustests(d, test = k, pmax = 2, nboot = 99, verbose = FALSE),
                 "row\\(s\\) 40")
  }
})

test_that("missing values at the ends are removed with a message", {
  d <- ts_data()
  e <- rbind(c(NA, 1), d, c(2, NA))
  set.seed(1)
  a <- caustests(d, test = 1, pmax = 2, nboot = 99, verbose = FALSE)
  set.seed(1)
  expect_message(b <- caustests(e, test = 1, pmax = 2, nboot = 99, verbose = FALSE), "2 row")
  expect_equal(a$results, b$results)
})

test_that("xtpcmg accepts both spellings of two-way and refuses others", {
  d <- grunfeld_cmg()
  f <- function(...) xtpcmg(d, "invest", "mvalue", "firm", "year", model = "pmg", ...)
  a <- f(effects = "twoway")
  b <- f(effects = "twoways")
  expect_equal(a$coefficients, b$coefficients)
  expect_equal(a$se, b$se)
  expect_false(isTRUE(all.equal(a$se, f(effects = "oneway")$se)))
  expect_error(f(effects = "two-ways"), "arg")
})

test_that("xtpcmg checks the panel", {
  d <- grunfeld_cmg()
  f <- function(z) xtpcmg(z, "invest", "mvalue", "firm", "year")
  e <- d
  e$mvalue[7] <- NA
  expect_error(f(e), "row\\(s\\) 7")
  e <- d
  e$year[2] <- e$year[1]
  expect_error(f(e), "more than once")
  expect_warning(f(d[d$year != 1940, ]), "skips")
})
