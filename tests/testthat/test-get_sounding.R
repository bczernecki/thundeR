test_that("Downloading sounding profile", {
  skip_on_cran() # skip on CRAN due to frequently being recognized as DDOS attack
  skip_if_offline()
  profile = get_sounding(wmo_id = 12120, 
                         yy = 2010,
                         mm = 8, 
                         dd = 20, 
                         hh = 12)
  skip_if(is.null(profile), "University of Wyoming sounding service unavailable")

  # the archive's row count drifts by a level or two as it is reprocessed,
  # so check the shape of the profile rather than an exact number of rows
  expect_true(is.data.frame(profile))
  expect_equal(colnames(profile), c("pressure", "altitude", "temp", "dpt", "wd", "ws"))
  expect_gt(nrow(profile), 60)
  expect_true(max(profile$pressure) > 1000 && min(profile$pressure) < 50)
})

test_that("Sounding profile error", {
  skip_on_cran() # skip on CRAN due to frequently being recognized as DDOS attack
  skip_if_offline()
  # a non-existent station fails gracefully: a message and a NULL result, no error
  expect_message(profile <- get_sounding(wmo_id = 99999,
                                         yy = 2010,
                                         mm = 8,
                                         dd = 20,
                                         hh = 12),
                 "No sounding data could be downloaded")
  expect_null(profile)

})
