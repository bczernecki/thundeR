
context("Check whether all elements in `sounding_compute` are named")

test_that("sounding_compute", {
        pressure = c(1000, 855, 700, 500, 300, 100, 10)
        altitude = c(0, 1500, 2500, 6000, 8500, 12000, 25000)
        temp = c(25, 10, 0, -15, -30, -50, -92)
        dpt = c(20, 5, -5, -30, -55, -80, -99)
        wd = c(0, 90, 135, 180, 270, 350, 0)
        ws = c(5, 10, 20, 30, 40, 5, 0)
        options(scipen = 999) # change formatting
        res = sounding_compute(pressure, altitude, temp, dpt, wd, ws, accuracy = 1)
        nams = length(unique(names(res)))
        no_of_elements = length(res)
        expect_equal(nams, no_of_elements) # the no. of named parameters should be > 200
})

test_that("ECAPE normalised values and updraft radius are exported for each parcel", {
        data("sounding_vienna")
        res = sounding_compute(sounding_vienna$pressure, sounding_vienna$altitude,
                               sounding_vienna$temp, sounding_vienna$dpt,
                               sounding_vienna$wd, sounding_vienna$ws, accuracy = 2)
        parcels = c("SB", "ML", "MU", "MUML", "MU5")
        tilde = paste0(parcels, "_E_tilde")
        radius = paste0(parcels, "_E_radius")
        expect_true(all(c(tilde, radius) %in% names(res)))
        expect_true(all(res[radius] > 0))
        # ECAPE is the normalised value times CAPE
        expect_equal(as.numeric(res["SB_E_CAPE"]),
                     as.numeric(res["SB_E_tilde"] * res["SB_CAPE"]), tolerance = 1e-6)
})

test_that("layer maximum wind and shear use all levels within the layer", {
        data("sounding_vienna")
        s = sounding_vienna
        res = sounding_compute(s$pressure, s$altitude, s$temp, s$dpt, s$wd, s$ws, accuracy = 3)
        prof = sounding_export(s$pressure, s$altitude, s$temp, s$dpt, s$wd, s$ws, accuracy = 3)
        z = prof$altitude - prof$altitude[1]
        ws = prof$ws * 0.514444 # knots -> m/s
        u = -ws * sin(prof$wd * pi / 180)
        v = -ws * cos(prof$wd * pi / 180)
        bs = sqrt((u - u[1])^2 + (v - v[1])^2)
        layer = function(bottom, top) z >= bottom & z <= top
        expect_equal(as.numeric(res["WS_LLmax"]), max(ws[layer(200, 2000)]), tolerance = 1e-3)
        expect_equal(as.numeric(res["WS_MLmax"]), max(ws[layer(2000, 5000)]), tolerance = 1e-3)
        expect_equal(as.numeric(res["WS_ULmax"]), max(ws[layer(5000, 9000)]), tolerance = 1e-3)
        expect_equal(as.numeric(res["BS_LLmax"]), max(bs[layer(200, 2000)]), tolerance = 1e-3)
        expect_equal(as.numeric(res["BS_MLmax"]), max(bs[layer(2000, 5000)]), tolerance = 1e-3)
        expect_equal(as.numeric(res["BS_ULmax"]), max(bs[layer(5000, 9000)]), tolerance = 1e-3)

        # shear smoothness: mean / SD of the shear in twelve 500 m layers, capped at 10
        near = function(h) which.min(abs(z - h))
        seg = sapply(0:11, function(k) {
                i = near(500 * k); j = near(500 * (k + 1))
                sqrt((u[j] - u[i])^2 + (v[j] - v[i])^2)
        })
        expected = min(mean(seg) / sqrt(mean((seg - mean(seg))^2)), 10)
        expect_equal(as.numeric(res["BS_06km_smoothness"]), expected, tolerance = 1e-3)
})

test_that("layer parameters are NaN when the profile does not reach the layer", {
        res = sounding_compute(c(1000, 900, 800, 700), c(0, 1000, 2000, 3000),
                               c(20, 12, 5, -2), c(15, 8, 0, -8),
                               c(180, 200, 220, 240), c(10, 20, 30, 40), accuracy = 2)
        expect_true(is.nan(res["WS_ULmax"]))
        expect_true(is.nan(res["BS_ULmax"]))
        expect_true(is.nan(res["BS_06km_smoothness"]))
        expect_false(is.nan(res["WS_LLmax"]))
})
