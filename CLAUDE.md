# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## What this is

An R package (`thunder`, repo named `thundeR`) that computes and plots convective parameters (CAPE, CIN, shear, SRH, lapse rates, etc.) from atmospheric soundings. The heavy lifting is C++ in `src/main.cpp`, exposed to R through Rcpp. The package name is `thunder` everywhere in code (`library(thunder)`, `thunder::`, `NAMESPACE`); don't rename to `thundeR`.

## Commands

No build tooling beyond standard R package tooling. These are the usual commands; they are not run as part of this repo's own scripts unless noted.

- Install locally: `R CMD INSTALL .` or `remotes::install_local(".")`
- Recompile after C++ changes: `Rcpp::compileAttributes()` (regenerates `R/RcppExports.R` and `src/RcppExports.cpp`; both are generated, never hand-edit them), then reinstall.
- Regenerate man pages / NAMESPACE from roxygen comments: `roxygen2::roxygenise()` (the package uses RoxygenNote 7.3.3).
- Run all tests: `testthat::test_local()` or `R CMD check`
- Run one test file: `testthat::test_file("tests/testthat/test-sounding_compute.R")` (after `devtools::load_all()` so the compiled code is loaded)
- Full check as in CI: `R CMD build . && R CMD check thunder_*.tar.gz`
- Valgrind check (needs Docker): `bash inst/tools/valgrind-check.sh`

CI (`.github/workflows/`) runs R-CMD-check on macOS, Windows, and Ubuntu (R release, devel, oldrel-1; warnings fail the build), plus valgrind, an HTML5 manual check on R-devel (NOTEs fail the build), and pkgdown (deploys to `gh-pages` from `master`). Workflows follow the upstream `r-lib/actions` v2 examples.

## Architecture

The data flow is: R entry points → thin R wrapper → `Rcpp` export → C++ engine → flat numeric vector → R names attached.

- **C++ engine (`src/main.cpp`, ~8500 lines, one file).** Contains the thermodynamic and kinematic physics: saturation vapour pressure, virtual temperature, moist adiabat/parcel integration, LCL/LFC/EL, CAPE/CIN, shear, SRH, and so on. Key classes: `Sounding` (holds the input profile and results), `Thermodynamics` (parcel theories: surface-based, mixed-layer, most-unstable, mixed-layer most-unstable, and most-unstable from 500–3000 m AGL), `Kinematics` (shear, storm-relative winds, vorticity), `LapseRate`, `IndicesCollector`/`InfoCollector` (accumulate results and diagnostic info), and `Cache` (cached standard pressure levels and interpolated profile values). `sounding_default2()` is the orchestrator called by the exported `sounding_default()`.
- **Output is a positional vector.** `sounding_default()` returns a flat `NumericVector` whose order is fixed by the C++ code (`processSounding()` fills `vec[i]`, allocated with `new double[382]`, and `sounding_default()` copies it out using `reslen = 382`). The R side (`R/sounding_compute.R`) attaches human-readable names by position with `names(tmp) = c(...)`. Adding or reordering an index therefore needs four coordinated edits: the C++ write order, the `vec` allocation, `reslen`, and the names vector in R (plus the roxygen list in `R/sounding_compute.R` and the parameters vignette). Append new indices at the end so existing positions stay stable. Any mismatch silently mislabels values. The `test-sounding_compute.R` test only checks that names are unique and count matches, not that the values are in the right slots.
- **Accuracy modes control interpolation.** `accuracy` (1 = fast, 2 = default, 3 = slow/high) and `interpolate_step` (used only at accuracy 3) set how the profile is resampled before parcel integration. Most of the internal wrappers (`sounding_plot`, `sounding_hodograph`) call `sounding_compute()` with `accuracy = 3` for smoother plots, so changes to the engine affect both the numbers and the figures.
- **R layer (`R/`).** Public API:
  - `sounding_compute()` – the numeric indices (the main user-facing function)
  - `sounding_plot()`, `skewt_plot()`, `sounding_hodograph()`, `sounding_barbs()`, `sounding_wind()` – graphics, built on `skewt_lines.R`, `windbarbs.R`, `wobf.R`, and `radiosonde_utils.R`
  - `sounding_save()` – writes a PNG using `sounding_plot()`
  - `sounding_export()` – exports the interpolated profile (uses `sounding_default` with `export_profile = 1`)
  - `get_sounding()` – downloads observed soundings from the University of Wyoming archive via `sounding_wyoming.R` (network access; tests that hit it depend on connectivity)
  - `ECAPE_functions.R` – R-side helper functions (saturation mixing ratio, moist static energy, etc.)
- **Data.** `data/sounding_vienna.rda` and `data/northplatte.rda` are example soundings used in examples, vignettes, and tests.
- **Docs.** `vignettes/` (getstarted, convective-parameters-and-technical-details, miscellaneous) and `docs/` (a generated pkgdown site; don't edit by hand) are the user-facing documentation. `NEWS.md` tracks user-visible changes per version.

## Conventions and gotchas

- Units are fixed by the API: pressure in hPa, altitude in m, temperature and dew point in °C, wind speed in knots, wind direction in degrees. Storm motion in `sounding_compute()` is given as `c(speed, direction)`; the wrapper converts it to u/v components, and `c(999, 999)` means "no storm motion".
- When `export_profile` is 1, the output vector is terminated by the sentinel `-999` (written at the end of `sounding_default`). Keep that in mind when parsing exported output.
- Parcel physics lives once, in the `LapseRate` class, which is instantiated four times in `Thermodynamics` (surface-based, most-unstable, mixed-layer, mixed-layer most-unstable). The repetition is in the bookkeeping around it: per-parcel scalar fields (`mumli1`…`mumli6`, `oe1`…, `mp1`…), per-parcel blocks in `processSounding()` and the `IndicesCollector` accessors, and `putLine` calls repeated in several `Thermodynamics::put*` methods. A change to shared parcel logic is made once, but a change to output or bookkeeping usually has to be mirrored across the parcel blocks.
- The engine stores profiles in `std::vector` (versions before 1.4.0 used `std::list`, where `Get()` and `std::advance` were linear). `Get()` returns the first element for an out-of-range index; several callers rely on that.
- `master` is the release branch (what is on CRAN); `devel` is the integration branch where new work lands. Branch from `devel`.
- The `tests/testthat` suite is small (7 files). Tests are written in testthat edition 2 (`context()` plus `test_that()`).
