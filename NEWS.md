# thundeR 2.0.0

* Major speed-up of the C++ engine: vertical profiles and parcel trajectories are now stored in `std::vector` instead of `std::list`. `sounding_compute()` is about 1.4x, 2x and 3.7x faster for `accuracy` 1, 2 and 3 respectively
* **Breaking change:** `PRCP_WATER_eff` values differ from previous versions. The previous implementation used a layer shifted by one level and read outside of the mixing-ratio profile at the lowest layer; it now uses the same layers as `PRCP_WATER`. All other parameters are unchanged
* `get_sounding()` uses the new University of Wyoming sounding service (`https://weather.uwyo.edu/wsgi/sounding`), as the previous endpoints stopped working. The service may return levels without wind data, which were not present before
* `sounding_export()` no longer triggers `subscript out of bounds` warnings and handles the `storm_motion` argument in the same way as `sounding_compute()`
* Fixed reads from empty containers in the C++ module

# thundeR 1.1.1

* Improvements in C++ algorithm responsible for more accurate computations of parcel trajectories and related thermodynamic indices
  * Minor bug fixes in CIN calculation procedure
  * Minor bug fixes in mixed-layer calculation procedure
  * Minor bug fixes in DCAPE calculation procedure
* Fixing code leaks in C++ module
* New parameters added. Currently the list of computed parameters contains over 200 indices
* Documentation and pkgdown site updates
* Removing dependency to the `climate` package by including internal functions responsible for downloading soundings from Wyoming database
* Improving graphical layout:
  * Adding parcel trajectories shading for positive area
  * shading SRH area for left- and right movers on sounding hodographs
* Implementation of different interpolating mechanisms to `sounding_compute()`
* UX improvements and interactive editing of rawinsonde data browsed in shiny app (http://rawinsonde.com)

# thundeR 0.3.0

* Fixing code leaks in C++ module (big thanks to Jakub Nowosad!)
* Adding new convective parameters
* Adding set of parameters for interpolation accuracy that allow to control computation performance
* Further improvements in graphical layout for `sounding_plot()`, `skewt_plot()` and `sounding_hodograph`

# thundeR 0.0.12

* First public release on CRAN
