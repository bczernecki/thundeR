
# thundeR 1.4.0

* **Breaking change:** the output of `sounding_compute()` has been reorganised. It now returns 382 parameters (previously 197), grouped by parcel, and most of the existing parameters were renamed (e.g. `MU_LCL_HGT` → `MU_LCL_hgt`, `MU_03km_CAPE` → `MU_CAPE_3km`, `SRH_1km_RM` → `SRH_01km_RM`, `BS_EFF_MU` → `BS_eff_MU`, `STP_fix` → `STP_fix_RM`). Code that selects parameters by name or by position needs to be updated
* Removed parameters include `*_WMAX`, `*_CAPE_M10`, `*_CAPE_M10_PT`, `Showalter_Index`, `SWEAT_Index`, `Wind_Index`, `TIP`, `STP_new`, `SCP_new`, `SHERBS3_v2`, `SHERBE_v2` and the `MW_SR_*` storm-relative mean winds (replaced by `SRW_*`)
* Two new parcels: mixed-layer most-unstable (`MUML_*`) and most-unstable parcel originating between 500 and 3000 m AGL (`MU5_*`, replacing the former `MU_*_500` parameters), next to the surface-based (`SB_*`), mixed-layer (`ML_*`) and most-unstable (`MU_*`) parcels
* Entraining CAPE (ECAPE) and related parameters computed in C++ for every parcel (`*_E_CAPE`, `*_E_CAPE_3km`, `*_E_CAPE_HGL`, `*_E_buoy*`, `*_E_LI`, `*_E_WMAXSHEAR*`), including the normalised ECAPE (`*_E_tilde`) and the updraft radius (`*_E_radius`)
* New parcel parameters: peak buoyancy (`*_buoy`, `*_buoy_HGL`, `*_buoy_3km`), `*_LI_M25`, `*_LI_LCL_2km`, `*_CIN_4km`, cold and warm cloud depths, equal layer depth and CAPE in the hail growth layer (-10°C to -40°C)
* New kinematic parameters: storm-relative winds (`SRW_*`) and ventilation (`Ventilation_*`), effective-layer SRH (`SRH_eff_*`), SRH and streamwise vorticity including surface friction (`*_G`), crosswise vorticity (`CV_*`), critical angle (`CA0500_*`), low-, mid- and upper-level maximum wind speed and shear (`WS_*max`, `BS_*max`), 0-6 km bulk shear smoothness, Bunkers storm motion based on the 0-4 km layer (`Bunkers_4_*`) and the calibrated Bunkers vector (`CBV_*`), in which the 7.5 m/s Bunkers deviation is scaled by 0-3 km storm-relative helicity
* New composite and moisture parameters: `STP_eff_*`, `SCP_eff_*`, `HSI_mod`, `DCP_eff`, `SHERB_mod`, `PRCP_WATER_eff`, `Moisture_Flux_SR*`, RH between the LCL and 3 km for each parcel and 850-500 hPa RH
* `sounding_plot()` and `sounding_save()` gain an `ECAPE` argument that draws entraining parcels on the Skew-T diagram together with a table of ECAPE values
* Major speed-up of the C++ engine: vertical profiles and parcel trajectories are now stored in `std::vector` instead of `std::list`. `sounding_compute()` is about 1.4x, 2x and 3.7x faster for `accuracy` 1, 2 and 3 respectively
* `get_sounding()` uses the new University of Wyoming sounding service (`https://weather.uwyo.edu/wsgi/sounding`), as the previous endpoints stopped working. The service may return levels without wind data, which were not present before
* `sounding_export()` no longer triggers `subscript out of bounds` warnings and handles the `storm_motion` argument in the same way as `sounding_compute()`
* Fixed reads from empty containers in the C++ module
* `sounding_default()` no longer reads past the end of a length-2 `storm_motion` vector: `c(999, 999)` is accepted as "no storm motion", and any other vector shorter than 3 now gives an error
* `get_sounding()` fails gracefully: when no data can be downloaded it shows a message and returns `NULL` instead of throwing `argument is of length zero`
* The package now requires R >= 4.0.0 (previously 3.5.0)
* Continuous integration moved to the current `r-lib/actions` workflows (R release, devel and oldrel-1 on macOS, Windows and Ubuntu); the HTML5 manual check workflow was restored
* Fixed `WS_LLmax`, `WS_MLmax`, `WS_ULmax`, `BS_LLmax`, `BS_MLmax`, `BS_ULmax` and `BS_5004000m_2km_max`, which read the surface wind instead of most of the intended heights; the maximum is now taken over all interpolated levels in the layer
* `BS_06km_smoothness` is now the mean divided by the standard deviation of the bulk shear in twelve 500 m layers between the surface and 6 km AGL (values > 1: shear spread evenly with height); the previous formula was undefined for evenly distributed shear and read wrong levels above 2 km

# thundeR 1.1.3

* Adding new tests for thermodynamic indices failing with metPy 1.5, but working smoothly with thundeR and sharppy

# thundeR 1.1.2

* Allowing to keep NA values in `get_sounding()` which might be not harmful if missing data occur on higher altitudes for dew point temperatures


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
