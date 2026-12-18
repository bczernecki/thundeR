# thundeR <img src="https://github.com/bczernecki/thundeR/raw/master/man/figures/logo.png" style="float:right" width="150"/>

**Rapid computation and visualisation of convective parameters from
rawinsonde and numerical weather prediction data**

<!-- badges: start -->

[![R-CMD-check](https://github.com/bczernecki/thunder/workflows/R-CMD-check/badge.svg)](https://github.com/bczernecki/thunder/actions)
[![Codecov test
coverage](https://codecov.io/gh/bczernecki/thunder/branch/master/graph/badge.svg)](https://app.codecov.io/gh/bczernecki/thunder?branch=master)
[![CRAN
status](https://www.r-pkg.org/badges/version/thunder)](https://cran.r-project.org/package=thunder)
[![CRAN RStudio mirror
downloads](http://cranlogs.r-pkg.org/badges/thunder)](https://cran.r-project.org/package=thunder)
[![](http://cranlogs.r-pkg.org/badges/grand-total/thunder?color=brightgreen)](https://cran.r-project.org/package=thunder)

<!-- badges: end -->

**`thundeR`** is a freeware R package for
rapid computation and visualisation of convective parameters commonly
used in the operational forecasting of severe convective storms. Core
algorithm is based on C++ code implemented into R language via `Rcpp`.
This solution allows to compute over 380 thermodynamic and kinematic
parameters (including entraining CAPE, ECAPE) in less than 0.02s per profile and process large datasets
such as reanalyses or operational NWP models in a reasonable amount of
time. Package has been developed since 2017 by research meteorologists
specializing in severe convective storms and is constantly updated with
new features.

### Online browser

Online rawinsonde browser of **thundeR** package is available at
<http://rawinsonde.com>

### Installation

The stable version can be installed from the CRAN repository:

``` r
install.packages("thunder")
```

The development version can be installed directly from the github
repository:

``` r
remotes::install_github("bczernecki/thunder")
```

#### Installing from source: check your compiler flags

Installing the development version compiles the C++ code on your machine, and
the computation speed depends on the optimization level used by the compiler.
By default R uses `-O2`, so usually nothing needs to be done. However, if you
have a custom `~/.R/Makevars` file (`~/.R/Makevars.win` on Windows) that
overrides `CXXFLAGS` without any `-O` flag, the package will be compiled without
optimization and computations may be about 2 times slower.

You can check the flags used on your machine by running in a terminal:

``` bash
R CMD config CXXFLAGS
```

If the output does not contain `-O2` (or `-O3`), add it to the `CXXFLAGS` line in
your `~/.R/Makevars`, e.g.:

``` make
CXXFLAGS = -O2
```

and re-install the package. Binary packages installed from CRAN on Windows and
macOS are already compiled with optimization.

### Usage

#### Draw Skew-T, hodograph and convective parameters on a single layout and export to png file

``` r
data("sounding_vienna") # load example dataset (Vienna rawinsonde profile for 23 Aug 2011 12UTC):
pressure = sounding_vienna$pressure # vector of pressure [hPa]
altitude = sounding_vienna$altitude # vector of altitude [meters]
temp = sounding_vienna$temp  # vector of temperature [degree Celsius]
dpt = sounding_vienna$dpt # vector of dew point temperature [degree Celsius]
wd = sounding_vienna$wd # vector of wind direction [azimuth in degrees]
ws = sounding_vienna$ws # vector of wind speed [knots]
sounding_save(filename = "Vienna.png", title = "Vienna - 23 August 2011 1200 UTC", pressure, altitude, temp, dpt, wd, ws)
```

![](https://raw.githubusercontent.com/bczernecki/thundeR/master/inst/figures/Vienna.png)

#### Download LBF North Platte rawinsonde profile for 03 Jul 1999 00UTC and export to png file

``` r
profile = get_sounding(wmo_id = 72562, yy = 1999, mm = 7, dd = 3, hh = 0)

sounding_save(filename = "NorthPlatte.png", title = "North Platte - 03 July 1999 0000 UTC", profile$pressure, profile$altitude, profile$temp, profile$dpt, profile$wd, profile$ws)
```
![](https://raw.githubusercontent.com/bczernecki/thundeR/master/inst/figures/NorthPlatte.png)

#### Compute convective parameters based on a sample vertical profile data:

``` r
library("thunder")

pressure = c(1000, 855, 700, 500, 300, 100, 10) # pressure [hPa]
altitude = c(0, 1500, 2500, 6000, 8500, 12000, 25000) # altitude [meters]
temp = c(25, 10, 0, -15, -30, -50, -92) # temperature [degree Celsius]
dpt = c(20, 5, -5, -30, -55, -80, -99) # dew point temperature [degree Celsius]
wd = c(0, 90, 135, 180, 270, 350, 0) # wind direction [azimuth in degress]
ws = c(5, 10, 20, 30, 40, 5, 0) # wind speed [knots]
accuracy = 2 # accuracy of computations where 3 = high (slow), 2 = medium (recommended), 1 = low (fast)
sounding_compute(pressure, altitude, temp, dpt, wd, ws, accuracy)

# First 33 of 382 parameters (see ?sounding_compute for the full list):
#               SB_CAPE           SB_CAPE_3km           SB_CAPE_HGL
#             2269.9257              575.6293              998.1443
#               SB_buoy           SB_buoy_HGL           SB_buoy_3km
#                0.3975                0.3975                0.3541
#                 SB_LI             SB_LI_M25         SB_LI_LCL_2km
#              -10.1119               -3.9634              -10.6652
#                SB_CIN            SB_CIN_4km            SB_LCL_hgt
#                0.0000                0.0000              730.0000
#            SB_LFC_hgt             SB_EL_hgt            SB_LCL_tmp
#              730.0000             8300.0000               17.7000
#            SB_LFC_tmp             SB_EL_tmp         SB_cold_cloud
#               17.7000              -28.8000             3450.0000
#         SB_warm_cloud        SB_equal_layer               SB_MIXR
#             4120.0000             3450.0000               14.8759
#          SB_WMAXSHEAR             SB_E_CAPE         SB_E_CAPE_3km
#             1213.1848             1388.2616              352.0485
#         SB_E_CAPE_HGL             SB_E_buoy         SB_E_buoy_HGL
#              610.4541                0.2431                0.2431
#         SB_E_buoy_3km               SB_E_LI        SB_E_WMAXSHEAR
#                0.2165               -6.1843              749.4585
#    SB_E_WMAXSHEAR_HGL    SB_E_WMAXSHEAR_3km               ML_CAPE
#              496.9795              377.4098             1646.0639
# ...
```

#### Hodograph example:

Download sounding and draw hodograph:

``` r
data("northplatte")
sounding_hodograph(ws = northplatte$ws, wd = northplatte$wd, altitude = northplatte$altitude, max_speed = 38)
title("North Platte - 03 July 1999, 00:00 UTC")
```

![](https://raw.githubusercontent.com/bczernecki/thundeR/master/inst/figures/hodograph.png)


#### Perform sounding computations using Python with rpy2:

It is possible to launch `thunder` under Python via rpy2 library. Below
you can find the minimum reproducible example:

Make sure that pandas and rpy2 libraries are available for your Python
environment. If not install required python packages:

``` bash
pip install pandas  
pip install rpy2  
```

Launch `thunder` under Python with `rpy2`:

``` py
# load required packages
from rpy2.robjects.packages import importr
from rpy2.robjects import r,pandas2ri
import rpy2.robjects as robjects
pandas2ri.activate()

# load thunder package (make sure that it was installed in R before)
importr('thunder')

# download North Platte sounding 
profile = robjects.r['get_sounding'](wmo_id = 72562, yy = 1999, mm = 7, dd = 3,hh = 0)

# compute convective parameters
parameters = robjects.r['sounding_compute'](profile['pressure'], profile['altitude'], profile['temp'], profile['dpt'], profile['wd'], profile['ws'], accuracy = 2)


# customize output and print all computed variables, e.g. surface-based CAPE (first element) equals 1667 J/kg

print(list(map('{:.2f}'.format, parameters)))
['1666.51', '4.57', '850.64', '0.24', '0.24', '0.04',
'-5.57', '-6.07', '-6.08', '-144.43', '-144.43', '1400.00',
'2675.00', '11700.00', '13.91', '4.66', '-63.90', '7250.00',
'1775.00', '1775.00', '9.72', '1905.67', '1681.17', '4.61',
'858.12', '0.25', '0.25', '0.04', '-5.62', '1888.08',
'1348.93', '98.86', '1653.57', ...]
```

#### Accuracy tables for `sounding_compute()`

The interpolation algorithm used in the `sounding_compute()` function
impacts accuracy of parameters such as CAPE or CIN and the performance
of the script. The valid options for the `accuracy` parameter are 1, 2
or 3:

**accuracy = 1** - High performance but low accuracy. Dedicated for
large dataset when output data needs to be quickly available (e.g.
operational numerical weather models). This option is around 20 times
faster than high accuracy (3) setting. Interpolation is peformed for 60
levels (m AGL):

``` r
c(0, 100, 200, 300, 400, 500, 600, 700, 800, 900, 1000, 1100, 1200, 1300, 1400, 1600, 1800, 2000, 2200, 2400, 2600, 2800, 3000, 3200, 3400, 3600, 3800, 4000, 4200, 4400, 4600, 4800, 5000, 5200, 5400, 5600, 5800, 6000, 6500, 7000, 7500, 8000, 8500, 9000, 9500, 10000, 10500, 11000, 11500, 12000, 12500, 13000, 13500, 14000, 15000, 16000, 17000, 18000, 19000, 20000)
```

**accuracy = 2** - Compromise between script performance and accuracy.
Recommended for efficient processing of large numerical weather
prediction datasets such as meteorological reanalyses for research
studies. This option is around 10 times faster than high accuracy (3)
setting. Interpolation is peformed for 318 levels (m AGL):

``` r
c(0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150, 160, 170, 180, 190, 200, 210, 220, 230, 240, 250, 260, 270, 280, 290, 300, 310, 320, 330, 340, 350, 360, 370, 380, 390, 400, 410, 420, 430, 440, 450, 460, 470, 480, 490, 500, 510, 520, 530, 540, 550, 560, 570, 580, 590, 600, 610, 620, 630, 640, 650, 660, 670, 680, 690, 700, 710, 720, 730, 740, 750, 775, 800, 825, 850, 875, 900, 925, 950, 975, 1000, 1025, 1050, 1075, 1100, 1125, 1150, 1175, 1200, 1225, 1250, 1275, 1300, 1325, 1350, 1375, 1400, 1425, 1450, 1475, 1500, 1525, 1550, 1575, 1600, 1625, 1650, 1675, 1700, 1725, 1750, 1775, 1800, 1825, 1850, 1875, 1900, 1925, 1950, 1975, 2000, 2025, 2050, 2075, 2100, 2125, 2150, 2175, 2200, 2225, 2250, 2275, 2300, 2325, 2350, 2375, 2400, 2425, 2450, 2475, 2500, 2525, 2550, 2575, 2600, 2625, 2650, 2675, 2700, 2725, 2750, 2775, 2800, 2825, 2850, 2875, 2900, 2925, 2950, 2975, 3000, 3050, 3100, 3150, 3200, 3250, 3300, 3350, 3400, 3450, 3500, 3550, 3600, 3650, 3700, 3750, 3800, 3850, 3900, 3950, 4000, 4050, 4100, 4150, 4200, 4250, 4300, 4350, 4400, 4450, 4500, 4550, 4600, 4650, 4700, 4750, 4800, 4850, 4900, 4950, 5000, 5050, 5100, 5150, 5200, 5250, 5300, 5350, 5400, 5450, 5500, 5550, 5600, 5650, 5700, 5750, 5800, 5850, 5900, 5950, 6000, 6100, 6200, 6300, 6400, 6500, 6600, 6700, 6800, 6900, 7000, 7100, 7200, 7300, 7400, 7500, 7600, 7700, 7800, 7900, 8000, 8100, 8200, 8300, 8400, 8500, 8600, 8700, 8800, 8900, 9000, 9100, 9200, 9300, 9400, 9500, 9600, 9700, 9800, 9900, 10000, 10100, 10200, 10300, 10400, 10500, 10600, 10700, 10800, 10900, 11000, 11100, 11200, 11300, 11400, 11500, 11600, 11700, 11800, 11900, 12000, 12250, 12500, 12750, 13000, 13250, 13500, 13750, 14000, 14250, 14500, 14750, 15000, 15250, 15500, 15750, 16000, 16250, 16500, 16750, 17000, 17250, 17500, 17750, 18000, 18250, 18500, 18750, 19000, 19250, 19500, 19750, 20000)
```

**accuracy = 3**: High accuracy but low performance setting. Recommended
for analysing individual profiles. Interpolation is performed with 5 m
vertical resolution step up to 20 km AGL (i.e.: `0, 5, 10, ... 20000` m
AGL)

### Important notes

-   Remember to always input wind speed data in knots.
-   Script will always consider first height level as the surface (h =
    0), therefore input height data can be as above sea level (ASL) or
    above ground level (AGL).
-   For efficiency purposes it is highly recommended to clip input data
    for a maximum of 16-18 km AGL or lower.
-   Values of parameters will be different for different accuracy
    settings.
-   Since version 1.4.0 the output of `sounding_compute()` has been
    reorganised and most parameters were renamed (e.g. `MU_LCL_HGT` →
    `MU_LCL_hgt`, `SRH_1km_RM` → `SRH_01km_RM`, `BS_EFF_MU` → `BS_eff_MU`).
    Scripts that select parameters by name or by position need to be
    updated - see `?sounding_compute` for the full list.
-   `get_sounding()` uses the University of Wyoming sounding service,
    which may return levels with missing wind data (`NA`).

### Developers

**thundeR** package has been developed by atmospheric scientists, each
having an equal contribution (listed in alphabetical order): 

- Bartosz Czernecki (Adam Mickiewicz University in Poznań, Poland) 

- Piotr Szuster (Cracow University of Technology, Poland) 

- Mateusz Taszarek (CIMMS/NSSL in Norman, Oklahoma, United States)

### Contributions

[Feel free to submit issues and enhancement
requests.](https://github.com/bczernecki/thunder/issues)

### Acknowledgments:
Development of the thundeR package has been supported by the Polish National Science Center (Grant No. 2020/39/D/ST10/00768)
