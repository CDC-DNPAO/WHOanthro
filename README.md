# WHOanthro

#### GENERATE SEX- AND AGE (or LENGTH)-STANDARDIZED WEIGHT, HEIGHT/LENGTH, AND BMI METRICS FROM THE WHO GROWTH CHARTS

<h3 align=center> This function is part of the cdcanthro package on CRAN: https://cran.r-project.org/package=cdcanthro </h3>


### News
August 31, 2026.  See the function who_z in the cdcanthro package on CRAN for more information


Although there is a CRAN package, anthro, for generating z-scores based on the WHO growth charts, whoanthro is much faster and combines your original data with the calculated z-scores and percentiles.  In contrast, anthro::anthro_zscores outputs only the calculated z-scores forcing you to cbind them with your original data (and hope that the row order is correct).

### Installation

The package is now on CRAN, so install.packages('cdcanthro')
