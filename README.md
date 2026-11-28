[![DOI](https://zenodo.org/badge/github/1475097389.svg)](https://doi.org/10.5281/zenodo.24615884)
https://doi.org/10.5281/zenodo.24615884

# Repository metadata: Coyote density in South Carolina, 2019–2020

This repository contains formatted capture–recapture data, spatial covariates, R scripts, fitted spatially explicit capture–recapture (SECR) models, and model selection results associated with the accompanying manuscript. Refer to the manuscript for details of field sampling, covariate preparation, and statistical methodology.

## 1. SECR_Files/

Contains tab-delimited text files formatted for use with the R package `secr`. Lines beginning with `#` contain column labels.

### AllSites1920_capt_sexidregion_updatedsexid.txt

Individual coyote detection records for 2019 and 2020. Each row represents a detection record.

| Column    | Description                                                                 |
|------------------------------------|------------------------------------|
| Session   | Sampling year (2019 or 2020).                                               |
| Animal    | Individual coyote identifier.                                               |
| Occasion  | Sampling occasion within the year (1–4 in 2019; 1–5 in 2020).               |
| TrapID    | Spatial detector identifier, corresponding to TRAPID in the detector files. |
| SexID     | Sex of the individual: F = female, M = male, NA = unknown.                  |
| Ecoregion | Ecoregion classification: AtlanticCoastal, Piedmont, or SoutheasternPlains. |

### AllSites_trap_2019_cartesian.txt and AllSites_trap_2020_cartesian.txt

Spatial detector locations and occasion-specific sampling effort for 2019 and 2020, respectively. Each row represents one detector.

| Column | Description                                                                                                                                 |
|------------------------------------|------------------------------------|
| TRAPID | Unique detector identifier within the sampling session.                                                                                     |
| X      | Projected easting (m).                                                                                                                      |
| Y      | Projected northing (m).                                                                                                                     |
| Usage  | Separate columns for each sampling occasion, in chronological order (four in 2019 and five in 2020). A value of 1 indicates detector usage. |

## 2. Model_Run/

Contains the prepared model inputs, initialization model, and scripts used to fit the candidate SECR models.

### SCcoyote_SECR_sexid_finaldata_pubenviro.RData

Saved R workspace containing the following objects. Open using `load()` in R.

| Object       | Description                                                                                                                                     |
|------------------------------------|------------------------------------|
| buffer1920   | Numeric vector containing the state-space buffer distances for 2019 and 2020 (2,846 and 5,530 m, respectively).                                 |
| ch1920sexid  | Multisession `capthist` object containing individual detection histories, sex and ecoregion covariates, detector locations, and detector usage. |
| my_mask      | Multisession `mask` object containing state-space coordinates and three land-cover covariates.                                                  |
| my_traps     | Multisession `traps` object containing detector coordinates and occasion-specific usage. Detectors are of type `count`.                         |
| nlcdag       | Binary agricultural land-cover raster in WGS 84 geographic coordinates.                                                                         |
| nlcdagproj   | Reprojected agricultural land-cover raster.                                                                                                     |
| nlcdfor      | Binary forest land-cover raster, including deciduous, evergreen, and mixed forest, in WGS 84 geographic coordinates.                            |
| nlcdforproj  | Reprojected forest land-cover raster.                                                                                                           |
| nlcdopen     | Binary open/early successional land-cover raster, including shrub/scrub and herbaceous classes, in WGS 84 geographic coordinates.               |
| nlcdopenproj | Reprojected open/early successional land-cover raster.                                                                                          |
| rpsv1920     | Root pooled spatial variance (RPSV) statistics for 2019 and 2020 (m).                                                                           |
| traplist     | Character vector of the detector input filenames for 2019 and 2020.                                                                             |

The binary land-cover rasters use 0 for absence and 1 for presence of the respective land-cover category. The reprojected raster objects use a Lambert conformal conic projection with metre units. Raster objects reference external files from the original analysis environment; the raster cell data may not be accessible on another computer. The prepared masks contain the land-cover covariate values used for model fitting.

The capture histories and spatial masks have the following dimensions:

| Attribute              |   2019 |   2020 |
|------------------------|-------:|-------:|
| Identified individuals |     85 |    113 |
| Sampling occasions     |      4 |      5 |
| Spatial detectors      |  1,326 |  1,592 |
| Mask cells             | 25,681 | 30,463 |
| Mask spacing (m)       |    500 |    500 |
| Mask cell area (ha)    |     25 |     25 |

### region_mask.rds

Serialized multisession SECR `mask` object containing the state-space grids for 2019 and 2020, including land-cover covariates and study-site assignments. This is the mask used to fit the candidate models and calculate site-specific estimates. Open using `readRDS()` in R.

Each session contains x and y coordinates (m) and the following covariates, accessible using `secr::covariates()`.

| Variable     | Description                                                   |
|------------------------------------|------------------------------------|
| ag_wg84      | Agricultural land-cover covariate (unitless, 0–1).            |
| forest_wg84  | Forest land-cover covariate (unitless, 0–1).                  |
| opnearl_wg84 | Open/early successional land-cover covariate (unitless, 0–1). |
| site         | Study-site identifier.                                        |

Study-site identifiers are ACEBASIN, CAROSH, ENOREE, FTJACK, LIBHILL, LNGCN, MRSHWD, SRS, STEPHD, and WEBB. ACEBASIN and LIBHILL occur only in the 2020 mask.

### null1920.hcov.12_2023.rds

Fitted SECR model used to supply starting parameter values for the candidate models. Contains a single `secr` object with constant density (`D ~ 1`), baseline detection (`g0 ~ 1`), and spatial detection scale (`sigma ~ 1`), with sex-class mixing proportions (`pmix ~ h2`).

### SCcoyote_SECR_sexid_publication.R

R script used to fit individual candidate SECR models. Reads the prepared R workspace, regional mask, and initialization model. The argument `Start` identifies the candidate model to fit (1–40). Saves the fitted model as an RDS file and its model selection statistics as a CSV file.

### sub_jordan.sh

Slurm batch submission script used to execute the candidate model-fitting script on a high-performance computing cluster. Passes the array task identifier to R as `Start`.

## 3. Individual_Model_Outputs/

Contains 39 fitted candidate models and 39 corresponding model selection CSV files. The model-fitting script defines 40 candidate formulations; outputs for the combination `D ~ site, g0 ~ h2, sigma ~ h2` are not present in the supplied repository listing.

### RDS files

Each file ending in `.rds` contains one fitted `secr` model object, including model formulas, fitted coefficients, variance–covariance information, capture histories, spatial masks, and optimization results. Load individual models using `readRDS()`.

### CSV files

Each file ending in `.csv` contains one row of model selection statistics generated by `AIC()` for the corresponding fitted model.

| Column   | Description                                                                                                         |
|------------------------------------|------------------------------------|
| X        | R object name exported as a row identifier (`candidate.hcov` in the inspected example); not an analytical variable. |
| model    | Model formulas for density, detection parameters, and mixing proportions.                                           |
| detectfn | Detection function (half-normal in the inspected model).                                                            |
| npar     | Number of estimated model parameters.                                                                               |
| logLik   | Maximized log-likelihood.                                                                                           |
| AIC      | Akaike's information criterion.                                                                                     |
| AICc     | Akaike's information criterion corrected for small sample size.                                                     |

### Filename conventions

Filenames identify the formulas used for the density parameter (`D`), baseline detection parameter (`g0`), and spatial detection scale (`sigma`). The repeated `.rds` and `AIC.csv` strings are a consequence of automated filename generation; each filename identifies a single file.

| Filename component | Description                                                         |
|------------------------------------|------------------------------------|
| D                  | Population density (individuals/ha on the natural parameter scale). |
| ag_wg84            | Agricultural land-cover effect on density.                          |
| forest_wg84        | Forest land-cover effect on density.                                |
| opnearl_wg84       | Open/early successional land-cover effect on density.               |
| session            | Sampling year effect on density.                                    |
| site               | Study-site effect on density.                                       |
| g0_1               | Constant baseline detection probability.                            |
| g0_h2              | Sex-specific baseline detection probability.                        |
| sigma_1            | Constant spatial detection scale (m).                               |
| sigma_h2           | Sex-specific spatial detection scale (m).                           |

The `h2` term denotes two sex classes (female and male). The mixing parameter `pmix` accounts for sex-class membership, including individuals of unknown sex, and is not included in the filenames.

For example, the files:

-   `D_opnearl_wg84 + session + site.rdsg0_h2.rdssigma_h2.rds`
-   `D_opnearl_wg84 + session + siteAIC.csvg0_h2AIC.csvsigma_h2AIC.csv`

contain the fitted model and corresponding model selection statistics, respectively, for the model in which density varies with open/early successional land cover, sampling year, and study site, and both detection parameters vary by sex.

## 4. Scripts in the repository root

### Mod_selection.R

Combines the individual model selection CSV files, removes the exported row-identifier column, and ranks models by AICc. Loads the selected model containing a session effect for annual and site-specific estimates, obtains detection parameter estimates, and calls the modified regional abundance function.

### region_N_fixed.R

Contains an analysis-specific adaptation of regional abundance estimation functions from the R package `secr`. Used by `Mod_selection.R` to estimate expected abundance and density within individual study-site masks.

The function returns a data frame with rows `E.N` (expected abundance, individuals) and `D_100km` (density, individuals/100 km²), and the following columns:

| Column      | Description                                                                                    |
|------------------------------------|------------------------------------|
| estimate    | Estimated abundance or density.                                                                |
| SE.estimate | Standard error of the estimate.                                                                |
| lcl         | Lower confidence limit (95% by default).                                                       |
| ucl         | Upper confidence limit (95% by default).                                                       |
| n           | Number of detected individuals in the selected session and group; not the site-specific count. |

## 5. File formats and software

-   `.txt`: Tab-delimited SECR input data.
-   `.csv`: Comma-separated model selection statistics.
-   `.rds`: Serialized individual R objects, opened using `readRDS()`.
-   `.RData`: Saved R workspace containing multiple named objects, opened using `load()`.
-   `.R`: R analysis scripts.
-   `.sh`: Bash/Slurm job submission script.
