# spatial-ztc-rainfall

Code and processed data for the paper *Detecting rain is not measuring it: mapping the errors of satellite rainfall without ground truth* (Ardiansyah, in preparation).

The paper proposes spatial zero-inflated triple collocation (spatial ZTC): for each of three rainfall products it estimates a hit rate, a false-alarm rate and the error SD of log amounts, with hit rates and error SDs varying in space as SPDE Matérn fields. The model is fitted with TMB.

## Requirements

- R 4.3 or later with the packages `TMB`, `fmesher` and `Matrix` (model and simulation), `ncdf4`, `curl`, `jsonlite` and `ecmwfr` (data download and preparation).
- A C++ compiler for TMB (on Windows: Rtools matching the R version).
- The results in the paper were produced with R 4.6.2, TMB 1.9.25, fmesher 0.8.0 and Matrix 1.7.6.

All scripts are run from the repository root.

## Structure

```
R/                 scripts, run in numbered order
  sim_functions.R  data generation and the four estimators (spatial ZTC, pixel-wise ZTC, MTC, CTC)
src/               TMB templates: ztc.cpp (spatial ZTC), ztc_pixel.cpp (pixel-wise ZTC)
design/            design of the simulation study
data/processed/    java_daily.rds, the prepared daily data for Java (154 cells x 1460 days)
```

## Simulation study (Section 3)

| Step | Script | Output |
| --- | --- | --- |
| Check the setup: compile the models, run one replicate and compare it with the reference | `Rscript R/00_check_setup.R` | console |
| Run 14 scenarios x 100 replicates (arguments: scenarios, replicates, workers, memory budget in GB) | `Rscript R/01_simulation_study.R "" 100 4 13` | `results/sim/<scenario>/rep_<r>.rds` |
| Performance measures, tables and figures | `Rscript R/02_simulation_analysis.R` | `results/analysis/` |

Each replicate is an independent single-thread job with seed `1000 * scenario + replicate`; finished replicates are skipped on restart. The full study takes several hundred core-hours; for the paper it was split over parallel cloud runners with the same scripts.

## Application to Java (Section 4)

| Step | Script | Output |
| --- | --- | --- |
| Download ERA5 hourly precipitation (needs a Copernicus CDS account and `ecmwfr::wf_set_key()`) | `Rscript R/03a_download_era5.R` | `data/raw/era5/` |
| Download IMERG Final daily V07 (needs an Earthdata token in `~/.edl_token`) | `Rscript R/03b_download_imerg.R` | `data/raw/imerg/` |
| Download SM2RAIN-ASCAT v2.1.2n from Zenodo | `Rscript R/03c_download_sm2rain.R` | `data/raw/sm2rain/` |
| Common 0.25° grid, land mask, daily UTC totals | `Rscript R/04_prepare_java.R` | `data/processed/java_daily.rds` |
| Fit the model for one threshold (mm/day) | `Rscript R/05_fit_java.R 1` | `results/real/fit_thr_1.rds` |
| Figures and summary table | `Rscript R/06_java_figures.R` | `results/real/paper/` |

The prepared file `data/processed/java_daily.rds` is included, so steps 03a–04 can be skipped. The paper uses thresholds of 0.5, 1 and 2 mm/day.

## Data sources

- IMERG Final: Huffman GJ et al. (2023) GPM IMERG Final Precipitation L3 1 day 0.1° × 0.1° V07, NASA GES DISC. https://doi.org/10.5067/GPM/IMERGDF/DAY/07
- ERA5: C3S (2018) ERA5 hourly data on single levels from 1940 to present. https://doi.org/10.24381/cds.adbb2d47
- SM2RAIN-ASCAT (2007–2022), v2.1.2n. https://zenodo.org/records/10376109

The processed file is derived from these products and is distributed under their terms of use.
