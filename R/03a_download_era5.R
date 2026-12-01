# 03a_download_era5.R
# Downloads ERA5 hourly total precipitation for Java (incl. Madura and Bali), 2016-2020, from the
# Copernicus Climate Data Store into data/raw/era5/.
#
# The CDS accepts only a few queued requests per user, so requests are sent one after another.
# Most of the waiting time is the queue, so few, large requests are used: one per year
# (era5_tp_YYYY.nc). If a yearly request fails, that year is requested month by month instead
# (era5_tp_YYYY_MM.nc). Months already downloaded as monthly files are kept.
# Files that already exist are skipped, so the script can be stopped and run again.
#
# Requires: the ecmwfr package and a CDS API key stored once with ecmwfr::wf_set_key(key = "...").
# Usage (from the project root):  Rscript R/03a_download_era5.R
#
# Notes
# - ERA5 "total_precipitation" at hour t is the accumulation over the hour ending at t, in metres.
#   The daily total of day D (00-24 UTC) is the sum of hours 01:00..23:00 of D plus 00:00 of D + 1;
#   for that reason 1 January 2021, 00:00 is downloaded as well.
# - Area: north -5.75, west 105.0, south -9.0, east 115.75 (degrees), native 0.25 degree grid.

if (!requireNamespace("ecmwfr", quietly = TRUE)) install.packages("ecmwfr")
library(ecmwfr)

out_dir <- file.path("data", "raw", "era5")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
area <- c(-5.75, 105.0, -9.0, 115.75)                   # N, W, S, E

req <- function(year, months, days, times, target) {
  list(dataset_short_name = "reanalysis-era5-single-levels", product_type = "reanalysis",
       variable = "total_precipitation", year = as.character(year), month = sprintf("%02d", months),
       day = sprintf("%02d", days), time = times, area = area,
       data_format = "netcdf", download_format = "unarchived", target = target)
}
have <- function(f) file.exists(file.path(out_dir, f))
all_hours <- sprintf("%02d:00", 0:23)

# One request; a lost internet connection is retried (up to 5 times, 2 minutes apart) instead of
# being counted as a failed request.
get <- function(request) {
  for (try in 1:5) {
    cat(format(Sys.time(), "%H:%M:%S"), "requesting", request$target, "\n")
    msg <- tryCatch({
      wf_request(request, transfer = TRUE, path = out_dir, time_out = 6 * 3600, verbose = FALSE)
      ""
    }, error = function(e) conditionMessage(e))
    if (have(request$target)) { cat(format(Sys.time(), "%H:%M:%S"), "saved", request$target, "\n"); return(TRUE) }
    cat("  failed:", msg, "\n")
    if (!grepl("connect|resolve|timed out|reset", msg, ignore.case = TRUE)) return(FALSE)
    if (try < 5) { cat("  connection problem; waiting 2 minutes before trying again\n"); Sys.sleep(120) }
  }
  stop("No connection to the CDS. Check the internet connection and run the script again.")
}

for (y in 2016:2020) {
  if (have(sprintf("era5_tp_%d.nc", y))) next
  monthly <- vapply(1:12, function(m) have(sprintf("era5_tp_%d_%02d.nc", y, m)), TRUE)
  if (all(monthly)) next
  # whole year in one request when no month of it exists yet (dates such as 30 February are ignored)
  if (!any(monthly) && get(req(y, 1:12, 1:31, all_hours, sprintf("era5_tp_%d.nc", y)))) next
  for (m in which(!monthly)) get(req(y, m, 1:31, all_hours, sprintf("era5_tp_%d_%02d.nc", y, m)))
}
if (!have("era5_tp_2021_01.nc")) get(req(2021, 1, 1, "00:00", "era5_tp_2021_01.nc"))

# ---- check -------------------------------------------------------------------------------------
complete <- vapply(2016:2020, function(y) have(sprintf("era5_tp_%d.nc", y)) ||
                     all(vapply(1:12, function(m) have(sprintf("era5_tp_%d_%02d.nc", y, m)), TRUE)), TRUE)
done <- sum(complete) + have("era5_tp_2021_01.nc")
cat(sprintf("%d of 6 parts complete (years 2016-2020 and 1 January 2021) in %s\n", done, out_dir))
cat("files present:", paste(sort(list.files(out_dir, pattern = "\\.nc$")), collapse = ", "), "\n")
if (done < 6) cat("Run the script again to fetch what is missing:",
                  paste(c(as.character((2016:2020)[!complete]), if (!have("era5_tp_2021_01.nc")) "2021-01-01"),
                        collapse = ", "), "\n")
