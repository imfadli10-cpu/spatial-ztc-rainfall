# 03b_download_imerg.R
# Downloads GPM IMERG Final daily precipitation (GPM_3IMERGDF, version 07, 0.1 degree) for Java
# (incl. Madura and Bali), 2016-01-01 to 2019-12-31, from NASA GES DISC, and stores the Java window of
# every day as data/raw/imerg/imerg_YYYYMMDD.rds (a list with lon, lat, precip [lon x lat], units).
#
# For every day the script first asks the GES DISC OPeNDAP server (as NetCDF-4: <file>.nc4.nc4?...) for the Java window only (small and
# fast). If that does not work, it downloads the whole global file (about 12 MB), cuts out Java and
# deletes the global file. Days that are already stored are skipped, so the script can be stopped and
# run again.
#
# The first day is downloaded and checked before anything else; in RStudio the script then asks
# whether to continue.
#
# Requires: an Earthdata Login account with the application "NASA GESDISC DATA ARCHIVE" authorised,
# and an Earthdata token stored once in R with
#   writeLines("YOUR-TOKEN", file.path(Sys.getenv("HOME"), ".edl_token"))
# Usage (from the project root):  source("R/03b_download_imerg.R")

for (p in c("curl", "ncdf4")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ncdf4)

token_file <- file.path(Sys.getenv("HOME"), ".edl_token")
if (!file.exists(token_file)) stop("No Earthdata token found. Store it first with writeLines(\"TOKEN\", \"", token_file, "\")")
token <- trimws(readLines(token_file, warn = FALSE)[1])

out_dir <- file.path("data", "raw", "imerg")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
days <- seq(as.Date("2016-01-01"), as.Date("2019-12-31"), by = "day")
box <- c(west = 105.0, east = 115.75, south = -9.0, north = -5.75)

# IMERG 0.1 degree grid: lon centres -179.95 + 0.1 i (i = 0..3599), lat centres -89.95 + 0.1 j (j = 0..1799)
i_lon <- round((box[["west"]] + 0.05 + 179.95) / 0.1):round((box[["east"]] + 179.95) / 0.1)
j_lat <- round((box[["south"]] + 0.05 + 89.95) / 0.1):round((box[["north"]] + 89.95) / 0.1)

fname <- function(d, v) sprintf("3B-DAY.MS.MRG.3IMERG.%s-S000000-E235959.%s.nc4", format(d, "%Y%m%d"), v)
subdir <- function(d) sprintf("GPM_L3/GPM_3IMERGDF.07/%s/%s", format(d, "%Y"), format(d, "%m"))
versions <- c("V07B", "V07C", "V07A")

fetch <- function(url, dest) {
  h <- curl::new_handle(followlocation = TRUE, failonerror = TRUE, timeout = 600)
  curl::handle_setheaders(h, Authorization = paste("Bearer", token))
  tryCatch({ curl::curl_download(url, dest, handle = h, quiet = TRUE); TRUE },
           error = function(e) { attr(dest, "err") <- conditionMessage(e); FALSE })
}

# read a (subset or global) IMERG file and return the Java window as lon x lat matrix
read_window <- function(path) {
  nc <- nc_open(path); on.exit(nc_close(nc))
  pr <- nc$var[["precipitation"]]
  if (is.null(pr)) stop("no variable 'precipitation' in the file")
  dn <- vapply(pr$dim, function(d) d$name, "")
  lon <- ncvar_get(nc, "lon"); lat <- ncvar_get(nc, "lat")
  x <- ncvar_get(nc, "precipitation", collapse_degen = FALSE)
  x <- array(x, dim = vapply(pr$dim, function(d) d$len, 0L))
  keep <- which(dn %in% c("lon", "lat"))
  x <- matrix(x, nrow = dim(x)[keep[1]], ncol = dim(x)[keep[2]])     # time has length 1
  if (dn[keep[1]] == "lat") x <- t(x)                                  # -> lon x lat
  il <- which(lon > box[["west"]] & lon < box[["east"]] + 0.01)
  jl <- which(lat > box[["south"]] & lat < box[["north"]] + 0.01)
  list(lon = lon[il], lat = lat[jl], precip = x[il, jl, drop = FALSE],
       units = ncatt_get(nc, "precipitation", "units")$value)
}

get_day <- function(d) {
  out <- file.path(out_dir, sprintf("imerg_%s.rds", format(d, "%Y%m%d")))
  if (file.exists(out)) return("exists")
  tmp <- tempfile(fileext = ".nc4"); on.exit(unlink(tmp))
  for (v in versions) {
    f <- fname(d, v)
    ce <- sprintf("precipitation[0:0][%d:%d][%d:%d],lon[%d:%d],lat[%d:%d]",
                  min(i_lon), max(i_lon), min(j_lat), max(j_lat), min(i_lon), max(i_lon), min(j_lat), max(j_lat))
    urls <- c(subset = sprintf("https://gpm1.gesdisc.eosdis.nasa.gov/opendap/%s/%s.nc4?%s", subdir(d), f, ce),
              full = sprintf("https://data.gesdisc.earthdata.nasa.gov/data/%s/%s", subdir(d), f))
    for (k in names(urls)) {
      if (!fetch(urls[[k]], tmp)) next
      w <- tryCatch(read_window(tmp), error = function(e) NULL)
      if (is.null(w) || length(w$lon) < 100 || length(w$lat) < 30) next
      w$date <- d; w$source <- paste(f, k)
      saveRDS(w, out)
      return(paste(v, k))
    }
  }
  "failed"
}

# ---- first day: download and check -----------------------------------------------------------
cat("Checking the first day (", format(days[1]), ") ...\n")
r <- get_day(days[1])
if (r == "failed") stop("The first day could not be downloaded. Check that the token is current and that ",
                        "'NASA GESDISC DATA ARCHIVE' is authorised, then send the message above.")
w <- readRDS(file.path(out_dir, sprintf("imerg_%s.rds", format(days[1], "%Y%m%d"))))
cat(sprintf("  ok (%s): %d x %d cells, lon %.2f..%.2f, lat %.2f..%.2f, precip %.1f..%.1f %s, %d missing\n",
            r, length(w$lon), length(w$lat), min(w$lon), max(w$lon), min(w$lat), max(w$lat),
            min(w$precip, na.rm = TRUE), max(w$precip, na.rm = TRUE), w$units, sum(is.na(w$precip))))
if (interactive()) {
  ans <- readline("Download all 1461 days now? (y/n) ")
  if (!tolower(substr(ans, 1, 1)) %in% "y") stop("Stopped after the first day.", call. = FALSE)
}

# ---- all days ----------------------------------------------------------------------------------
t0 <- Sys.time(); n_fail <- 0
for (k in seq_along(days)) {
  r <- get_day(days[k])
  if (r == "failed") { n_fail <- n_fail + 1; cat(format(days[k]), "failed\n") }
  if (k %% 50 == 0) cat(sprintf("%s  %d of %d days, %.0f min so far\n", format(Sys.time(), "%H:%M"),
                                k, length(days), as.numeric(difftime(Sys.time(), t0, units = "mins"))))
}
have <- length(list.files(out_dir, pattern = "^imerg_\\d{8}\\.rds$"))
cat(sprintf("%d of %d days present in %s\n", have, length(days), out_dir))
if (have < length(days)) cat("Run the script again to fetch the missing days.\n")
