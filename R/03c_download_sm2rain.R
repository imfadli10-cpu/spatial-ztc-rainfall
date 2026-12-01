# 03c_download_sm2rain.R
# Downloads SM2RAIN-ASCAT global daily rainfall (Zenodo record 10376109, 0.1 degree, one NetCDF file per
# year) for 2016-2019, cuts out Java (incl. Madura and Bali) and stores it as
# data/raw/sm2rain/sm2rain_YYYY.rds (a list with lon, lat, dates, rain [lon x lat x day], units).
#
# The yearly global files are large. Each one is downloaded to data/raw/sm2rain/tmp/, the Java window is
# read from it, and the global file is deleted afterwards (set keep_global <- TRUE to keep it).
# Years that are already stored are skipped, so the script can be stopped and run again.
#
# No account is needed. Usage (from the project root):  source("R/03c_download_sm2rain.R")

for (p in c("curl", "ncdf4", "jsonlite")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ncdf4)

record <- "10376109"
years <- 2016:2019
keep_global <- FALSE
box <- c(west = 105.0, east = 115.75, south = -9.0, north = -5.75)
out_dir <- file.path("data", "raw", "sm2rain")
tmp_dir <- file.path(out_dir, "tmp")
dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
options(timeout = max(getOption("timeout"), 24 * 3600))

# ---- list the files of the Zenodo record -------------------------------------------------------
meta <- jsonlite::fromJSON(paste0("https://zenodo.org/api/records/", record))
files <- meta$files
cat("Zenodo record", record, ":", meta$metadata$title, "\n")
pick <- function(y) {
  i <- grep(paste0("year_", y, "\\.nc$"), files$key)
  if (length(i) != 1) stop("no unique file for year ", y, " in the record; files: ", paste(files$key, collapse = ", "))
  list(name = files$key[i], url = files$links$self[i], size = files$size[i])
}

# ---- read the Java window of one yearly file -------------------------------------------------------
read_window <- function(path) {
  nc <- nc_open(path); on.exit(nc_close(nc))
  v <- Filter(function(x) x$ndims == 3, nc$var)[[1]]            # the daily rainfall variable
  dn <- tolower(vapply(v$dim, function(d) d$name, ""))
  ilon <- grep("^lon", dn); ilat <- grep("^lat", dn); itim <- setdiff(1:3, c(ilon, ilat))
  if (length(ilon) != 1 || length(ilat) != 1) stop("cannot identify lon/lat dimensions: ", paste(dn, collapse = ", "))
  lon <- v$dim[[ilon]]$vals; lat <- v$dim[[ilat]]$vals
  il <- which(lon > box[["west"]] & lon < box[["east"]] + 0.01)
  jl <- which(lat > box[["south"]] & lat < box[["north"]] + 0.01)
  start <- count <- integer(3)
  start[ilon] <- min(il); count[ilon] <- length(il)
  start[ilat] <- min(jl); count[ilat] <- max(jl) - min(jl) + 1
  start[itim] <- 1; count[itim] <- v$dim[[itim]]$len
  x <- ncvar_get(nc, v, start = start, count = count, collapse_degen = FALSE)
  x <- aperm(array(x, dim = count), c(ilon, ilat, itim))            # -> lon x lat x day
  la <- lat[min(jl):max(jl)]
  ord <- order(la); x <- x[, ord, , drop = FALSE]; la <- la[ord]     # latitude ascending
  tu <- v$dim[[itim]]$units; tv <- v$dim[[itim]]$vals
  origin <- as.Date(sub(".*since\\s+([0-9]{4}-[0-9]{1,2}-[0-9]{1,2}).*", "\\1", tu))
  dates <- if (grepl("^days", tu)) origin + floor(tv) else if (grepl("^hours", tu)) origin + floor(tv / 24) else
    if (grepl("^seconds", tu)) origin + floor(tv / 86400) else stop("unknown time units: ", tu)
  list(lon = lon[il], lat = la, dates = dates, rain = x, units = v$units, variable = v$name)
}

for (y in years) {
  out <- file.path(out_dir, sprintf("sm2rain_%d.rds", y))
  if (file.exists(out)) { cat(y, "exists\n"); next }
  f <- pick(y)
  dest <- file.path(tmp_dir, f$name)
  if (!file.exists(dest) || file.size(dest) != f$size) {
    cat(format(Sys.time(), "%H:%M"), "downloading", f$name, sprintf("(%.1f GB)", f$size / 1e9), "...\n")
    curl::curl_download(f$url, dest, quiet = FALSE)
    if (file.size(dest) != f$size) stop("download of ", f$name, " is incomplete; run the script again")
  }
  w <- read_window(dest)
  w$source <- paste("Zenodo", record, f$name)
  cat(sprintf("  %d: %d x %d cells, %d days (%s..%s), lon %.2f..%.2f, lat %.2f..%.2f, rain %.1f..%.1f %s, %.1f%% missing\n",
              y, length(w$lon), length(w$lat), length(w$dates), min(w$dates), max(w$dates), min(w$lon), max(w$lon),
              min(w$lat), max(w$lat), min(w$rain, na.rm = TRUE), max(w$rain, na.rm = TRUE), w$units,
              100 * mean(is.na(w$rain))))
  saveRDS(w, out)
  if (!keep_global) unlink(dest)
}
have <- sum(file.exists(file.path(out_dir, sprintf("sm2rain_%d.rds", years))))
cat(have, "of", length(years), "years present in", out_dir, "\n")
