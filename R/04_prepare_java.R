# 04_prepare_java.R
# Puts the three rainfall products on one grid and one daily time axis for Java (incl. Madura and Bali):
#   ERA5 hourly total precipitation  (data/raw/era5/*.nc)          -> daily totals, mm/day
#   IMERG Final daily, 0.1 degree     (data/raw/imerg/imerg_*.rds)  -> mm/day
#   SM2RAIN-ASCAT daily, 0.1 degree   (data/raw/sm2rain/*.rds)      -> mm/day (kg m-2 per day)
#
# Common grid: the native ERA5 0.25 degree grid. A 0.25 degree cell covers centre +- 0.125 degree; the
# 0.1 degree IMERG and SM2RAIN cells whose centres fall inside it are averaged (non-missing cells only).
# Land: SM2RAIN-ASCAT is a land-only product. A 0.25 degree cell is kept when at least half of its
# 0.1 degree SM2RAIN cells are land (have data on at least half of the days).
# Days: 2016-01-01 to 2019-12-30 (1460 days). The ERA5 total of day D (00-24 UTC) is the sum of the hourly
# accumulations ending at 01:00 .. 24:00 of D; 31 December 2019 would need 1 January 2020, 00:00, which
# is not part of the download, so the period ends on 30 December 2019. IMERG and SM2RAIN days are UTC days.
#
# Output
#   data/processed/java_daily.rds   list with
#     dates      Date vector (1460)
#     cells      data.frame: cell id, lon, lat (centre), n_imerg, n_sm2rain (0.1 degree cells averaged)
#     era5, imerg, sm2rain   matrices [cell x day], mm/day, NA where a product has no value
#     info       notes (grid, period, sources)
#   results/data_check/  overview figures and a summary table
#
# Usage (from the project root):  source("R/04_prepare_java.R")

for (p in c("ncdf4")) if (!requireNamespace(p, quietly = TRUE)) install.packages(p)
library(ncdf4)

dates <- seq(as.Date("2016-01-01"), as.Date("2019-12-30"), by = "day")
out_dir <- file.path("data", "processed")
chk_dir <- file.path("results", "data_check")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(chk_dir, recursive = TRUE, showWarnings = FALSE)

# ---- ERA5: hourly -> daily ---------------------------------------------------------------------
read_era5 <- function(path) {
  nc <- nc_open(path); on.exit(nc_close(nc))
  v <- nc$var[["tp"]]
  if (is.null(v)) stop("no variable 'tp' in ", path)
  dn <- vapply(v$dim, function(d) d$name, "")
  ilon <- grep("^lon", dn); ilat <- grep("^lat", dn); itim <- grep("time", dn)
  other <- setdiff(seq_along(dn), c(ilon, ilat, itim))
  x <- ncvar_get(nc, v, collapse_degen = FALSE)
  x <- array(x, dim = vapply(v$dim, function(d) d$len, 0L))
  if (length(other) > 0) {                         # e.g. 'expver': keep the first non-missing value
    x <- apply(x, c(ilon, ilat, itim), function(z) { z <- z[!is.na(z)]; if (length(z)) z[1] else NA_real_ })
  } else x <- aperm(x, c(ilon, ilat, itim))
  tu <- v$dim[[itim]]$units; tv <- v$dim[[itim]]$vals
  step <- c(seconds = 1, hours = 3600, days = 86400)[[sub("\\s.*", "", tolower(tu))]]
  origin <- as.POSIXct(sub(".*since\\s+([0-9-]+[ T]?[0-9:]*).*", "\\1", tu), tz = "UTC",
                       tryFormats = c("%Y-%m-%d %H:%M:%S", "%Y-%m-%dT%H:%M:%S", "%Y-%m-%d %H:%M", "%Y-%m-%d"))
  list(lon = v$dim[[ilon]]$vals, lat = v$dim[[ilat]]$vals, time = origin + tv * step,
       tp = x, units = v$units)
}

era5_files <- list.files(file.path("data", "raw", "era5"), pattern = "\\.nc$", full.names = TRUE)
if (length(era5_files) == 0) stop("no ERA5 files in data/raw/era5")
cat("reading", length(era5_files), "ERA5 files\n")
e <- lapply(era5_files, read_era5)
lon_e <- e[[1]]$lon; lat_e <- e[[1]]$lat
for (z in e) if (!isTRUE(all.equal(z$lon, lon_e)) || !isTRUE(all.equal(z$lat, lat_e))) stop("ERA5 files have different grids")
time_e <- do.call(c, lapply(e, `[[`, "time"))
tp <- array(unlist(lapply(e, `[[`, "tp")), dim = c(length(lon_e), length(lat_e), length(time_e)))
keep <- !duplicated(time_e); tp <- tp[, , keep, drop = FALSE]; time_e <- time_e[keep]
units_e <- e[[1]]$units; rm(e)
# accumulation over the hour ending at t belongs to the day of t - 1 hour
day_e <- as.Date(time_e - 3600, tz = "UTC")
era5_day <- array(NA_real_, dim = c(length(lon_e), length(lat_e), length(dates)))
n_hours <- integer(length(dates))
for (k in seq_along(dates)) {
  idx <- which(day_e == dates[k]); n_hours[k] <- length(idx)
  if (length(idx) == 24) era5_day[, , k] <- apply(tp[, , idx, drop = FALSE], c(1, 2), sum)
}
scale_e <- if (grepl("^m$|metre|meter", units_e)) 1000 else 1      # m -> mm
era5_day <- pmax(era5_day * scale_e, 0)                              # tiny negative values from packing
cat(sprintf("ERA5: %d of %d days complete (24 hours); grid %d x %d, units '%s' -> mm/day\n",
            sum(n_hours == 24), length(dates), length(lon_e), length(lat_e), units_e))
if (any(n_hours != 24)) cat("  days without 24 hours:", format(dates[n_hours != 24][1:min(5, sum(n_hours != 24))]), "...\n")

# common grid = ERA5 grid, latitude ascending
o <- order(lat_e); lat_e <- lat_e[o]; era5_day <- era5_day[, o, , drop = FALSE]

# ---- map 0.1 degree cells to 0.25 degree cells --------------------------------------------------
to_cell <- function(fine, coarse) {
  i <- findInterval(fine, c(coarse - 0.125, max(coarse) + 0.125), rightmost.closed = FALSE)
  ifelse(i >= 1 & i <= length(coarse), i, NA_integer_)
}
aggregate_fine <- function(arr, lon_f, lat_f) {               # arr: lon_f x lat_f x day -> lon_e x lat_e x day
  ci <- to_cell(lon_f, lon_e); cj <- to_cell(lat_f, lat_e)
  out <- array(NA_real_, dim = c(length(lon_e), length(lat_e), dim(arr)[3]))
  nfine <- matrix(0L, length(lon_e), length(lat_e))
  for (a in seq_along(lon_e)) for (b in seq_along(lat_e)) {
    ii <- which(ci == a); jj <- which(cj == b)
    if (length(ii) == 0 || length(jj) == 0) next
    nfine[a, b] <- length(ii) * length(jj)
    out[a, b, ] <- apply(arr[ii, jj, , drop = FALSE], 3, function(z) if (all(is.na(z))) NA_real_ else mean(z, na.rm = TRUE))
  }
  list(x = out, nfine = nfine)
}

# ---- IMERG -------------------------------------------------------------------------------------
im_files <- file.path("data", "raw", "imerg", sprintf("imerg_%s.rds", format(dates, "%Y%m%d")))
miss <- !file.exists(im_files)
if (any(miss)) stop(sum(miss), " IMERG days are missing, e.g. ", format(dates[miss][1]), "; run 03b_download_imerg.R again")
first <- readRDS(im_files[1]); lon_i <- first$lon; lat_i <- first$lat
im <- array(NA_real_, dim = c(length(lon_i), length(lat_i), length(dates)))
for (k in seq_along(dates)) {
  w <- readRDS(im_files[k])
  if (!isTRUE(all.equal(w$lon, lon_i)) || !isTRUE(all.equal(w$lat, lat_i))) stop("IMERG grid differs on ", format(dates[k]))
  im[, , k] <- w$precip
}
im[im < 0] <- NA
o <- order(lat_i); lat_i <- lat_i[o]; im <- im[, o, , drop = FALSE]
cat(sprintf("IMERG: %d days, grid %d x %d, units '%s'\n", length(dates), length(lon_i), length(lat_i), first$units))
im_c <- aggregate_fine(im, lon_i, lat_i); rm(im)

# ---- SM2RAIN-ASCAT -----------------------------------------------------------------------------
yrs <- sort(unique(as.integer(format(dates, "%Y"))))
sm_list <- lapply(yrs, function(y) {
  f <- file.path("data", "raw", "sm2rain", sprintf("sm2rain_%d.rds", y))
  if (!file.exists(f)) stop("missing ", f, "; run 03c_download_sm2rain.R again")
  readRDS(f)
})
lon_s <- sm_list[[1]]$lon; lat_s <- sm_list[[1]]$lat
sm_dates <- do.call(c, lapply(sm_list, `[[`, "dates"))
sm <- array(unlist(lapply(sm_list, `[[`, "rain")), dim = c(length(lon_s), length(lat_s), length(sm_dates)))
units_s <- sm_list[[1]]$units; rm(sm_list)
sm <- sm[, , match(dates, sm_dates), drop = FALSE]
sm[sm < 0] <- NA
cat(sprintf("SM2RAIN-ASCAT: %d of %d days present, grid %d x %d, units '%s'\n",
            sum(!is.na(match(dates, sm_dates))), length(dates), length(lon_s), length(lat_s), units_s))
land_fine <- apply(!is.na(sm), c(1, 2), mean) >= 0.5          # 0.1 degree land cells
sm_c <- aggregate_fine(sm, lon_s, lat_s)
land_frac <- matrix(NA_real_, length(lon_e), length(lat_e))
ci <- to_cell(lon_s, lon_e); cj <- to_cell(lat_s, lat_e)
for (a in seq_along(lon_e)) for (b in seq_along(lat_e)) {
  ii <- which(ci == a); jj <- which(cj == b)
  if (length(ii) && length(jj)) land_frac[a, b] <- mean(land_fine[ii, jj])
}
rm(sm)

# ---- keep land cells and write ------------------------------------------------------------------
land <- !is.na(land_frac) & land_frac >= 0.5
idx <- which(land, arr.ind = TRUE)
idx <- idx[order(idx[, 2], idx[, 1]), , drop = FALSE]               # south to north, west to east
P <- nrow(idx)
flat <- function(arr) t(vapply(seq_len(P), function(p) arr[idx[p, 1], idx[p, 2], ], numeric(length(dates))))
cells <- data.frame(cell = seq_len(P), lon = lon_e[idx[, 1]], lat = lat_e[idx[, 2]],
                    land_frac = land_frac[idx], n_imerg = im_c$nfine[idx], n_sm2rain = sm_c$nfine[idx])
res <- list(dates = dates, cells = cells,
            era5 = flat(era5_day), imerg = flat(im_c$x), sm2rain = flat(sm_c$x),
            info = list(grid = "ERA5 native 0.25 degree; IMERG and SM2RAIN 0.1 degree cells averaged into it",
                        land = "0.25 degree cell kept if >= 50% of its 0.1 degree SM2RAIN cells are land",
                        period = "2016-01-01 to 2019-12-30 (UTC days)", units = "mm/day",
                        era5_days_with_24_hours = sum(n_hours == 24),
                        sources = c("ERA5 reanalysis-era5-single-levels total_precipitation",
                                    "GPM_3IMERGDF V07", "SM2RAIN-ASCAT v2.1.2n (Zenodo 10376109)")))
saveRDS(res, file.path(out_dir, "java_daily.rds"))

# ---- checks ------------------------------------------------------------------------------------
summ <- do.call(rbind, lapply(c("era5", "imerg", "sm2rain"), function(k) {
  x <- res[[k]]
  data.frame(product = k, missing_pct = round(100 * mean(is.na(x)), 2),
             mean_mm_day = round(mean(x, na.rm = TRUE), 2),
             annual_mm = round(365.25 * mean(x, na.rm = TRUE)),
             wet_day_pct_1mm = round(100 * mean(x >= 1, na.rm = TRUE), 1),
             max_mm_day = round(max(x, na.rm = TRUE), 1))
}))
ok3 <- !is.na(res$era5) & !is.na(res$imerg) & !is.na(res$sm2rain)
cr <- function(a, b) round(cor(res[[a]][ok3], res[[b]][ok3]), 3)
write.csv(summ, file.path(chk_dir, "summary.csv"), row.names = FALSE)

png(file.path(chk_dir, "mean_rainfall_maps.png"), width = 2400, height = 1100, res = 200)
op <- par(mfrow = c(1, 3), mar = c(4, 4, 3, 1), las = 1)
pal <- colorRampPalette(c("#cde2fb", "#86b6ef", "#3987e5", "#1c5cab", "#0d366b"))(20)
zl <- range(sapply(c("era5", "imerg", "sm2rain"), function(k) range(rowMeans(res[[k]], na.rm = TRUE), na.rm = TRUE)))
for (k in c("era5", "imerg", "sm2rain")) {
  m <- matrix(NA_real_, length(lon_e), length(lat_e)); m[idx] <- rowMeans(res[[k]], na.rm = TRUE)
  image(lon_e, lat_e, m, col = pal, zlim = zl, asp = 1, xlab = "longitude", ylab = "latitude",
        main = sprintf("%s: mean %.1f mm/day", toupper(k), mean(res[[k]], na.rm = TRUE)), font.main = 1)
}
par(op); invisible(dev.off())

cat(sprintf("\n%d land cells of 0.25 degree, %d days\n", P, length(dates)))
print(summ, row.names = FALSE)
cat(sprintf("days with all three products: %.1f%% of cell-days\n", 100 * mean(ok3)))
cat(sprintf("correlation of daily amounts: ERA5-IMERG %.3f, ERA5-SM2RAIN %.3f, IMERG-SM2RAIN %.3f\n",
            cr("era5", "imerg"), cr("era5", "sm2rain"), cr("imerg", "sm2rain")))
cat("written:", file.path(out_dir, "java_daily.rds"), "and", chk_dir, "\n")
