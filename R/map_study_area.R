## map_study_area.R
## Study-area map for the project page: Gulf of Maine and Scotian Shelf
## bathymetry, a yellow box around Grand Manan Basin, and labels for the main
## features. Standalone: not part of run_narw.R, and it does not use SPUE.
##
## Base map style copied from gom-utils/maps/gom_bathy_station_maps.R (first
## section, NWA300.png): marmap, NOAA ETOPO bathymetry, white land, light to
## dark blue from 0 to 400 m, depth contours every 100 m.
##
## Needs:   internet the first time (ETOPO1 from NOAA ERDDAP); package marmap
## Writes:  site/img/map_gulf_of_maine.png  (the page figure, overwritten)
##          data/map/ (cached bathymetry, gitignored, so reruns skip the download)
##
## Run from the repo root (open gmb-narw-foraging.Rproj).

library(marmap)


## ---------------------------------------------------------------------------
## 1. Bathymetry
## ---------------------------------------------------------------------------
## ETOPO1 (1 arc-minute) from NOAA CoastWatch ERDDAP. marmap's own
## getNOAA.bathy() uses a different NOAA server that was down (HTTP 503) on
## 2026-12-16, so the grid is read from ERDDAP as a csv and turned into a
## marmap bathy object. 1 arc-minute is fine for a page figure.
## The download covers a little more than the plotted area so the edges are
## filled, and is saved in data/map/ so reruns skip it.

dir.create("data/map", recursive = TRUE, showWarnings = FALSE)

bathy_file <- "data/map/etopo1_gom_72.5W_61.5W_40.5N_46.5N.csv"

if (!file.exists(bathy_file)) {
  erddap_url <- paste0(
    "https://coastwatch.pfeg.noaa.gov/erddap/griddap/etopo180.csv?",
    "altitude%5B(40.5):1:(46.5)%5D%5B(-72.5):1:(-61.5)%5D")
  download.file(erddap_url, bathy_file, mode = "wb")
}

# ERDDAP csv: a header row, then a units row (skipped), then
# latitude, longitude, altitude (m, negative below sea level).
etopo <- read.csv(bathy_file, skip = 2, header = FALSE,
                  col.names = c("lat", "lon", "altitude"))
cat("ETOPO1 points read:", nrow(etopo), "\n")

# as.bathy() wants lon, lat, depth columns in that order.
gom <- as.bathy(etopo[, c("lon", "lat", "altitude")])
cat("Bathymetry grid:", nrow(gom), "x", ncol(gom), "cells\n")


## ---------------------------------------------------------------------------
## 2. Grand Manan Basin box
## ---------------------------------------------------------------------------
## A plain box around the GMB 150 m polygon (the polygon every GMB term uses).
## The polygon spans 67.06-66.33 W and 43.86-44.79 N
## (gom-plankton-data-products/geography/poly_GMB_150.csv); the box adds a
## small margin so its outline does not sit on the basin edge.
## Colour and weight follow the box on the NARWC 2026 slide (#FFCD22, 4.5 pt).

gmb_box <- c(lon_min = -67.15, lon_max = -66.25,
             lat_min =  43.78, lat_max =  44.87)

gmb_yellow <- "#FFCD22"


## ---------------------------------------------------------------------------
## 3. Label colours
## ---------------------------------------------------------------------------
## Labels on deep (dark blue) water are white; labels on shallow water or land
## are dark navy, so each reads against its background without a halo.
## Label positions are approximate centres, placed by eye, and set in the
## text() calls below (one call per label, because text() takes one rotation
## per call). Water features are in italics (font = 3), the usual convention.

navy <- "#13294b"


## ---------------------------------------------------------------------------
## 4. Plot
## ---------------------------------------------------------------------------

png("site/img/map_gulf_of_maine.png", width = 8, height = 5.6, units = "in",
    res = 300)

# Margins small: the map fills the figure, no axes.
par(mar = c(0.5, 0.5, 0.5, 0.5))

# Base map. bpal: land (0 to max) white; water light blue at 0 m to dark blue at
# 400 m, and dark blue below 400 m (without that range the deep ocean off the
# shelf is left white and reads as land). step = 100 draws depth contours
# every 100 m.
plot(gom, image = TRUE, land = TRUE, deep = -500, shallow = 0, step = 100,
     axes = FALSE, lwd = 0.5, col = "grey30",
     bpal = list(c(0, max(gom), "white", "white", "white"),
                 c(min(gom), -400, "darkblue", "darkblue"),
                 c(-400, 0, "darkblue", "lightblue")),
     xlim = c(-71.6, -62.3), ylim = c(41.0, 46.0),
     xlab = "", ylab = "", main = "")

# Coastline on top of the contours, a little heavier. A bathy object is a
# matrix with longitudes as row names and latitudes as column names.
gom_lon <- as.numeric(rownames(gom))
gom_lat <- as.numeric(colnames(gom))
contour(gom_lon, gom_lat, unclass(gom), levels = 0, add = TRUE,
        drawlabels = FALSE, lwd = 0.9, col = "black")

# Grand Manan Basin box.
rect(gmb_box["lon_min"], gmb_box["lat_min"],
     gmb_box["lon_max"], gmb_box["lat_max"],
     border = gmb_yellow, lwd = 3)

# Water feature labels (lon, lat, text, rotation in degrees).
text(-65.45, 45.03, "Bay of Fundy",      srt = 28, col = navy,    font = 3, cex = 0.9)
text(-67.45, 43.55, "Jordan Basin",      srt = 0,  col = "white", font = 3, cex = 0.95)
text(-69.55, 42.80, "Wilkinson Basin",   srt = 0,  col = "white", font = 3, cex = 0.95)
text(-67.55, 42.30, "Georges Basin",     srt = 0,  col = "white", font = 3, cex = 0.95)
text(-65.85, 42.20, "Northeast Channel", srt = 55, col = "white", font = 3, cex = 0.95)
text(-62.95, 43.95, "Scotian Shelf",     srt = 28, col = "white", font = 3, cex = 0.95)

# Boston: a point and a label below it, on land.
points(-71.06, 42.36, pch = 19, cex = 0.8, col = navy)
text(-71.06, 42.36, "Boston", pos = 1, col = navy, cex = 0.95)

dev.off()

cat("Wrote site/img/map_gulf_of_maine.png\n")
