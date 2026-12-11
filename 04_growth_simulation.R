# 04_growth_simulation: juvenile giant sequoia growth and fire escape sim


# structure partly follows york et al. (2011): growth = saturating light term + linear soil term, faster on ash.

# constants are assumed scenario values as opposed to being fitted to york et al. (2011).

# twi stands in for the papers used soil resource index.

# 1.01 load packages ----
library(terra)
library(sf)

# 1.02 inputs ----
twi_fine <- rast("data/site1_redwood_mountain_grove/processed/hydrology/twi_filtered.tif")
stems    <- st_read("data/site1_redwood_mountain_grove/processed/stems/large_stems.shp")
polygon  <- st_read("data/site1_redwood_mountain_grove/site1_redwood_mountain_grove.shp")

stems <- st_transform(stems, crs(twi_fine))

# fire years for usbsg001, 1700 - 1899, from 03 (burnr composite)
fire_record <- readRDS("data/site1_redwood_mountain_grove/processed/fire_return/usbsg001_fire_years_1700_1899.rds")

# 1.03 5 m grid ----
cell_size <- 5
twi <- aggregate(twi_fine, fact = round(cell_size / res(twi_fine)[1]), fun = "mean", na.rm = TRUE)
twi <- mask(twi, vect(st_transform(polygon, crs(twi_fine))))   # only cells inside the site

# 1.04 light proxy ----
# light rises with distance from the nearest large stem assumed rather than measured

d_max     <- 40          # m, beyond this a cell counts as fully open
light_min <- 10           # % light directly under a large stem
light_max <- 80           # % light in the open

stem_rast <- rasterize(vect(stems), twi, field = 1)
dist_stem <- mask(distance(stem_rast), twi)
solar_rad <- light_min + (light_max - light_min) * clamp(dist_stem, lower = 0, upper = d_max) / d_max

grid_final <- c(twi, solar_rad)
names(grid_final) <- c("twi", "solar_rad")

# 1.05 constants assumed ----
initial_height_cm <- 10      # seedling height when it germinates
flame_height_cm   <- 200     # below this a seedling is killed by fire
max_light_growth  <- 20      # cm/yr ceiling for the light term
light_half_sat    <- 35      # % light at half the ceiling
twi_slope         <- 1.5     # cm/yr per unit twi
ash_boost         <- 1.27    # growth on ash (york et al. 2011: +27% height), held for the whole gap

# 1.06 growth per cell ----
# one seedling per 5 m cell
cohort <- as.data.frame(grid_final, xy = TRUE, cells = TRUE, na.rm = TRUE)

light_effect <- (max_light_growth * cohort$solar_rad) / (light_half_sat + cohort$solar_rad)
soil_effect  <- cohort$twi * twi_slope
base_growth  <- pmax(light_effect + soil_effect, 0)

# twi-only -- light held at the site mean therefore cells differ by twi alone
light_const     <- mean(cohort$solar_rad)
base_growth_twi <- pmax((max_light_growth * light_const) / (light_half_sat + light_const) + soil_effect, 0)

# fire-free years each cell needs to grow from 10 cm to flame height, on ash
cohort$years_needed <- ceiling((flame_height_cm - initial_height_cm) / (base_growth * ash_boost))

# 1.07 replay of the fire record ----
# new seedling created in every cell after each fire, escaped if over flame height by the next fire, otherwise killed, last fire not used as no 
# fire then follows it
cohort_db <- list()
for (k in 1:(length(fire_record) - 1)) {
  interval   <- fire_record[k + 1] - fire_record[k]
  height     <- initial_height_cm + base_growth * ash_boost * interval
  height_twi <- initial_height_cm + base_growth_twi * ash_boost * interval
  cohort_db[[k]] <- data.frame(
    cell        = cohort$cell,
    spawn_year  = fire_record[k],
    next_fire   = fire_record[k + 1],
    interval    = interval,
    height_cm   = round(height, 1),
    escaped     = height >= flame_height_cm,
    escaped_twi = height_twi >= flame_height_cm
  )
}
cohort_db <- do.call(rbind, cohort_db)

# share of the 32 seedlings that escaped in each cell
p_by_cell <- aggregate(cbind(escaped, escaped_twi) ~ cell, data = cohort_db, FUN = mean)
cohort$p_escape     <- p_by_cell$escaped[match(cohort$cell, p_by_cell$cell)]
cohort$p_escape_twi <- p_by_cell$escaped_twi[match(cohort$cell, p_by_cell$cell)]


# 1.08 save ----
sim_dir <- "data/site1_redwood_mountain_grove/processed/simulation/"
dir.create(sim_dir, recursive = TRUE, showWarnings = FALSE)

saveRDS(cohort_db, paste0(sim_dir, "cohort_database.rds"))

p_rast <- rast(twi); names(p_rast) <- "p_escape"
p_rast[cohort$cell] <- cohort$p_escape
writeRaster(p_rast, paste0(sim_dir, "escape_probability.tif"), overwrite = TRUE)

y_rast <- rast(twi); names(y_rast) <- "years_needed"
y_rast[cohort$cell] <- cohort$years_needed
writeRaster(y_rast, paste0(sim_dir, "years_needed.tif"), overwrite = TRUE)

# 1.09 summaries ----
# whole site
data.frame(
  n_cells             = nrow(cohort),
  n_fires_used        = length(fire_record) - 1,
  median_years_needed = median(cohort$years_needed),
  mean_p_escape       = round(mean(cohort$p_escape), 3)
)

# share of the grove which escaped after each fire 
aggregate(escaped ~ spawn_year, data = cohort_db, FUN = mean)

# 1.10 are large stems where escape is likely?  ----


# uses the twi-only version

stem_cells <- unique(cells(twi, vect(stems))[, "cell"])
at_stems   <- cohort$cell %in% stem_cells

data.frame(
  group                    = c("all cells", "cells with a large stem"),
  n_cells                  = c(nrow(cohort), sum(at_stems)),
  median_twi               = round(c(median(cohort$twi), median(cohort$twi[at_stems])), 2),
  median_p_escape_twi_only = round(c(median(cohort$p_escape_twi), median(cohort$p_escape_twi[at_stems])), 3)
)


# 1.12 does the shape of the twi response matter actually? ----
# model assumes wetter is always beneficial. here its reran with three shapes for the twi effect.

# same fire record in every version and the average twi effect is matched,so differences come from the shape only. the shapes are assumed and not fitted

# peaked version 

twi_peak   <- median(cohort$twi)
twi_spread <- sd(cohort$twi)
raw_peak   <- exp(-(cohort$twi - twi_peak)^2 / (2 * twi_spread^2))
peak_scale <- mean(cohort$twi * twi_slope) / mean(raw_peak)

soil_fun <- list(
  linear = function(x) x * twi_slope,
  flat   = function(x) rep(mean(cohort$twi * twi_slope), length(x)),
  peaked = function(x) peak_scale * exp(-(x - twi_peak)^2 / (2 * twi_spread^2))
)
soil_versions <- lapply(soil_fun, function(f) f(cohort$twi))

for (v in names(soil_versions)) {
  growth_v  <- pmax(light_effect + soil_versions[[v]], 0)
  escaped_v <- rep(0, nrow(cohort))
  for (k in 1:(length(fire_record) - 1)) {
    interval  <- fire_record[k + 1] - fire_record[k]
    escaped_v <- escaped_v + (initial_height_cm + growth_v * ash_boost * interval >= flame_height_cm)
  }
  cohort[[paste0("p_escape_", v)]] <- escaped_v / (length(fire_record) - 1)
}

# linear!
all.equal(cohort$p_escape_linear, cohort$p_escape)

# mean escape for each shape, whole site
shape_table <- data.frame(
  version       = c("linear", "flat", "peaked"),
  mean_p_escape = round(c(mean(cohort$p_escape_linear), mean(cohort$p_escape_flat), mean(cohort$p_escape_peaked)), 3)
)
shape_table

# how similar are the three maps?
round(cor(cohort[, c("p_escape_linear", "p_escape_flat", "p_escape_peaked")], method = "spearman"), 2)

write.csv(shape_table, paste0(sim_dir, "escape_by_twi_shape.csv"), row.names = FALSE)

twi_grid <- seq(min(cohort$twi), max(cohort$twi), length.out = 100)
curves <- do.call(rbind, lapply(names(soil_fun), function(v) {
  data.frame(version = v, twi = twi_grid, growth = soil_fun[[v]](twi_grid))
}))
write.csv(curves, paste0(sim_dir, "twi_response_shapes.csv"), row.names = FALSE)

for (v in names(soil_versions)) {
  r <- rast(twi)
  names(r) <- paste0("p_escape_", v)
  r[cohort$cell] <- cohort[[paste0("p_escape_", v)]]
  writeRaster(r, paste0(sim_dir, "escape_probability_", v, ".tif"), overwrite = TRUE)
}
