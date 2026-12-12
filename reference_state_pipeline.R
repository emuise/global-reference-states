# =============================================================================
# Global availability of contemporary protected reference states
# =============================================================================
#
# WHAT THIS SCRIPT DOES
#   For every unprotected ~1 km land cell, look for a "reference" cell: one that
#   is protected, natural, has low human modification, is in the same
#   ecoregion, and has a similar climate and topography. Then report how much
#   land has a reference, by country, ecoregion and biome.
#   The design is described in "Global availability of contemporary protected
#   reference states.md". Section numbers below match the steps listed there.
#
# HOW THE DATA FLOW
#   Each step writes its result to disk and the next step reads it back. A step
#   is skipped if its output already exists, so the script can be stopped and
#   restarted at any point.
#
#   Step 0  Download raw inputs                      -> data/
#   Step 1  Put every layer on one 30 arc-sec grid   -> out/clim.tif, topo.tif, ghm.tif,
#                                                       eco.tif, cty.tif (+ lookup tables)
#   Step 2  Rasterize protected areas (PAs)          -> out/pa_frac_*.tif, pa_id_*.tif
#   Step 3  WorldCover 10 m -> 1 km class fractions  -> out/wc_frac/*.tif
#   Step 4  Natural fraction and modal natural class -> out/nat_frac.tif, nat_class_id.tif,
#                                                       excluded.tif
#   Step 5  PCA of climate + topography              -> out/pca.rds, out/pcs.tif
#   Step 6  Patches of the reference pool            -> out/pool_patch.tif
#   ------------------------------------------------------------------------------
#   Step 7  RASTERS -> ONE TABLE. Every land cell becomes one row, and every
#           layer above becomes a column. The table is saved as parquet files,
#           one folder per ecoregion. From here on the script works only on
#           tables (dplyr), one ecoregion at a time.
#                                                    -> out/cells/eco=<id>/*.parquet
#   ------------------------------------------------------------------------------
#   Step 8  Distance from each cell to nearest PA    -> out/dist_pa/eco_<id>.parquet
#   Step 9  Calibrate the caliper, then count the    -> out/caliper_calibration.rds
#           reference cells of each focal cell          out/runs/<run>/...
#   Step 10 Summarise each run                       -> out/summaries/<run>/*.csv
#           Map each focal cell's reference count    -> out/maps/<run>/*.tif
#   Step 11 Run the baseline and sensitivity variants (calls steps 9-10)
#
# KEY VOCABULARY
#   focal cell      an unprotected cell that needs a reference
#   pool cell       a candidate reference: protected, natural, low gHM, has a PA id
#   stratum         a group of cells that may only match each other
#                   (ecoregion, optionally x natural class, optionally x country)
#   caliper         maximum environmental distance for a match to count
#   reference cell  (of a focal cell) a pool cell in the same stratum, within
#                   the caliper. A focal cell is "matched" if it has at least
#                   one (enough to compare against one reference value), and
#                   has "plenty" if it has at least k_max (enough to compare
#                   against a distribution of reference values).
#   environmental distance
#                   Euclidean distance between two cells on the whitened
#                   principal components (step 5), in SD units
#
# SIZE
#   Downloads are roughly 150-250 GB, mostly WorldCover and gHM. WorldCover
#   tiles are deleted once aggregated unless cfg$keep_wc_tiles is TRUE.
#
# LICENCE NOTE
#   WDPA / WD-OECM terms of use: non-commercial use only, with citation.
#   Read https://www.protectedplanet.net/en/legal before downloading.
# =============================================================================


# Packages ---------------------------------------------------------------------
# Install with:
#   renv::install(c("terra", "arrow", "dplyr", "tidyr", "purrr", "readr",
#                   "stringr", "tibble", "magrittr", "here", "RANN", "nabor",
#                   "curl"))
#   renv::snapshot()

# terra is loaded first so that the tidyverse versions of shared names win.
# The two terra functions we use that get masked, extract() (by magrittr
# and tidyr) and intersect() (by dplyr), are always written terra::extract()
# and terra::intersect() below.
library(terra)     # rasters and vectors
library(magrittr)  # %>%
library(dplyr)     # data manipulation
library(tidyr)     # expand_grid(), unite(), replace_na(), drop_na()
library(purrr)     # map(), walk() and friends
library(readr)     # write_csv()
library(stringr)   # string helpers, including str_glue()
library(tibble)    # tibble()
library(arrow)     # parquet files bigger than memory
library(RANN)      # nn2(): k-nearest-neighbour search (kd-tree)
library(here)      # here(): paths relative to the project root


# Settings ---------------------------------------------------------------------
cfg <- list(
  # here() builds paths from the project root (the folder with the .Rproj /
  # renv files), so the script works whatever the working directory is.
  data_dir = here("data"),
  out_dir  = here("out"),

  # Reference years
  ref_year = 2021,        # land cover year; PAs kept only if STATUS_YR <= this
  ghm_year = 2020,        # nearest year in the gHM v3 consistent time series

  # Latitude band (the EarthEnv topography covers 56 S to 84 N)
  ymin = -56,
  ymax = 84,

  # Definitions (section 5 of the design document)
  nat_min  = 0.90,        # a cell is "natural" if natural classes cover >= this share
  ghm_max  = 0.10,        # pool cells must have gHM <= this (Inf = no filter)
  pa_cover = 0.50,        # a cell is "protected" if PAs cover >= this share
  pa_set   = "strict",    # "strict" = IUCN Ia-IV + OECMs; "all" = every category + OECMs
  iucn_strict = c("Ia", "Ib", "II", "III", "IV"),

  # Environmental space (step 5)
  pc_var = 0.95,          # share of variance the retained principal components explain
  pca_spacing_km = 25,    # spacing of the equal-area sample grid (~215,000 land points)

  # Caliper calibration (step 9a)
  cal_q = 0.90,           # caliper = this quantile of pool-to-other-PA distances
  cal_n = 2e5,            # number of pool cells to sample for calibration
  cal_k = 200,            # neighbours searched before the per-PA fallback

  # Matching (step 9b)
  # To compare a focal cell against one reference value, one reference cell
  # is enough. To compare it against a distribution of reference values, it
  # needs plenty of them. k_max is "plenty": reference counts stop there.
  k_max      = 100,       # If raised, lower chunk_size by the same factor.
  chunk_size = 5e4,       # focal cells per nearest-neighbour search

  # Other
  pa_tile = 10,                         # tile size (degrees) for PA rasterization
  near_km = c(1, 5, 10, 25, 50),        # distance-to-PA bins for reporting (km)
  keep_wc_tiles = FALSE,                # keep raw 10 m WorldCover tiles?
  wc_batch = 6                          # WorldCover tiles downloaded in parallel
)

# Collapsed natural land-cover classes (step 4). The order matters: it breaks
# ties when two classes have the same share of a cell.
nat_classes <- c("wet", "tree", "shrub", "grass", "sparse")

c(cfg$data_dir, cfg$out_dir, file.path(cfg$out_dir, "tmp")) %>%
  walk(\(d) dir.create(d, showWarnings = FALSE, recursive = TRUE))

terraOptions(tempdir = file.path(cfg$out_dir, "tmp"), memfrac = 0.6, progress = 1)
options(timeout = 6 * 3600)


# Helpers ----------------------------------------------------------------------

# Build paths inside data/ and out/
data_path <- function(...) file.path(cfg$data_dir, ...)
out_path  <- function(...) file.path(cfg$out_dir, ...)

# Download `url` to `dest` unless `dest` already exists.
# The file is first written to `dest.part`. If the download is interrupted,
# the next attempt resumes from where it stopped instead of starting over.
# `dest.part` is renamed to `dest` only once complete.
# Returns TRUE on success. On failure: stops if `required`, otherwise FALSE.
download_once <- function(url, dest, required = TRUE, tries = 5) {
  if (file.exists(dest) && file.size(dest) > 0) {
    return(invisible(TRUE))
  }
  dir.create(dirname(dest), showWarnings = FALSE, recursive = TRUE)
  part_file <- str_glue("{dest}.part")

  for (attempt in seq_len(tries)) {
    result <- tryCatch(
      curl::multi_download(url, part_file, resume = TRUE, progress = interactive()),
      error = function(e) tibble(success = FALSE, status_code = NA, error = conditionMessage(e))
    )
    # 200 = full download, 206 = resumed, 416 = .part was already complete
    if (isTRUE(result$success) && result$status_code %in% c(200, 206, 416)) {
      return(invisible(file.rename(part_file, dest)))
    }
    # 403 / 404: the file is not there, so retrying will not help
    if (result$status_code %in% c(403, 404)) {
      unlink(part_file)
      break
    }
    # status_code 0 means no HTTP response at all (server down, timeout,
    # firewall); curl's own error message then says what went wrong.
    message(str_glue("Download attempt {attempt}/{tries} failed ",
                     "(status {result$status_code}): {basename(dest)}\n",
                     "  {result$error %||% ''}"))
    Sys.sleep(5 * attempt)
  }

  if (required) stop("Download failed: ", url)
  invisible(FALSE)
}

# Unzip `zip` into `exdir` unless `exdir` already has files in it.
unzip_once <- function(zip, exdir) {
  # Re-extract unless every file in the archive is already there: a partial
  # extraction (e.g. R's internal unzip stopping at a non-ASCII filename on
  # Windows) must not be mistaken for a finished one.
  # Non-ASCII names (e.g. WDPA's French docs folder) are skipped: their
  # encoding in the listing can't be converted on Windows.
  listed <- unzip(zip, list = TRUE)$Name
  listed <- listed[!grepl("/$", listed, useBytes = TRUE) & !grepl("[^ -~]", listed, useBytes = TRUE)]
  if (!all(file.exists(file.path(exdir, listed)))) {
    # Prefer an external unzip (e.g. Rtools'), which copes with UTF-8 names
    # and large members better than R's internal one.
    unzip_bin <- Sys.which("unzip")
    unzip(zip, exdir = exdir, overwrite = TRUE,
          unzip = if (nzchar(unzip_bin)) unzip_bin else "internal")
    missing <- listed[!file.exists(file.path(exdir, listed))]
    if (length(missing) > 0) {
      stop("unzip of ", zip, " is incomplete; missing e.g. ", missing[1])
    }
  }
  exdir
}

# Return the raster saved at `path`, creating it first if needed.
# `make` is only evaluated when the file does not exist yet: R evaluates
# function arguments lazily, so an expensive calculation passed as `make`
# never runs when the cached file is already there.
cached_rast <- function(path, make, datatype = "FLT4S") {
  if (!file.exists(path)) {
    writeRaster(make, path, datatype = datatype, overwrite = TRUE)
  }
  rast(path)
}

# Run `make()` once and mark the folder `dir` as finished by writing an
# empty DONE file to it. Used by steps whose output is a folder of files.
run_once <- function(dir, make) {
  done_file <- file.path(dir, "DONE")
  if (!file.exists(done_file)) {
    make()
    file.create(done_file)
  }
  invisible(dir)
}

# Field names differ between WDPA schema versions. Return the first of
# `candidates` that is a column of `df`, or NA (or an error) if none is.
first_present <- function(df, candidates, required = TRUE) {
  hit <- intersect(candidates, names(df))
  if (length(hit) > 0) return(hit[1])
  if (required) {
    stop("None of [", str_flatten_comma(candidates), "] found. Check the schema.")
  }
  NA_character_
}

# Every cell stores its position as (x, y, z) on a unit sphere (step 7), so
# geographic distance is a straight-line "chord" between two points. This
# converts the chord to a great-circle distance in km.
chord_to_km <- function(chord) 2 * 6371 * asin(pmin(chord / 2, 1))

# Choose the first .shp file found under `dir`, and read it as a SpatVector.
read_first_shapefile <- function(dir) {
  list.files(dir, "\\.shp$", full.names = TRUE, recursive = TRUE) %>%
    first() %>%
    vect()
}


# =============================================================================
# 0. Downloads
# =============================================================================

# Climate: CHELSA v2.1 (Karger et al. 2017), 30 arc-sec, 19 bioclim variables
# (1981-2010), one GeoTIFF per variable, ~100-200 MB each
bio_files <- data_path("chelsa", str_glue("CHELSA_bio{1:19}_1981-2010_V.2.1.tif"))

walk(bio_files, \(f) download_once(
  str_glue("https://os.zhdk.cloud.switch.ch/chelsav2/GLOBAL/climatologies/1981-2010/bio/{basename(f)}"),
  f
))

# Topography: EarthEnv (Amatulli et al. 2018), 1 km, median of GMTED2010 median
topo_vars <- c("elevation", "slope", "roughness", "tpi")
topo_files <- data_path("earthenv", str_glue("{topo_vars}_1KMmd_GMTEDmd.tif"))

walk(topo_vars, \(v) download_once(
  str_glue("https://data.earthenv.org/topography/{v}_1KMmd_GMTEDmd.tif"),
  data_path("earthenv", str_glue("{v}_1KMmd_GMTEDmd.tif"))
))

# Human modification: gHM v3 (Theobald et al. 2025), 300 m, all threats
# combined (AA), consistent time series. ~9.5 GB. Zenodo record 14449495.
ghm_file_name <- str_glue("HMv20240801_{cfg$ghm_year}c_AA.tif")
download_once(
  str_glue("https://zenodo.org/api/records/14449495/files/{ghm_file_name}/content"),
  data_path("ghm", ghm_file_name)
)

# Ecoregions: WWF / RESOLVE Ecoregions 2017 (Dinerstein et al. 2017)
download_once(
  "https://storage.googleapis.com/teow2016/Ecoregions2017.zip",
  data_path("ecoregions", "Ecoregions2017.zip")
)
unzip_once(data_path("ecoregions", "Ecoregions2017.zip"), data_path("ecoregions", "shp"))

# Countries: Natural Earth 1:10m admin 0
download_once(
  "https://naciscdn.org/naturalearth/10m/cultural/ne_10m_admin_0_countries.zip",
  data_path("countries", "ne_10m_admin_0_countries.zip")
)
unzip_once(data_path("countries", "ne_10m_admin_0_countries.zip"), data_path("countries", "shp"))

# Protected areas: current WDPA + WD-OECM release. The link redirects to that
# month's file (e.g. WDPA_WDOECM_Nov2026_Public.zip). We record the download
# date, because the release used cannot be recovered later.
wdpa_zip <- data_path("wdpa", "WDPA_WDOECM_current_Public.zip")
if (!file.exists(wdpa_zip)) {
  download_once("https://wcmc.io/wdpa_current_release", wdpa_zip)
  writeLines(
    c(str_glue("downloaded: {Sys.Date()}"), "source: https://wcmc.io/wdpa_current_release"),
    data_path("wdpa", "RELEASE.txt")
  )
}
unzip_once(wdpa_zip, data_path("wdpa", "unz"))

# Shapefile releases contain further zips; expand those too.
list.files(data_path("wdpa", "unz"), "\\.zip$", full.names = TRUE, recursive = TRUE) %>%
  walk(\(z) unzip_once(z, str_remove(z, "\\.zip$")))

# Land cover: ESA WorldCover 2021 v200. Only the tile index is downloaded
# here; the 10 m tiles are fetched one at a time in step 3.
download_once(
  "https://esa-worldcover.s3.eu-central-1.amazonaws.com/esa_worldcover_grid.geojson",
  data_path("worldcover", "esa_worldcover_grid.geojson")
)


# =============================================================================
# 1. Template grid and layer alignment
# =============================================================================
# Every raster is cropped and resampled onto this one grid, so that cell
# number N means the same place in every layer.

template <- rast(
  xmin = -180, xmax = 180,
  ymin = cfg$ymin, ymax = cfg$ymax,
  resolution = 1 / 120,  # 30 arc-seconds, about 1 km
  crs = "EPSG:4326"
)

# Put raster `r` onto the template grid.
align_to_template <- function(r, method = "bilinear") {
  r <- crop(r, template, snap = "near")
  if (isTRUE(compareGeom(r, template, stopOnError = FALSE))) {
    return(r)                                     # already on the grid
  }
  if (!same.crs(r, template)) {
    return(project(r, template, method = method)) # different projection
  }
  resample(r, template, method = method)          # same projection, different cells
}

# Climate: the 19 CHELSA bioclim files (bio_files, step 0), ordered bio1 ... bio19.
# CHELSA stores values as scaled integers; the PCA scales every variable, so
# the units do not matter. Its grid is offset from the template by half an
# arc-second, so it is resampled.
clim <- cached_rast(out_path("clim.tif"), align_to_template(rast(bio_files)))
names(clim) <- str_glue("bio{1:19}")

# Topography
topo <- cached_rast(out_path("topo.tif"), align_to_template(rast(topo_files)))
names(topo) <- topo_vars

# The environmental variables used for matching: 19 climate + 4 topography
env <- c(clim, topo)

# Human modification: 300 m -> 1 km by averaging, then check values are 0-1
ghm <- cached_rast(
  out_path("ghm.tif"),
  align_to_template(rast(data_path("ghm", ghm_file_name)), method = "average")
)
# writeRaster() stores the min / max in the file, so this is instant. (A
# random spatSample() of the global raster took ~4 minutes on every run.)
if (!hasMinMax(ghm)) setMinMax(ghm)
ghm_range <- minmax(ghm)[, 1]
if (ghm_range[1] < 0 || ghm_range[2] > 1) {
  stop("gHM values outside 0-1; check the scaling of ", ghm_file_name)
}

# Ecoregions -> raster of ECO_ID, plus a lookup table of names
eco_polys <- read_first_shapefile(data_path("ecoregions", "shp"))

eco_lookup <- as.data.frame(eco_polys) %>%
  as_tibble() %>%
  select(eco = ECO_ID, ECO_NAME, BIOME_NUM, BIOME_NAME, REALM) %>%
  distinct(eco, .keep_all = TRUE)
saveRDS(eco_lookup, out_path("eco_lookup.rds"))

eco <- cached_rast(
  out_path("eco.tif"),
  rasterize(eco_polys, template, field = "ECO_ID"),
  datatype = "INT4S"
)

# Countries -> raster of a country id (cid, the row number), plus a lookup
# table. We use ADM0_A3 rather than ISO_A3, which is "-99" for France,
# Norway and others.
cty_polys <- read_first_shapefile(data_path("countries", "shp"))
cty_polys$cid <- seq_len(nrow(cty_polys))

cty_attrs <- as.data.frame(cty_polys) %>% as_tibble()
cty_lookup <- cty_attrs %>%
  transmute(
    cid,
    ADM0_A3 = .data[[first_present(cty_attrs, "ADM0_A3")]],
    NAME    = .data[[first_present(cty_attrs, c("NAME", "ADMIN"))]]
  )
saveRDS(cty_lookup, out_path("cty_lookup.rds"))

cty <- cached_rast(
  out_path("cty.tif"),
  rasterize(cty_polys, template, field = "cid"),
  datatype = "INT4S"
)


# =============================================================================
# 2. Protected areas
# =============================================================================
# Output: four rasters on the template grid, for two PA sets
#   pa_frac_<set>  share of each cell covered by the union of PAs (0-1)
#   pa_id_<set>    the PA covering the largest share of the cell (ties go to
#                  the smaller PA); NA where no PA
# where <set> is "strict" (OECMs + IUCN Ia-IV) or "all" (every category).
#
# Kept: polygons only, status Designated / Inscribed / Established, not
# marine, not a UNESCO MAB reserve, STATUS_YR <= ref_year (0 = unknown, kept).

pa_layer_names <- c("pa_frac_strict", "pa_id_strict", "pa_frac_all", "pa_id_all")
pa_layer_files <- out_path(str_glue("{pa_layer_names}.tif"))

# 2a. Read the WDPA polygons (geodatabase if present, otherwise shapefiles)
read_wdpa_polygons <- function() {
  gdb <- list.files(data_path("wdpa", "unz"), "\\.gdb$",
                    full.names = TRUE, recursive = TRUE, include.dirs = TRUE)
  if (length(gdb) > 0) {
    polygon_layer <- vector_layers(gdb[1]) %>%
      str_subset(regex("poly", ignore_case = TRUE)) %>%
      first()
    return(vect(gdb[1], layer = polygon_layer))
  }
  shps <- list.files(data_path("wdpa", "unz"), "polygons\\.shp$", full.names = TRUE, recursive = TRUE)
  if (length(shps) == 0) {
    stop("No WDPA .gdb or *polygons.shp found under ", data_path("wdpa", "unz"),
         ". Check that the WDPA zip extracted fully.")
  }
  shps %>%
    map(vect) %>%
    reduce(rbind)
}

# 2b. Filter the PAs, save a lookup table, and return the kept polygons with
# only the three attributes needed for rasterizing: pid, strict, area_km2.
filter_protected_areas <- function(pa_polys) {
  attrs <- as.data.frame(pa_polys) %>% as_tibble()
  col <- \(candidates) attrs[[first_present(attrs, candidates)]]

  # Marine flag: MARINE ("0" terrestrial, "1" coastal, "2" marine) in older
  # schemas, REALM in newer ones.
  is_marine <- if ("MARINE" %in% names(attrs)) {
    as.character(attrs$MARINE) == "2"
  } else {
    str_detect(coalesce(col("REALM"), ""), regex("^marine$", ignore_case = TRUE))
  }

  # OECM flag: PA_DEF ("1" PA, "0" OECM) in older schemas, SITE_TYPE in newer ones.
  is_oecm <- if ("PA_DEF" %in% names(attrs)) {
    as.character(attrs$PA_DEF) == "0"
  } else {
    str_detect(coalesce(col("SITE_TYPE"), ""), regex("OECM", ignore_case = TRUE))
  }

  # One row per polygon, with standardised column names.
  # `row` remembers each polygon's position in pa_polys.
  pa_table <- tibble(
    row       = seq_len(nrow(attrs)),
    WDPA_PID  = col(c("WDPA_PID", "SITE_PID")),
    NAME      = col(c("NAME", "NAME_ENG")),
    ISO3      = col(c("ISO3", "PARENT_ISO3", "PARENT_ISO")),
    STATUS    = col("STATUS"),
    STATUS_YR = suppressWarnings(as.integer(col("STATUS_YR"))),
    DESIG     = col(c("DESIG_ENG", "DESIG")),
    IUCN_CAT  = col("IUCN_CAT"),
    area_km2  = col(c("GIS_AREA", "REP_AREA")),
    marine    = coalesce(is_marine, FALSE),
    OECM      = coalesce(is_oecm, FALSE)
  )

  kept <- pa_table %>%
    filter(
      STATUS %in% c("Designated", "Inscribed", "Established"),
      !str_detect(coalesce(DESIG, ""), regex("Biosphere", ignore_case = TRUE)),
      !marine,
      !is.na(STATUS_YR),
      STATUS_YR <= cfg$ref_year
    ) %>%
    mutate(
      pid    = row_number(),   # our own compact id for each kept PA
      strict = OECM | IUCN_CAT %in% cfg$iucn_strict
    )

  kept %>%
    select(pid, WDPA_PID, NAME, ISO3, IUCN_CAT, OECM, STATUS_YR, strict, area_km2) %>%
    saveRDS(out_path("pa_lookup.rds"))

  kept_polys <- pa_polys[kept$row, ]
  kept_polys$pid      <- kept$pid
  kept_polys$strict   <- kept$strict
  kept_polys$area_km2 <- kept$area_km2
  kept_polys <- kept_polys[, c("pid", "strict", "area_km2")]
  rm(pa_polys, attrs)
  gc()

  # Repair geometries in chunks: makeValid() on all polygons at once can run
  # out of memory (std::bad_alloc).
  chunk <- ceiling(seq_len(nrow(kept_polys)) / 10000)
  split(seq_len(nrow(kept_polys)), chunk) %>%
    map(\(rows) makeValid(kept_polys[rows, ])) %>%
    vect()
}

# 2c. For one tile and one set of PAs, make the two layers (fraction, id).
#   polys     the PA polygons in this set that touch the tile
#   coverage  one row per (cell, PA) with the fraction of the cell it covers
pa_layers_for_tile <- function(polys, coverage, tile_grid, tile_name) {
  frac <- rast(tile_grid, vals = 0)
  id   <- rast(tile_grid, vals = NA_real_)
  if (nrow(polys) == 0) {
    return(c(frac, id))
  }

  # Fraction: dissolve overlapping PAs into one shape first, so an area
  # covered by two PAs is not counted twice.
  dissolved <- tryCatch(terra::aggregate(polys), error = function(e) NULL)
  if (!is.null(dissolved)) {
    frac <- rasterize(dissolved, tile_grid, cover = TRUE, background = 0)
  } else {
    # Dissolve failed: add up the per-PA fractions and cap at 1. This
    # overstates coverage where PAs overlap, so warn.
    warning("PA dissolve failed in tile ", tile_name, "; using capped sum")
    capped <- coverage %>% summarise(fraction = min(1, sum(fraction)), .by = cell)
    frac[capped$cell] <- capped$fraction
  }

  # Id: for each cell, the PA with the largest fraction (ties: smaller PA)
  largest <- coverage %>%
    arrange(cell, desc(fraction), area_km2) %>%
    distinct(cell, .keep_all = TRUE)
  id[largest$cell] <- largest$pid

  c(frac, id)
}

# Marker file for a tile with no PAs (pa_x_y.tif -> pa_x_y.none). The mosaic
# lists only .tif files, so markers are ignored there.
no_pa_marker <- function(file) str_replace(file, "\\.tif$", ".none")

# 2d. Rasterize one tile (x0, y0 = lower-left corner) and write it to `file`.
rasterize_pa_tile <- function(x0, y0, file, pa_polys) {
  tile_ext <- terra::intersect(ext(x0, x0 + cfg$pa_tile, y0, y0 + cfg$pa_tile), ext(template))
  if (is.null(tile_ext)) return(invisible())

  tile_polys <- crop(pa_polys, tile_ext)
  if (nrow(tile_polys) == 0) {
    # No PAs here: leave an empty marker so a restart does not redo this
    # tile (the crop above takes ~15 s per tile).
    file.create(no_pa_marker(file))
    return(invisible())
  }

  tile_grid <- init(crop(template, tile_ext), 1)

  # Which cells each PA covers, and how much of each cell.
  # extract() returns one row per (polygon, cell); ID is the polygon's row.
  coverage <- terra::extract(tile_grid, tile_polys, exact = TRUE, cells = TRUE) %>%
    as_tibble() %>%
    transmute(
      cell,
      fraction,
      pid      = tile_polys$pid[ID],
      strict   = tile_polys$strict[ID],
      area_km2 = tile_polys$area_km2[ID]
    ) %>%
    # A polygon that covers no cell (e.g. a sliver left on the tile edge by
    # crop()) gets one row with cell = NA. Drop it.
    filter(!is.na(cell))

  strict_layers <- pa_layers_for_tile(
    tile_polys[tile_polys$strict, ], filter(coverage, strict), tile_grid, basename(file)
  )
  all_layers <- pa_layers_for_tile(tile_polys, coverage, tile_grid, basename(file))

  out <- c(strict_layers, all_layers)
  names(out) <- pa_layer_names
  writeRaster(out, file, datatype = "FLT4S", overwrite = TRUE)
}

# 2e. Run it: filter, rasterize tile by tile, then join the tiles into global layers
if (!all(file.exists(pa_layer_files))) {
  # Reading, filtering and repairing the WDPA takes ~6 minutes, so the result
  # is saved and reused if step 2 is restarted. Written under a temporary
  # name first, so an interrupted write is not mistaken for a finished one.
  pa_polys_file <- out_path("pa_polys.gpkg")
  if (!file.exists(pa_polys_file)) {
    pa_polys_tmp <- out_path("pa_polys_tmp.gpkg")
    read_wdpa_polygons() %>%
      filter_protected_areas() %>%
      writeVector(pa_polys_tmp, overwrite = TRUE)
    file.rename(pa_polys_tmp, pa_polys_file)
  }
  pa_polys <- vect(pa_polys_file)

  tile_dir <- out_path("pa_tiles")
  dir.create(tile_dir, showWarnings = FALSE)

  # One row per tile still to do
  expand_grid(
    x0 = seq(-180, 180 - cfg$pa_tile, by = cfg$pa_tile),
    y0 = seq(floor(cfg$ymin / cfg$pa_tile) * cfg$pa_tile, cfg$ymax - 1e-9, by = cfg$pa_tile)
  ) %>%
    mutate(file = file.path(tile_dir, str_glue("pa_{x0}_{y0}.tif"))) %>%
    filter(!file.exists(file), !file.exists(no_pa_marker(file))) %>%
    pwalk(rasterize_pa_tile, pa_polys = pa_polys)

  # Join the tiles and extend them to the full template
  pa_mosaic <- list.files(tile_dir, "\\.tif$", full.names = TRUE) %>%
    vrt() %>%
    extend(template) %>%
    crop(template)
  names(pa_mosaic) <- pa_layer_names

  # Cells outside every tile have no PA: fraction 0 (id stays NA)
  walk2(pa_layer_names, pa_layer_files, \(layer_name, file) {
    layer <- pa_mosaic[[layer_name]]
    if (str_starts(layer_name, "pa_frac")) {
      layer <- ifel(is.na(layer), 0, layer)
    }
    writeRaster(layer, file, datatype = "FLT4S", overwrite = TRUE)
  })
}

pa <- rast(pa_layer_files)
names(pa) <- pa_layer_names


# =============================================================================
# 3. WorldCover class fractions at 1 km
# =============================================================================
# WorldCover tiles are 3 x 3 degrees of 10 m pixels (36000 x 36000). Each
# 100 x 100 block of 10 m pixels is exactly one 1 km cell of the template. For
# each block, we count how many valid pixels are in each land-cover class and
# divide by the number of valid pixels.

wc_classes <- c(
  tree = 10, shrub = 20, grass = 30, crop = 40, built = 50, sparse = 60,
  ice = 70, water = 80, herb_wet = 90, mangrove = 95, moss = 100
)

# Aggregate one 10 m tile (`src`) to 1 km class fractions and write to `dst`.
#
# A tile is too large to read at once, so it is read in strips of 100 rows:
# one strip = one row of 1 km cells. For each strip we count pixels by
# (1 km block column, class). Doing this with tabulate() on a single integer
# "bin number" per pixel is much faster than dplyr::count() on billions of
# pixels, which matters here because there are ~2600 tiles.
worldcover_tile_fractions <- function(src, dst) {
  lc <- rast(src)
  stopifnot(nrow(lc) %% 100 == 0, ncol(lc) %% 100 == 0)

  n_class      <- length(wc_classes)
  n_block_rows <- nrow(lc) / 100
  n_block_cols <- ncol(lc) / 100

  # readValues() returns a strip row by row. This gives, for every pixel in
  # the strip, the (0-based) 1 km block column it falls in.
  block_col <- rep((seq_len(ncol(lc)) - 1L) %/% 100L, times = 100L)

  # Result: rows x columns x classes
  fractions <- array(NA_real_, dim = c(n_block_rows, n_block_cols, n_class))

  readStart(lc)
  on.exit(readStop(lc))
  for (strip in seq_len(n_block_rows)) {
    codes <- readValues(lc, row = (strip - 1) * 100 + 1, nrows = 100)

    # Class position 1..11; NA for no data (0) or unknown codes.
    class_pos <- match(codes, wc_classes)

    # Each (block column, class) pair gets its own bin number. tabulate()
    # counts pixels per bin and ignores NA. Reshaped, rows are classes and
    # columns are block columns.
    counts <- tabulate(block_col * n_class + class_pos, nbins = n_block_cols * n_class) %>%
      matrix(nrow = n_class)

    n_valid <- colSums(counts)
    fractions[strip, , ] <- t(counts) / if_else(n_valid > 0, n_valid, NA_real_)
  }

  out <- rast(fractions, extent = ext(lc), crs = crs(lc))
  names(out) <- names(wc_classes)
  writeRaster(out, dst, datatype = "FLT4S", overwrite = TRUE)
}

# Where a 10 m tile is downloaded from, and where it is saved
wc_tile_file <- function(tile) str_glue("ESA_WorldCover_10m_2021_v200_{tile}_Map.tif")
wc_tile_url  <- function(tile) str_glue("https://esa-worldcover.s3.eu-central-1.amazonaws.com/v200/2021/map/{wc_tile_file(tile)}")
wc_tile_src  <- function(tile) data_path("worldcover", "tiles", wc_tile_file(tile))

# Download several tiles at once. The bucket gives each connection only about
# 200 KB/s, but parallel connections each get that much, so a batch is
# several times faster than one tile at a time. multi_download() opens up to
# 6 connections to one host. A tile that fails here is retried on its own by
# download_once() in process_worldcover_tile().
prefetch_worldcover_tiles <- function(tiles) {
  src  <- wc_tile_src(tiles)
  todo <- !file.exists(src)
  if (!any(todo)) return(invisible())
  dir.create(dirname(src[1]), showWarnings = FALSE, recursive = TRUE)

  result <- tryCatch(
    curl::multi_download(wc_tile_url(tiles[todo]), str_glue("{src[todo]}.part"),
                         resume = TRUE, progress = interactive()),
    error = function(e) NULL
  )
  if (is.null(result)) return(invisible())
  # Rows of `result` are in the order of the URLs given.
  # 200 = full download, 206 = resumed, 416 = .part was already complete
  ok <- result$success %in% TRUE & result$status_code %in% c(200, 206, 416)
  file.rename(result$destfile[ok], src[todo][ok])
  # A missing tile (403 / 404) leaves an error page in .part: delete it
  unlink(result$destfile[result$status_code %in% c(403, 404)])
  invisible()
}

# Download one tile (unless prefetched), aggregate it, then delete the 10 m file.
process_worldcover_tile <- function(tile, dst) {
  src <- wc_tile_src(tile)

  if (!download_once(wc_tile_url(tile), src, required = FALSE)) {
    warning("Missing WorldCover tile ", tile)
    return(invisible())
  }
  worldcover_tile_fractions(src, dst)
  if (!cfg$keep_wc_tiles) unlink(src)
}

wc_frac_dir <- out_path("wc_frac")
dir.create(wc_frac_dir, showWarnings = FALSE)

# Tile names look like "N03E006": the latitude of the lower-left corner is
# the 2nd-3rd characters, negative for "S". Keep tiles that overlap our band.
vect(data_path("worldcover", "esa_worldcover_grid.geojson")) %>%
  as.data.frame() %>%
  as_tibble() %>%
  transmute(
    tile = ll_tile,
    lat  = as.integer(str_sub(tile, 2, 3)) * if_else(str_sub(tile, 1, 1) == "S", -1, 1),
    dst  = file.path(wc_frac_dir, str_glue("wc_frac_{tile}.tif"))
  ) %>%
  filter(lat + 3 > cfg$ymin, lat < cfg$ymax, !file.exists(dst)) %>%
  select(tile, dst) %>%
  split(ceiling(seq_len(nrow(.)) / cfg$wc_batch)) %>%
  walk(\(batch) {
    prefetch_worldcover_tiles(batch$tile)
    pwalk(batch, process_worldcover_tile)
  })

# Join the 1 km tiles into one global 11-layer raster
wc <- list.files(wc_frac_dir, "\\.tif$", full.names = TRUE) %>%
  vrt() %>%
  extend(template) %>%
  crop(template)
names(wc) <- names(wc_classes)


# =============================================================================
# 4. Natural fraction, modal natural class, excluded cells
# =============================================================================

# Collapse the 9 natural WorldCover classes into 5, in the order of `nat_classes`.
nat <- cached_rast(
  out_path("nat.tif"),
  c(
    wc$herb_wet + wc$mangrove, # wet:    herbaceous wetland + mangroves
    wc$tree,                   # tree
    wc$shrub,                  # shrub
    wc$grass,                  # grass
    wc$sparse + wc$moss        # sparse: bare / sparse vegetation + moss and lichen
  )
)
names(nat) <- nat_classes

# Total natural share of each cell (0-1)
nat_frac <- cached_rast(out_path("nat_frac.tif"), sum(nat))

# Which collapsed class has the largest share (1 = wet ... 5 = sparse).
# which.max() keeps the first layer on a tie, so the order of nat_classes
# is the tie-break order.
nat_class_id <- cached_rast(out_path("nat_class_id.tif"), which.max(nat), datatype = "INT1U")

# Cells mostly water or ice are excluded from everything
excluded <- cached_rast(
  out_path("excluded.tif"),
  (wc$water + wc$ice) > 0.5,
  datatype = "INT1U"
)


# =============================================================================
# 5. Environmental space: PCA and whitening
# =============================================================================
# A PCA on the 23 environmental variables (scaled) removes their correlation.
# We keep enough components for pc_var of the variance, then divide each by
# its standard deviation ("whitening"). Euclidean distance on these whitened
# components is then a Mahalanobis distance, measured in SD units.
#
# The PCA is fitted on a sample of land cells. The sample points are evenly
# spaced in km, not in degrees, so that every point stands for the same land
# area. (A regular grid in degrees puts about 3x too many points at 70-80 N,
# because cells shrink towards the poles.)

# Regular grid of points, `spacing_km` apart, covering the template's band.
# The grid is laid out in Equal Earth (an equal-area projection), then
# converted back to longitude / latitude.
equal_area_points <- function(spacing_km) {
  band_ea <- as.polygons(ext(template), crs = crs(template)) %>%
    densify(50000) %>%            # extra vertices so the edges stay curved when projected
    project("EPSG:8857")          # Equal Earth

  rast(band_ea, resolution = spacing_km * 1000) %>%
    rasterize(band_ea, .) %>%     # 1 inside the band, NA outside. Grid corners
                                  # outside the band would otherwise wrap around
                                  # to wrong places when projected back.
    crds() %>%                    # x / y of the cells inside the band
    vect(crs = "EPSG:8857") %>%
    project(crs(template))
}

pca_file <- out_path("pca.rds")
if (!file.exists(pca_file)) {
  # One row per sample point, one column per environmental variable.
  # Points in the ocean have no data and are dropped.
  env_sample <- terra::extract(env, equal_area_points(cfg$pca_spacing_km), ID = FALSE) %>%
    as_tibble() %>%
    drop_na()
  message(str_glue("PCA fitted on {nrow(env_sample)} land points"))

  pca <- prcomp(env_sample, center = TRUE, scale. = TRUE)
  var_explained <- cumsum(pca$sdev^2) / sum(pca$sdev^2)
  n_pc <- which(var_explained >= cfg$pc_var)[1]
  saveRDS(list(pca = pca, n_pc = n_pc, n_sample = nrow(env_sample)), pca_file)
}
pca_fit <- readRDS(pca_file)
pc_cols <- str_glue("PC{seq_len(pca_fit$n_pc)}")

pcs <- cached_rast(
  out_path("pcs.tif"),
  predict(env, pca_fit$pca, index = seq_len(pca_fit$n_pc)) / pca_fit$pca$sdev[seq_len(pca_fit$n_pc)]
)
names(pcs) <- pc_cols


# =============================================================================
# 6. Independent protected patches of the baseline pool
# =============================================================================
# Patches = groups of touching (8-neighbour) pool cells. They are used only to
# count "independent" references per stratum, and always use the baseline
# settings, whatever run is being made.

patch <- cached_rast(
  out_path("pool_patch.tif"),
  {
    baseline_pool <- (pa$pa_frac_strict >= cfg$pa_cover) &
      (nat_frac >= cfg$nat_min) &
      (ghm <= cfg$ghm_max) &
      (excluded == 0)
    patches(baseline_pool, directions = 8, zeroAsNA = TRUE)
  },
  datatype = "INT4S"
)


# =============================================================================
# 7. RASTERS -> TABLE: one row per land cell, saved by ecoregion
# =============================================================================
# The raw layers are kept (not thresholds), so the thresholds and the PA set
# can be changed later in matching without redoing this step.
#
# Columns of the cell table:
#   cell            cell number on the template grid
#   eco, cty        ecoregion id and country id
#   nat_class_id    modal natural class, 1-5 (see nat_classes)
#   nat_frac        natural share of the cell
#   ghm             human modification (0-1)
#   pa_frac_strict, pa_id_strict, pa_frac_all, pa_id_all   see step 2
#   patch           baseline-pool patch id (NA if not in the baseline pool)
#   area            cell area, km2
#   PC1, PC2, ...   whitened principal components (environment)
#   sphere_x, sphere_y, sphere_z   position on a unit sphere, for fast
#                   geographic distances
#
# Dropped: cells with no ecoregion, ECO_ID 0 ("Rock and Ice"; check this in
# the ecoregion table), no environment data, no land cover, or excluded.

cells_dir <- out_path("cells")

# All layers stacked; each layer becomes one column.
cell_layers <- c(
  eco, cty, nat_class_id, nat_frac, excluded, ghm, pa, patch,
  cellSize(template, unit = "km"), pcs
)
names(cell_layers) <- c(
  "eco", "cty", "nat_class_id", "nat_frac", "excluded", "ghm", pa_layer_names,
  "patch", "area", pc_cols
)

# Convert rows of `r` to sphere coordinates for cells `cell`
add_sphere_coords <- function(df, r) {
  df %>%
    mutate(
      lon = xFromCell(r, cell) * pi / 180,
      lat = yFromCell(r, cell) * pi / 180,
      sphere_x = cos(lat) * cos(lon),
      sphere_y = cos(lat) * sin(lon),
      sphere_z = sin(lat)
    ) %>%
    select(-lon, -lat)
}

# Read `n_rows` raster rows starting at `first_row`, tidy them and append to
# the parquet dataset. `block` only makes the file names unique.
tabulate_row_block <- function(first_row, n_rows, block) {
  cells <- readValues(cell_layers, row = first_row, nrows = n_rows, dataframe = TRUE) %>%
    as_tibble() %>%
    mutate(cell = (first_row - 1) * ncol(cell_layers) + row_number()) %>%
    filter(!is.na(eco), eco > 0, !is.na(PC1), !is.na(nat_frac), excluded == 0) %>%
    mutate(
      pa_frac_strict = replace_na(pa_frac_strict, 0),
      pa_frac_all    = replace_na(pa_frac_all, 0),
      nat_class_id   = as.integer(nat_class_id)
    ) %>%
    add_sphere_coords(cell_layers) %>%
    select(-excluded)

  if (nrow(cells) == 0) return(invisible())

  write_dataset(
    cells,
    cells_dir,
    format = "parquet",
    partitioning = "eco",                     # one folder per ecoregion
    # {{i}} is a literal {i} that arrow fills in with a file counter
    basename_template = str_glue("block{block}-{{i}}.parquet"),
    existing_data_behavior = "overwrite"
  )
}

if (!file.exists(file.path(cells_dir, "DONE"))) {
  unlink(cells_dir, recursive = TRUE)  # remove any half-written result

  row_blocks <- tibble(first_row = seq(1, nrow(cell_layers), by = 200)) %>%
    mutate(
      n_rows = pmin(200, nrow(cell_layers) - first_row + 1),
      block  = row_number()
    )

  readStart(cell_layers)
  pwalk(row_blocks, tabulate_row_block)
  readStop(cell_layers)

  file.create(file.path(cells_dir, "DONE"))
}

# Every ecoregion in the table, in a fixed order
ecos <- open_dataset(cells_dir) %>%
  distinct(eco) %>%
  collect() %>%
  arrange(eco) %>%
  pull(eco)

# Read the cells of one ecoregion into memory as a tibble
read_eco_cells <- function(e) {
  open_dataset(cells_dir) %>%
    filter(eco == !!e) %>%
    collect()
}


# =============================================================================
# 8. Distance from each cell to the nearest protected cell
# =============================================================================
# Used only for reporting how much matched area lies close to a PA. Uses the
# baseline PA set. One kd-tree is built over all protected cells, and then
# queried one ecoregion at a time (nabor keeps the tree between queries).
#
# Output per ecoregion: columns cell, dist_pa_km

dist_dir <- out_path("dist_pa")

run_once(dist_dir, function() {
  dir.create(dist_dir, showWarnings = FALSE)

  protected_xyz <- open_dataset(cells_dir) %>%
    filter(pa_frac_strict >= !!cfg$pa_cover) %>%
    select(sphere_x, sphere_y, sphere_z) %>%
    collect() %>%
    as.matrix()
  tree <- nabor::WKNNF(protected_xyz)
  rm(protected_xyz)
  gc()

  walk(ecos, \(e) {
    cells <- read_eco_cells(e) %>% select(cell, sphere_x, sphere_y, sphere_z)
    nearest <- tree$query(
      cells %>% select(-cell) %>% as.matrix(),
      k = 1, eps = 0, radius = 0
    )
    tibble(cell = cells$cell, dist_pa_km = chord_to_km(nearest$nn.dists[, 1])) %>%
      write_parquet(file.path(dist_dir, str_glue("eco_{e}.parquet")))
  })
})


# =============================================================================
# 9. Matching
# =============================================================================

# Add the run-specific flags to a table of cells. These depend on `cfg`, so
# they are computed at matching time rather than stored in step 7.
#   pa_frac, pa_id  from the PA set chosen in cfg$pa_set
#   group           "natural" or "modified"
#   nat_class       modal natural class name, or "modified"
#   in_pool         a candidate reference
#   is_focal        needs a reference (= unprotected)
classify_cells <- function(cells, cfg) {
  cells %>%
    mutate(
      pa_frac      = .data[[str_glue("pa_frac_{cfg$pa_set}")]],
      pa_id        = .data[[str_glue("pa_id_{cfg$pa_set}")]],
      is_natural   = nat_frac >= cfg$nat_min,
      group        = if_else(is_natural, "natural", "modified"),
      nat_class    = if_else(is_natural, nat_classes[nat_class_id], "modified"),
      is_protected = pa_frac >= cfg$pa_cover,
      ghm_ok       = if (is.finite(cfg$ghm_max)) !is.na(ghm) & ghm <= cfg$ghm_max else TRUE,
      # Pool cells also need a PA id, so reliance can be credited to a PA
      in_pool      = is_protected & is_natural & ghm_ok & !is.na(pa_id),
      is_focal     = !is_protected
    )
}

# The whitened PCs of a table of cells, as a matrix (what nn2() needs)
env_matrix <- function(cells) {
  cells %>% select(all_of(pc_cols)) %>% as.matrix()
}


## 9a. Caliper calibration ------------------------------------------------------
# For a sample of pool cells, find the environmental distance to the nearest
# pool cell in the same ecoregion that lies in a DIFFERENT PA. (Cells in the
# same PA are near-identical neighbours and would shrink the caliper to
# almost zero.) The caliper is the cal_q quantile of these distances, and
# one value is used everywhere.

# Calibration distances for one ecoregion. `sample_frac` is the share of
# pool cells to sample, so that the global sample is about cfg$cal_n cells.
# Returns one row per sampled cell: eco, pa, env_d (NA if no other PA exists).
calibration_distances <- function(e, sample_frac, cfg) {
  pool <- read_eco_cells(e) %>%
    classify_cells(cfg) %>%
    filter(in_pool)
  if (nrow(pool) < 2) return(NULL)

  n_sample <- rbinom(1, nrow(pool), sample_frac)
  if (n_sample == 0) return(NULL)

  sampled <- tibble(
    sample_id = seq_len(n_sample),
    pool_row  = sample(nrow(pool), n_sample),  # which pool cells were sampled
    pa        = pool$pa_id[pool_row]
  )
  pool_env <- env_matrix(pool)

  # Search the cal_k nearest pool cells of each sampled cell.
  k <- min(cfg$cal_k, nrow(pool))
  nn <- nn2(pool_env, pool_env[sampled$pool_row, , drop = FALSE], k = k)

  # nn2() returns two matrices (n_sample rows x k columns, nearest first).
  # Turn them into a long table: one row per (sampled cell, neighbour).
  # as.vector() reads a matrix column by column, hence `times` and `each`.
  neighbours <- tibble(
    sample_id = rep(sampled$sample_id, times = k),
    rank      = rep(seq_len(k), each = n_sample),
    nb_pa     = pool$pa_id[as.vector(nn$nn.idx)],
    env_d     = as.vector(nn$nn.dists)
  ) %>%
    left_join(select(sampled, sample_id, pa), by = "sample_id")

  # Nearest neighbour that is in a different PA
  nearest_other_pa <- neighbours %>%
    filter(nb_pa != pa) %>%
    arrange(sample_id, rank) %>%
    distinct(sample_id, .keep_all = TRUE) %>%
    select(sample_id, env_d)

  sampled <- sampled %>% left_join(nearest_other_pa, by = "sample_id")

  # In a large PA, all cal_k neighbours can be inside that same PA. For those
  # cells, search the pool outside their PA directly, so their (larger)
  # distances are not lost. If the ecoregion has only one PA, there is
  # nothing to compare against and env_d stays NA.
  distance_outside_pa <- function(pool_rows, own_pa) {
    others <- pool$pa_id != own_pa
    if (!any(others)) return(rep(NA_real_, length(pool_rows)))
    nn2(pool_env[others, , drop = FALSE], pool_env[pool_rows, , drop = FALSE], k = 1)$nn.dists[, 1]
  }

  needs_fallback <- sampled %>% filter(is.na(env_d))
  if (nrow(needs_fallback) > 0) {
    fallback <- needs_fallback %>%
      mutate(env_d = distance_outside_pa(pool_row, first(pa)), .by = pa)
    sampled <- sampled %>%
      filter(!is.na(env_d)) %>%
      bind_rows(fallback)
  }

  sampled %>% transmute(eco = e, pa, env_d)
}

cal_file <- out_path("caliper_calibration.rds")
if (!file.exists(cal_file)) {
  n_pool <- open_dataset(cells_dir) %>%
    filter(
      pa_frac_strict >= !!cfg$pa_cover,
      nat_frac >= !!cfg$nat_min,
      !is.na(ghm),
      ghm <= !!cfg$ghm_max,
      !is.na(pa_id_strict)
    ) %>%
    count() %>%
    collect() %>%
    pull(n)

  set.seed(2)
  ecos %>%
    map(\(e) calibration_distances(e, min(1, cfg$cal_n / n_pool), cfg)) %>%
    list_rbind() %>%
    saveRDS(cal_file)
}
calibration <- readRDS(cal_file)

caliper_at <- function(q) unname(quantile(calibration$env_d, q, na.rm = TRUE))
cfg$caliper <- caliper_at(cfg$cal_q)

message(str_glue(
  "Caliper = {round(cfg$caliper, 3)} SD (q = {cfg$cal_q}); ",
  "{sum(is.na(calibration$env_d))} of {nrow(calibration)} sampled cells ",
  "had no other PA in their ecoregion"
))


## 9b. Matching within one stratum ----------------------------------------------
# For each focal cell: count the pool cells within the caliper (environmental
# distance), up to k_max. No single "best" reference is chosen: the search
# only looks at the k_max environmentally closest, so any rule for picking
# one (e.g. the geographically closest) would depend on k_max. The counts do
# not: below k_max they are exact, and at k_max they mean "k_max or more".
#
# Returns a list of two tibbles:
#   matches   one row per focal cell (columns listed in `no_match` below)
#   pa_tally  one row per PA that is a sole supplier: sole_area (see step 10)

# Count references for one chunk of focal cells against the stratum's pool.
match_chunk <- function(focal, pool, pool_env, k, cfg) {
  nn <- nn2(pool_env, env_matrix(focal), k = k, searchtype = "radius", radius = cfg$caliper)

  # Long table of candidates: one row per (focal cell, pool cell within the
  # caliper). nn2() fills unused slots with index 0, which we drop.
  candidates <- tibble(
    focal_row = rep(seq_len(nrow(focal)), times = k),
    pool_row  = as.vector(nn$nn.idx)
  ) %>%
    filter(pool_row > 0) %>%
    mutate(ref_pa = pool$pa_id[pool_row])

  # TRUE if every pool cell was searched, i.e. the cap k is the whole pool
  list_is_complete <- k == nrow(pool)

  # How many candidates. n_cand stops at k: if it reaches k (and k is not the
  # whole pool), there may be more references within the caliper, so the
  # count is "k or more".
  per_focal <- candidates %>%
    summarise(n_cand = n(), .by = focal_row) %>%
    mutate(n_cand_capped = n_cand == k & !list_is_complete)

  matches <- focal %>%
    select(cell, eco, cty, group, nat_class, area) %>%
    mutate(focal_row = row_number()) %>%
    left_join(per_focal, by = "focal_row") %>%
    mutate(
      n_cand        = coalesce(n_cand, 0L),
      n_cand_capped = coalesce(n_cand_capped, FALSE),
      fail          = if_else(n_cand == 0, "none_in_caliper", NA_character_)
    ) %>%
    select(-focal_row)

  # Sole supplier: a PA is the sole supplier of a focal cell if every
  # reference cell within the caliper lies in that PA. From the candidate
  # list, per focal cell:
  #   list complete (not capped)   -> sole if the list holds one PA
  #   capped, two or more PAs      -> not sole
  #   capped, one PA only          -> unknown: that PA fills all k places, but
  #                                   another PA might come after them. Settled
  #                                   by searching the pool without that PA's
  #                                   cells (other_pa_in_caliper() below).
  # (The number of PAs per focal cell is not reported: like n_cand, it is
  # only known in full where the list is complete.)
  pa_per_focal <- candidates %>%
    distinct(focal_row, ref_pa) %>%
    summarise(n_pa = n(), pa = first(ref_pa), .by = focal_row) %>%
    left_join(per_focal, by = "focal_row")

  sole <- pa_per_focal %>%
    filter(n_pa == 1, !n_cand_capped) %>%
    select(focal_row, pa)

  needs_check <- pa_per_focal %>% filter(n_pa == 1, n_cand_capped)
  if (nrow(needs_check) > 0) {
    focal_env <- env_matrix(focal)
    settled <- needs_check %>%
      mutate(
        has_other = other_pa_in_caliper(focal_env[focal_row, , drop = FALSE], first(pa),
                                        pool, pool_env, cfg),
        .by = pa
      ) %>%
      filter(!has_other) %>%
      select(focal_row, pa)
    sole <- bind_rows(sole, settled)
  }

  # PA importance tally: sole_area = focal area for which this PA is the
  # sole supplier (only PAs with sole_area > 0 appear)
  pa_tally <- sole %>%
    mutate(area = focal$area[focal_row]) %>%
    summarise(sole_area = sum(area), .by = pa)

  list(matches = matches, pa_tally = pa_tally)
}

# For focal cells (rows of `focal_env`) whose k nearest references all lie in
# PA `pa`: is there a pool cell in any OTHER PA within the caliper? One
# nearest-neighbour search (k = 1) against the pool minus that PA's cells.
other_pa_in_caliper <- function(focal_env, pa, pool, pool_env, cfg) {
  is_other <- pool$pa_id != pa
  if (!any(is_other)) return(rep(FALSE, nrow(focal_env)))
  nn <- nn2(pool_env[is_other, , drop = FALSE], focal_env,
            k = 1, searchtype = "radius", radius = cfg$caliper)
  nn$nn.idx[, 1] > 0          # 0 = nothing within the caliper
}

match_stratum <- function(focal, pool, cfg) {
  if (nrow(pool) == 0) {
    no_match <- focal %>%
      select(cell, eco, cty, group, nat_class, area) %>%
      mutate(
        n_cand = 0L, n_cand_capped = FALSE,
        fail = "no_pool_in_stratum"
      )
    return(list(matches = no_match, pa_tally = NULL))
  }

  pool_env <- env_matrix(pool)
  k <- min(cfg$k_max, nrow(pool))

  # Split the focal cells into chunks of chunk_size, match each chunk, and
  # stack the results.
  chunk_results <- focal %>%
    mutate(chunk = (row_number() - 1) %/% cfg$chunk_size) %>%
    split(.$chunk) %>%
    map(\(chunk) match_chunk(chunk, pool, pool_env, k, cfg))

  list(
    matches  = map(chunk_results, "matches") %>% list_rbind(),
    pa_tally = map(chunk_results, "pa_tally") %>%
      list_rbind() %>%
      summarise(across(everything(), sum), .by = pa)
  )
}


## 9c. A matching run over all ecoregions ---------------------------------------
# mode "lfl" (like-for-like): natural focal cells only;
#                             strata = ecoregion x modal natural class
# mode "env" (environment-only): all focal cells; strata = ecoregion
# by_country = TRUE: strata are also split by country, so only domestic
#                    references count (the "_cty" twin of each run)
#
# Output, one parquet file per ecoregion in each folder of out/runs/<run_name>/
#   focal/   one row per focal cell: its reference count n_cand (and why
#            it has none, in `fail`)
#   pa/      sole_area per PA (only PAs that are a sole supplier somewhere).
#            In a "_cty" run this is the domestic sole area.
#   pool/    pool area per PA
#   strata/  counts per stratum (focal and pool cells, PAs, patches)

match_ecoregion <- function(e, cfg, mode, by_country, run_dir) {
  stratum_keys <- c("eco", if (mode == "lfl") "nat_class", if (by_country) "cty")

  cells <- read_eco_cells(e) %>%
    classify_cells(cfg) %>%
    unite("stratum", all_of(stratum_keys), remove = FALSE)

  focal <- cells %>% filter(is_focal, mode == "env" | group == "natural")
  if (by_country) focal <- focal %>% filter(!is.na(cty))
  if (nrow(focal) == 0) return(invisible())

  pool <- cells %>% filter(in_pool)

  # Match each stratum's focal cells against the same stratum's pool
  focal_by_stratum <- split(focal, focal$stratum)
  pool_by_stratum  <- split(pool, pool$stratum)
  results <- imap(focal_by_stratum, \(f, s) {
    match_stratum(f, pool_by_stratum[[s]] %||% slice(pool, 0), cfg)
  })

  out_file <- \(sub) file.path(run_dir, sub, str_glue("eco_{e}.parquet"))

  map(results, "matches") %>%
    list_rbind() %>%
    write_parquet(out_file("focal"))

  pa_tally <- map(results, "pa_tally") %>% list_rbind()
  if (nrow(pa_tally) > 0) {
    pa_tally %>%
      summarise(across(everything(), sum), .by = pa) %>%
      write_parquet(out_file("pa"))
  }

  if (nrow(pool) > 0) {
    pool %>%
      summarise(pool_area = sum(area), .by = pa_id) %>%
      rename(pa = pa_id) %>%
      write_parquet(out_file("pool"))
  }

  # Per-stratum counts, so that a stratum with a handful of reference cells is
  # not read like one with thousands. Patches come from the baseline pool.
  focal_counts <- focal %>%
    summarise(n_focal = n(), focal_area = sum(area), .by = stratum)
  pool_counts <- pool %>%
    summarise(
      n_pool    = n(),
      pool_area = sum(area),
      n_pa      = n_distinct(pa_id),
      n_patch   = n_distinct(patch, na.rm = TRUE),
      .by = stratum
    )
  focal_counts %>%
    left_join(pool_counts, by = "stratum") %>%
    mutate(
      eco = e,
      across(c(n_pool, pool_area, n_pa, n_patch), \(x) coalesce(x, 0))
    ) %>%
    relocate(eco) %>%
    write_parquet(out_file("strata"))
}

run_matching <- function(cfg, mode, by_country, run_name) {
  run_dir <- out_path("runs", run_name)
  run_once(run_dir, function() {
    c("focal", "pa", "pool", "strata") %>%
      walk(\(sub) dir.create(file.path(run_dir, sub), showWarnings = FALSE, recursive = TRUE))
    walk(ecos, \(e) match_ecoregion(e, cfg, mode, by_country, run_dir))
  })
}


# =============================================================================
# 10. Summaries
# =============================================================================
# A run (e.g. "base_lfl") and its country-restricted twin ("base_lfl_cty")
# are read one ecoregion at a time and joined by cell. Each focal cell has
# a reference count from each run: n_cand (references anywhere in the
# ecoregion) and n_cand_domestic (references in its own country). From these:
#   is_matched           at least one reference: enough to compare the cell
#                        against one reference value
#   has_plenty           at least k_max references: enough to compare it
#                        against a distribution of reference values
#   is_domestic          at least one reference in its own country
#   has_domestic_plenty  at least k_max references in its own country
#   is_only_foreign      matched, but not domestically (depends on another
#                        country for its reference)
#
# Each ecoregion gives a set of small tables of summed areas. Those are
# stacked across ecoregions and summed again to give the final tables.

read_run_file <- function(run, sub, e) {
  f <- out_path("runs", run, sub, str_glue("eco_{e}.parquet"))
  if (file.exists(f)) read_parquet(f) else NULL
}

# Stack every parquet file in a run's sub-folder
read_run_folder <- function(run, sub) {
  list.files(out_path("runs", run, sub), "\\.parquet$", full.names = TRUE) %>%
    map(read_parquet) %>%
    list_rbind()
}

summarise_ecoregion <- function(e, main_run, cty_run, cfg) {
  focal <- read_run_file(main_run, "focal", e)
  if (is.null(focal)) return(NULL)

  # Reference counts from the country-restricted run (none if that run has
  # no file for this ecoregion; cells without a country are not in it)
  domestic_counts <- (read_run_file(cty_run, "focal", e) %||% tibble(cell = numeric(), n_cand = integer())) %>%
    select(cell, n_cand_domestic = n_cand)

  dist_to_pa <- read_parquet(file.path(dist_dir, str_glue("eco_{e}.parquet")))

  focal <- focal %>%
    left_join(domestic_counts, by = "cell") %>%
    left_join(dist_to_pa, by = "cell") %>%
    mutate(
      n_cand_domestic     = coalesce(n_cand_domestic, 0L),
      is_matched          = n_cand >= 1,
      has_plenty          = n_cand >= cfg$k_max,
      is_domestic         = n_cand_domestic >= 1,
      has_domestic_plenty = n_cand_domestic >= cfg$k_max,
      is_only_foreign     = is_matched & !is.na(cty) & !is_domestic
    )

  list(
    by_cty = focal %>%
      filter(!is.na(cty)) %>%
      summarise(
        total_area            = sum(area),
        matched_area          = sum(area[is_matched]),
        plenty_area           = sum(area[has_plenty]),
        domestic_area         = sum(area[is_domestic]),
        domestic_plenty_area  = sum(area[has_domestic_plenty]),
        only_foreign_area     = sum(area[is_only_foreign]),
        .by = c(cty, group)
      ),

    by_eco = focal %>%
      summarise(
        total_area   = sum(area),
        matched_area = sum(area[is_matched]),
        plenty_area  = sum(area[has_plenty]),
        .by = c(eco, group)
      ),

    fail = focal %>%
      summarise(area = sum(area), .by = c(group, fail)),

    # Area by reference count: 0, 1-9, 10-49, 50 to k_max - 1, and k_max or more
    n_cand = focal %>%
      mutate(n_cand_bin = case_when(
        n_cand == 0          ~ "0",
        n_cand >= cfg$k_max  ~ paste0(cfg$k_max, "+"),
        n_cand < 10          ~ "1-9",
        n_cand < 50          ~ "10-49",
        .default             = paste0("50-", cfg$k_max - 1)
      )) %>%
      summarise(area = sum(area), .by = c(group, n_cand_bin)),

    # Matched area by distance from the focal cell to the nearest PA
    near_pa = focal %>%
      mutate(dist_pa = as.character(cut(dist_pa_km, c(-Inf, cfg$near_km, Inf)))) %>%
      summarise(
        total_area   = sum(area),
        matched_area = sum(area[is_matched]),
        plenty_area  = sum(area[has_plenty]),
        .by = c(group, dist_pa)
      )
  )
}

summarise_run <- function(main_run, cty_run, cfg) {
  summary_dir <- out_path("summaries", main_run)
  if (file.exists(file.path(summary_dir, "DONE"))) return(invisible(summary_dir))
  dir.create(summary_dir, showWarnings = FALSE, recursive = TRUE)

  per_eco <- ecos %>%
    map(\(e) summarise_ecoregion(e, main_run, cty_run, cfg)) %>%
    compact()

  # Take table `part` from every ecoregion, stack them, and sum by `by`
  combine <- function(part, by) {
    map(per_eco, part) %>%
      list_rbind() %>%
      summarise(across(everything(), sum), .by = all_of(by))
  }

  by_cty <- combine("by_cty", c("cty", "group")) %>%
    mutate(
      prop_matched         = matched_area / total_area,
      prop_plenty          = plenty_area / total_area,
      prop_domestic        = domestic_area / total_area,
      prop_domestic_plenty = domestic_plenty_area / total_area,
      prop_only_foreign    = only_foreign_area / total_area
    ) %>%
    left_join(readRDS(out_path("cty_lookup.rds")), by = c("cty" = "cid"))

  by_eco <- combine("by_eco", c("eco", "group")) %>%
    mutate(
      prop_matched = matched_area / total_area,
      prop_plenty  = plenty_area / total_area
    ) %>%
    left_join(readRDS(out_path("eco_lookup.rds")), by = "eco")

  by_biome <- by_eco %>%
    summarise(
      across(c(total_area, matched_area, plenty_area), sum),
      .by = c(BIOME_NUM, BIOME_NAME, group)
    ) %>%
    mutate(
      prop_matched = matched_area / total_area,
      prop_plenty  = plenty_area / total_area
    )

  # Irreplaceability of each protected area, within its stratum:
  #   sole_area              focal area for which the PA is the sole supplier
  #                          of reference cells (main run: any country)
  #   domestic_sole_area     the same within the focal cell's own country,
  #                          i.e. from the country-restricted run
  #   *_per_pool             each divided by the PA's pool area, so that large
  #                          PAs do not rank highly through size alone
  # Exact, whatever k_max (see match_chunk()). 0 = never the sole supplier.
  sole_by_pa <- function(run) {
    (read_run_folder(run, "pa") %||% tibble(pa = numeric(), sole_area = numeric())) %>%
      summarise(sole_area = sum(sole_area), .by = pa)
  }

  pa_importance <- read_run_folder(main_run, "pool") %>%
    summarise(pool_area = sum(pool_area), .by = pa) %>%
    full_join(sole_by_pa(main_run), by = "pa") %>%
    full_join(sole_by_pa(cty_run) %>% rename(domestic_sole_area = sole_area), by = "pa") %>%
    mutate(
      across(c(sole_area, domestic_sole_area), \(x) coalesce(x, 0)),
      sole_per_pool          = sole_area / pool_area,
      domestic_sole_per_pool = domestic_sole_area / pool_area
    ) %>%
    arrange(desc(sole_area)) %>%
    left_join(readRDS(out_path("pa_lookup.rds")), by = c("pa" = "pid"))

  results <- list(
    by_cty        = by_cty,
    by_eco        = by_eco,
    by_biome      = by_biome,
    fail          = combine("fail", c("group", "fail")),
    n_cand        = combine("n_cand", c("group", "n_cand_bin")),
    near_pa       = combine("near_pa", c("group", "dist_pa")),
    strata        = read_run_folder(main_run, "strata"),
    pa_importance = pa_importance,
    caliper       = cfg$caliper,
    k_max         = cfg$k_max
  )

  # Each table as a CSV; everything (including the two numbers) as one .rds
  results %>%
    keep(is.data.frame) %>%
    iwalk(\(tbl, name) write_csv(tbl, file.path(summary_dir, str_glue("{name}.csv"))))
  saveRDS(results, file.path(summary_dir, "summary.rds"))

  file.create(file.path(summary_dir, "DONE"))
  invisible(summary_dir)
}


## 10b. Maps of each focal cell's reference count ---------------------------------
# One raster per column below, on the template grid, per run:
#   match_n_cand.tif   number of reference cells within the caliper.
#                      Capped at k_max: a value of k_max means "k_max or more".
#                      >= 1: can be compared against one reference value;
#                      k_max: can be compared against a distribution.
#
# NA = not a focal cell (protected, excluded, outside the land mask, or
# modified in an "lfl" run). A focal cell with no reference has n_cand = 0.
#
# The global grid has ~726 million cells, too many to fill in memory at
# once. So the focal cells are first re-sorted by map row (into one parquet
# folder per strip of rows), then the rasters are written strip by strip.

map_layers <- tribble(
  ~column,    ~file,                   ~datatype,
  "n_cand",   "match_n_cand.tif",      "INT2U"
)

map_matches <- function(run, rows_per_strip = 200) {
  map_dir <- out_path("maps", run)
  map_files <- file.path(map_dir, map_layers$file)
  if (all(file.exists(map_files))) return(invisible(map_dir))
  dir.create(map_dir, showWarnings = FALSE, recursive = TRUE)

  n_col <- ncol(template)

  # 1. Re-sort the focal cells by strip of map rows.
  by_strip_dir <- file.path(map_dir, "by_strip")
  unlink(by_strip_dir, recursive = TRUE)
  list.files(out_path("runs", run, "focal"), "\\.parquet$", full.names = TRUE) %>%
    walk(\(f) {
      read_parquet(f, col_select = c(cell, all_of(map_layers$column))) %>%
        mutate(strip = ((cell - 1) %/% n_col) %/% rows_per_strip) %>%
        write_dataset(
          by_strip_dir,
          format = "parquet",
          partitioning = "strip",          # one folder per strip
          basename_template = str_glue("{basename(f)}-{{i}}.parquet"),
          existing_data_behavior = "overwrite"
        )
    })

  # 2. Open one output raster per layer, and write them one strip at a time.
  map_rasts <- map(map_files, \(f) rast(template))
  pwalk(list(map_rasts, map_files, map_layers$datatype), \(r, f, type) {
    writeStart(r, f, datatype = type, overwrite = TRUE)
  })

  write_strip <- function(strip) {
    first_row <- strip * rows_per_strip + 1
    n_rows    <- min(rows_per_strip, nrow(template) - first_row + 1)
    offset    <- (first_row - 1) * n_col      # cells before this strip

    strip_dir <- file.path(by_strip_dir, str_glue("strip={strip}"))
    focal <- if (dir.exists(strip_dir)) open_dataset(strip_dir) %>% collect() else NULL

    # For each layer: start with every cell NA, then fill in the focal cells
    walk2(map_rasts, map_layers$column, \(r, column) {
      values <- rep(NA_real_, n_rows * n_col)
      if (!is.null(focal)) values[focal$cell - offset] <- focal[[column]]
      writeValues(r, values, first_row, n_rows)
    })
  }
  walk(seq(0, (nrow(template) - 1) %/% rows_per_strip), write_strip)

  walk(map_rasts, writeStop)
  unlink(by_strip_dir, recursive = TRUE)
  invisible(map_dir)
}


# =============================================================================
# 11. Runs: baseline and one-at-a-time sensitivity
# =============================================================================
# Each variant changes one setting from the baseline. The caliper is held at
# its baseline value except in the cal_q variants, so that "environmentally
# similar" means the same thing when the pool definition changes.
# Patch counts (step 6) and distance to PA (step 8) always use the baseline.

variants <- list(
  base      = list(),
  ghm_0.4   = list(ghm_max = 0.4),
  ghm_none  = list(ghm_max = Inf),     # no filter; cells without gHM are kept
  calq_0.75 = list(cal_q = 0.75),
  calq_0.95 = list(cal_q = 0.95),
  nat_0.80  = list(nat_min = 0.80),
  nat_0.95  = list(nat_min = 0.95),
  pa_all    = list(pa_set = "all")
)

# Run one variant in one mode: main run, its country twin, then the summary.
run_variant <- function(variant, mode) {
  changes <- variants[[variant]]
  cfg_v <- modifyList(cfg, changes)
  if (!is.null(changes$cal_q)) {
    cfg_v$caliper <- caliper_at(cfg_v$cal_q)
  }

  main_run <- str_glue("{variant}_{mode}")
  cty_run  <- str_glue("{main_run}_cty")

  run_matching(cfg_v, mode, by_country = FALSE, run_name = main_run)
  run_matching(cfg_v, mode, by_country = TRUE,  run_name = cty_run)
  summarise_run(main_run, cty_run, cfg_v)
  map_matches(main_run)
}

expand_grid(variant = names(variants), mode = c("lfl", "env")) %>%
  pwalk(run_variant)

# To see how much availability depends on matching cover type, compare
# base_lfl with base_env for group "natural".
# Sole-supplier (irreplaceability) results depend strongly on the caliper:
# compare the calq_0.75 and calq_0.95 variants before naming individual PAs.
