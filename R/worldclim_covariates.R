# R/worldclim_covariates.R
# Fetch and aggregate WorldClim v2.1 bioclim values at each species'
# GBIF occurrence points, producing per-species covariate rows for
# impute(covariates = ...).  Stacks on pull_gbif_centroids() (B.1).
# See specs/2026-04-24-worldclim-covariates-design.md.

# Sanitise a species name for use as a filesystem-safe cache key.
# Uses the SAME pattern as .gbif_cache_key (B.1) so GBIF + WorldClim
# caches key off the same string.  Any char not in [A-Za-z0-9_-]
# becomes `_`.
#
# @param sp character scalar, species name
# @return character scalar
# @noRd
.wc_cache_key <- function(sp) {
  if (!is.character(sp) || length(sp) != 1L || !nzchar(sp)) {
    stop(".wc_cache_key: species must be a non-empty character scalar")
  }
  gsub("[^A-Za-z0-9_-]", "_", sp)
}

# Aggregate a raster-extract data.frame (n_points x 19 bioclim cols)
# to per-species median and IQR.  Rows where ANY bio value is NA are
# treated as outside raster extent and dropped.  Returns NA-filled
# bio vectors when no rows survive.
#
# @param vals data.frame with columns "bio1" .. "bio19" (or whichever
#             subset was extracted); each row is one occurrence point
# @return list(bio_median, bio_iqr, n_extracted)
# @noRd
.wc_aggregate_one <- function(vals) {
  stopifnot(is.data.frame(vals))
  ncols <- ncol(vals)
  col_names <- colnames(vals)
  if (nrow(vals) == 0L) {
    na_vec <- rep(NA_real_, ncols); names(na_vec) <- col_names
    return(list(bio_median = na_vec, bio_iqr = na_vec, n_extracted = 0L))
  }
  # Drop rows where ANY bio value is NA (occurrence outside raster extent)
  ok <- stats::complete.cases(vals)
  kept <- vals[ok, , drop = FALSE]
  if (nrow(kept) == 0L) {
    na_vec <- rep(NA_real_, ncols); names(na_vec) <- col_names
    return(list(bio_median = na_vec, bio_iqr = na_vec, n_extracted = 0L))
  }
  med <- vapply(kept, stats::median, numeric(1L), na.rm = FALSE)
  iqr <- vapply(kept, function(x) stats::IQR(x, na.rm = FALSE),
                 numeric(1L))
  names(med) <- col_names
  names(iqr) <- col_names
  list(bio_median = med, bio_iqr = iqr, n_extracted = nrow(kept))
}

# Ensure WorldClim rasters are present in cache_dir/wc2.1_<resolution>/.
# If a sentinel file .wc_complete exists and all 19 GeoTIFFs are
# present, no-op.  Otherwise download the zip stack from
# worldclim.org via the supplied `.download_fn` (for testability)
# and unzip to the target directory.
#
# @param cache_dir   character scalar, root cache path
# @param resolution  one of "10m", "5m", "2.5m"
# @param verbose     logical
# @param .download_fn internal hook (defaults to utils::download.file)
# @return path to the resolved raster directory
# @noRd
.wc_download_rasters <- function(cache_dir, resolution = "10m",
                                   verbose = TRUE,
                                   .download_fn = NULL) {
  res_ok <- c("10m", "5m", "2.5m")
  if (!identical(length(resolution), 1L) || !(resolution %in% res_ok)) {
    stop(".wc_download_rasters: resolution must be one of ",
         paste(res_ok, collapse = ", "))
  }
  wc_dir <- file.path(cache_dir, paste0("wc2.1_", resolution))
  sentinel <- file.path(wc_dir, ".wc_complete")
  expected <- file.path(wc_dir, sprintf("wc2.1_%s_bio_%d.tif",
                                           resolution, 1:19))
  if (file.exists(sentinel) && all(file.exists(expected))) {
    if (verbose) message("[worldclim] rasters present at ", wc_dir)
    return(wc_dir)
  }
  # Need to download.
  dir.create(wc_dir, showWarnings = FALSE, recursive = TRUE)
  zip_url <- sprintf(
    "https://geodata.ucdavis.edu/climate/worldclim/2_1/base/wc2.1_%s_bio.zip",
    resolution)
  zip_path <- file.path(wc_dir, sprintf("wc2.1_%s_bio.zip", resolution))
  if (verbose) {
    message("[worldclim] downloading ", zip_url, " ...")
  }
  dl_fn <- .download_fn %||% function(url, destfile, mode) {
    utils::download.file(url, destfile, mode = mode, quiet = !verbose)
  }
  dl_fn(zip_url, zip_path, "wb")
  utils::unzip(zip_path, exdir = wc_dir)
  file.create(sentinel)
  if (verbose) message("[worldclim] ready at ", wc_dir)
  wc_dir
}

# Extract bioclim values at one species' GBIF occurrences.
#
# Checks for per-species extract cache first (one RDS per species).
# On cache miss: reads the species' GBIF cache RDS (written by
# pull_gbif_centroids), extracts bioclim values at each lat/lon point
# via terra::extract(), aggregates via .wc_aggregate_one(), writes
# per-species cache, returns result.
#
# Species with no GBIF cache file (or empty one): returns NA bio
# vectors with n_extracted = 0L.  Does NOT error -- pull_gbif_centroids()
# is the source of truth for species presence.
#
# @param sp character scalar, species name
# @param gbif_cache_dir character path, root of GBIF per-species cache
#                        (as written by pull_gbif_centroids)
# @param wc_extracts_dir character path, root of WC per-species extract cache
# @param rast_stack terra SpatRaster with 19 bio layers (can be NULL when
#                    we expect a cache hit; extraction will error if NULL
#                    on a cache miss)
# @param refresh_cache logical; TRUE forces re-extract even with cache
# @return list(species, bio_median, bio_iqr, n_extracted)
# @noRd
.wc_extract_one <- function(sp, gbif_cache_dir, wc_extracts_dir,
                              rast_stack = NULL,
                              refresh_cache = FALSE) {
  stopifnot(is.character(sp), length(sp) == 1L, nzchar(sp))
  dir.create(wc_extracts_dir, showWarnings = FALSE, recursive = TRUE)
  cache_path <- .species_cache_path(wc_extracts_dir, sp, .wc_cache_key(sp))
  if (!refresh_cache && file.exists(cache_path)) {
    cached <- tryCatch(readRDS(cache_path), error = function(e) NULL)
    if (!is.null(cached) && identical(cached$species, sp)) {
      return(list(species      = sp,
                   bio_median   = cached$bio_median,
                   bio_iqr      = cached$bio_iqr,
                   n_extracted  = cached$n_extracted))
    }
  }
  # Need to extract from raster.  Read GBIF cache.
  gbif_path <- .species_cache_path(gbif_cache_dir, sp)
  # Placeholder bio column names -- will be overwritten by actual extraction
  bio_names <- paste0("bio", 1:19)
  na_med <- setNames(rep(NA_real_, 19L), bio_names)
  na_iqr <- setNames(rep(NA_real_, 19L), bio_names)
  gbif_cached <- if (file.exists(gbif_path)) {
    tryCatch(readRDS(gbif_path), error = function(e) NULL)
  }
  other <- !is.null(gbif_cached$species) && !identical(gbif_cached$species, sp)
  if (is.null(gbif_cached) || other) {
    # No GBIF records of this species -- return NA row. Not cached: a missing
    # or unreadable file can be a wrong path or a pull that has not run yet,
    # and a later call should read the GBIF cache once it exists.
    out <- list(species = sp, bio_median = na_med, bio_iqr = na_iqr,
                 n_extracted = 0L)
    return(out)
  }
  if (is.na(gbif_cached$centroid_lat) ||
      gbif_cached$n_occurrences == 0L) {
    # GBIF cache exists but has no valid points
    out <- list(species = sp, bio_median = na_med, bio_iqr = na_iqr,
                 n_extracted = 0L)
    saveRDS(c(out, list(extracted_at = Sys.time(),
                          reason = "no_gbif_points")),
             cache_path)
    return(out)
  }
  # v1.1: prefer cached raw occurrence points over centroid
  points_df <- gbif_cached$points
  if (!is.null(points_df) && nrow(points_df) > 0L) {
    points <- data.frame(lon = points_df$lon, lat = points_df$lat)
    extract_reason <- "per_occurrence"
  } else {
    # Legacy cache fallback (v0.9.1.9005 centroid-only)
    points <- data.frame(lon = gbif_cached$centroid_lon,
                          lat = gbif_cached$centroid_lat)
    extract_reason <- "centroid_only_legacy"
  }
  if (is.null(rast_stack)) {
    stop(".wc_extract_one: rast_stack is NULL but cache miss -- ",
         "cannot extract bioclim for species: ", sp, call. = FALSE)
  }
  vals_mat <- terra::extract(rast_stack,
                               as.matrix(points[, c("lon", "lat")]))
  # terra returns a data.frame with raster layer names
  vals_df <- as.data.frame(vals_mat)
  # Rename to bio1 .. bio19 in case terra prefixes with wc2.1_10m_bio_N
  colnames(vals_df) <- bio_names[seq_len(ncol(vals_df))]
  agg <- .wc_aggregate_one(vals_df)
  out <- list(species = sp,
               bio_median = agg$bio_median,
               bio_iqr = agg$bio_iqr,
               n_extracted = agg$n_extracted)
  saveRDS(c(out, list(extracted_at = Sys.time(),
                        reason = extract_reason)),
           cache_path)
  out
}

#' Fetch per-species bioclim covariates from WorldClim v2.1
#'
#' @description
#' Extends \code{\link{pull_gbif_centroids}} by extracting 19 WorldClim
#' v2.1 bioclim variables at each species' GBIF occurrence points,
#' aggregating per species (median + IQR), and returning species-level
#' summaries. For one row per species, select the numeric \code{bio*}
#' columns for climate predictors and keep row names matching species names
#' in the trait data and tree. For repeated observations, see
#' \code{\link{preprocess_traits}} for observation-level covariate
#' alignment. Species with no usable GBIF points can have missing climate
#' values. This helper does not fill missing or non-finite climate values:
#' \code{preprocess_traits} rejects covariates containing \code{NA},
#' \code{Inf}, or \code{-Inf}, so handle them before fitting. The
#' \code{species} column is an identifier and \code{n_extracted} is a
#' diagnostic, so do not include them as climate predictors.
#'
#' Rasters are checked and loaded for the requested \code{resolution}; if
#' its cache lacks the completion marker or any of the 19 raster files, the
#' function attempts to download the stack. Per-species extracts are cached
#' by species and resolution, so a change of \code{resolution} never reuses
#' values from another one. Extracts written by pigauto 0.13.0 or earlier did
#' not record their resolution; they are not used and are made again. Refreshing
#' extracts does not force raster downloads. If loading the stack fails, existing cached
#' extracts can still be used; a new extraction at usable GBIF locations
#' needs a readable raster stack.
#'
#' Extraction uses the raw per-occurrence point list when the GBIF cache
#' contains it (request it with \code{store_points = TRUE} in
#' \code{\link{pull_gbif_centroids}}). A centroid-only cache falls back to
#' the species centroid. Requesting points refetches a centroid-only GBIF
#' cache, but an existing WorldClim extract remains cached until
#' \code{refresh_cache = TRUE} is used here.
#'
#' Requires the optional \code{terra} package (in DESCRIPTION
#' \code{Suggests}).  If \code{terra} is not installed the function
#' errors with an installation message.
#'
#' @param species Supply a non-empty character vector of unique species
#'   names. Do not include missing or empty names; names are used to create cache keys and
#'   output row names.
#' @param gbif_cache_dir character path, GBIF per-species cache
#'   directory (as written by \code{\link{pull_gbif_centroids}}).
#' @param worldclim_cache_dir character path, directory for WorldClim
#'   rasters + per-species extract cache.  Created if absent.
#' @param resolution one of \code{"10m"} (default), \code{"5m"},
#'   \code{"2.5m"}.
#' @param verbose logical.  Print progress every 50 species.
#' @param refresh_cache logical.  Force re-extract even when per-species
#'   cache exists.
#'
#' @return A data.frame with \code{length(species)} rows and columns:
#'   \itemize{
#'     \item \code{species}
#'     \item \code{bio1_median}, \code{bio1_iqr}, ...,
#'           \code{bio19_median}, \code{bio19_iqr}
#'     \item \code{n_extracted} (integer, number of valid occurrence
#'           points that contributed)
#'   }
#'   Rownames are set to \code{species}.  Species with no GBIF hits
#'   get all-NA bio values and \code{n_extracted = 0}.
#'
#' @seealso \code{\link{pull_gbif_centroids}} (B.1, required input),
#'   \code{\link{impute}} (consume as \code{covariates}).
#'
#' @references Fick SE, Hijmans RJ (2017). WorldClim 2: new 1-km
#'   spatial resolution climate surfaces for global land areas.
#'   International Journal of Climatology 37, 4302--4315.
#'
#' @examplesIf interactive()
#' # With fresh caches, this example contacts GBIF and may download the 19
#' # global WorldClim rasters. It needs internet access and the optional
#' # rgbif and terra packages.
#' sp <- c("Quercus alba", "Pinus taeda", "Acer saccharum")
#' # Use temporary caches for this R session. Choose a persistent directory
#' # if you want to reuse downloaded data after R restarts.
#' cache_root <- file.path(tempdir(), "pigauto-worldclim-example")
#' gbif_cache <- file.path(cache_root, "gbif")
#' worldclim_cache <- file.path(cache_root, "worldclim")
#' # store_points = TRUE refetches centroid-only GBIF entries when needed.
#' gbif_df <- pull_gbif_centroids(sp,
#'   cache_dir = gbif_cache, store_points = TRUE)
#' # Refresh old climate extracts. Occurrence points are used when available;
#' # centroid-only GBIF cache entries fall back to the species centroid.
#' wc_df <- pull_worldclim_per_species(
#'   species = sp,
#'   gbif_cache_dir = gbif_cache,
#'   worldclim_cache_dir = worldclim_cache,
#'   refresh_cache = TRUE)
#' # For one row per species, select climate columns and align by species.
#' wc_cov <- wc_df[, grep("^bio", names(wc_df)), drop = FALSE]
#' rownames(wc_cov) <- wc_df$species
#' gbif_cov <- gbif_df[match(wc_df$species, gbif_df$species),
#'                     c("centroid_lat", "centroid_lon"), drop = FALSE]
#' rownames(gbif_cov) <- wc_df$species
#' cov <- cbind(gbif_cov, wc_cov)
#' # This helper does not fill missing values. Resolve NA/Inf/-Inf before
#' # passing cov to impute().
#'
#' @export
pull_worldclim_per_species <- function(species,
                                         gbif_cache_dir,
                                         worldclim_cache_dir,
                                         resolution = "10m",
                                         verbose = TRUE,
                                         refresh_cache = FALSE) {
  .check_species_names(species)
  stopifnot(is.character(gbif_cache_dir), length(gbif_cache_dir) == 1L,
            is.character(worldclim_cache_dir),
            length(worldclim_cache_dir) == 1L)
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("pull_worldclim_per_species() requires the 'terra' package: ",
         "install.packages('terra')", call. = FALSE)
  }
  dir.create(worldclim_cache_dir, showWarnings = FALSE, recursive = TRUE)
  rast_dir <- .wc_download_rasters(worldclim_cache_dir,
                                      resolution = resolution,
                                      verbose = verbose)
  # Extracts of each WorldClim version and resolution have their own folder.
  extracts_dir <- file.path(worldclim_cache_dir, "extracts", basename(rast_dir))
  dir.create(extracts_dir, showWarnings = FALSE, recursive = TRUE)
  rast_paths <- file.path(rast_dir,
                            sprintf("wc2.1_%s_bio_%d.tif", resolution, 1:19))
  # Load once (rasters are small when accessed via terra; it mmaps the file)
  rast_stack <- tryCatch(terra::rast(rast_paths),
                           error = function(e) {
                             warning("terra::rast failed; falling back to cache-only mode. ",
                                     "Error: ", conditionMessage(e))
                             NULL
                           })
  n_sp <- length(species)
  rows <- vector("list", n_sp)
  for (i in seq_along(species)) {
    sp <- species[[i]]
    rows[[i]] <- .wc_extract_one(sp,
                                   gbif_cache_dir = gbif_cache_dir,
                                   wc_extracts_dir = extracts_dir,
                                   rast_stack = rast_stack,
                                   refresh_cache = refresh_cache)
    if (verbose && (i %% 50L == 0L || i == n_sp)) {
      n_done <- sum(vapply(rows[seq_len(i)],
                            function(r) r$n_extracted > 0L,
                            logical(1L)))
      message(sprintf("[worldclim] %d/%d extracted, %d with valid bioclim",
                       i, n_sp, n_done))
    }
  }
  # Assemble wide data.frame
  med_mat <- do.call(rbind, lapply(rows, function(r) r$bio_median))
  iqr_mat <- do.call(rbind, lapply(rows, function(r) r$bio_iqr))
  bio_names <- paste0("bio", 1:19)
  colnames(med_mat) <- paste0(bio_names, "_median")
  colnames(iqr_mat) <- paste0(bio_names, "_iqr")
  out <- data.frame(
    species       = vapply(rows, function(r) r$species, character(1L)),
    med_mat,
    iqr_mat,
    n_extracted   = vapply(rows, function(r) r$n_extracted, integer(1L)),
    stringsAsFactors = FALSE,
    row.names = species,
    check.names = FALSE)
  out
}

# Local fallback for %||% in case the file is used in isolation.
# pigauto defines %||% elsewhere too; this shim is harmless.
`%||%` <- function(a, b) if (is.null(a)) b else a
