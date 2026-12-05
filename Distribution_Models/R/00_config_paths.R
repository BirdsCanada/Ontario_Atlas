# ============================================================
# 00_config_paths.R
#
# Purpose
#   Centralize the paths used by the Distribution_Models workflow. Every
#   numbered script sources this file first and then uses `paths` and
#   require_inputs().
#
# Project root
#   here::here() resolves to this workflow folder when Distribution_Models.Rproj
#   is open. Outputs are written to data_clean/ inside it (git-ignored).
#
# Raw data
#   Raw inputs live OUTSIDE the repository, in two folders whose default
#   locations are set in DEFAULT_DATA_DIRS below:
#     SPATIAL_LAYERS_DIR  shared spatial layers (BCRs, land cover, roads, ...)
#     ONTARIO_ATLAS_DATA  atlas-specific data (OBBA files)
#   On another machine, either edit DEFAULT_DATA_DIRS or set an environment
#   variable of the same name in .Renviron, which overrides the default.
#   Every raw input is listed once in RAW_INPUTS below, with the root it lives
#   under and its path relative to that root. Scripts get full paths from
#   require_inputs(), which stops with a list of anything missing, so a wrong
#   data location fails immediately and loudly.
# ============================================================

suppressPackageStartupMessages({
  library(here)
})

# ------------------------------------------------------------
# Raw inputs: root folder + path relative to that root
# ------------------------------------------------------------

# Default data locations (this machine). Set SPATIAL_LAYERS_DIR or
# ONTARIO_ATLAS_DATA in .Renviron only to override these elsewhere.
DEFAULT_DATA_DIRS <- c(
  SPATIAL_LAYERS_DIR = "C:/Users/IlesD/Documents/Data_Local/Spatial_Layers",
  ONTARIO_ATLAS_DATA = "C:/Users/IlesD/Documents/Projects_Local/Ontario_Atlas/Data"
)

# Root name (used in RAW_INPUTS) -> name of that root's folder setting.
DATA_ROOTS <- c(
  spatial = "SPATIAL_LAYERS_DIR",
  atlas   = "ONTARIO_ATLAS_DATA"
)

RAW_INPUTS <- list(
  bcr             = list(root = "spatial",
                         path = file.path("National", "BCR_2026", "bcr2026_statprov.shp")),
  atlas_squares   = list(root = "spatial",
                         path = file.path("National", "AtlasSquares", "NationalSquares_FINAL.shp")),
  lcc_2010        = list(root = "spatial",
                         path = file.path("National", "LandCoverCanada2010", "landcover-2010-classification.tif")),
  lcc_2020        = list(root = "spatial",
                         path = file.path("National", "LandCoverCanada2020", "landcover-2020-classification.tif")),
  roads_2005      = list(root = "spatial",
                         path = file.path("Provincial", "Ontario", "RoadNetwork", "2005", "grnf035r05a_e.shp")),
  roads_2025      = list(root = "spatial",
                         path = file.path("Provincial", "Ontario", "RoadNetwork", "2025", "lrnf000r25a_e.shp")),
  ohn_waterbody   = list(root = "spatial",
                         path = file.path("Provincial", "Ontario", "Ontario_Hydro_Network_(OHN)_-_Waterbody",
                                          "Ontario_Hydro_Network_(OHN)_-_Waterbody.shp")),
  ohn_watercourse = list(root = "spatial",
                         path = file.path("Provincial", "Ontario", "Ontario_Hydro_Network_(OHN)_-_Watercourse",
                                          "Ontario_Hydro_Network_(OHN)_-_Watercourse.shp")),
  # Species safe dates per BCR (atlas committee, Nov 2026). Replaces the earlier
  # file defined per atlas biological region; see section 6 of 06.
  safe_dates      = list(root = "atlas",
                         path = file.path("Bird_Data_Raw", "OBBA3",
                                          "OnAtlasSafeDates_update_2026-11-18.xlsx")),
  # Supplied directly by the atlas coordinators (not on NatureCounts): CWMP
  # marshbird surveys + Atlas-2 owl surveys. Note the double space in the name.
  manual_special  = list(root = "atlas",
                         path = file.path("Bird_Data_Raw", "OBBA3",
                                          "CWMP marshbird  and Atlas-2 owl survey data for Atlas analysis.xlsx"))
)

# Shapefiles also need these sidecar files to be readable.
SHAPEFILE_SIDECARS <- c("shx", "dbf")

# ------------------------------------------------------------
# Project paths
# ------------------------------------------------------------

paths <- list(
  functions    = here::here("R", "functions"),
  data_clean   = here::here("data_clean"),
  model_output = here::here("data_clean", "model_output")
)

if (!dir.exists(paths$functions)) {
  stop("R/functions not found under ", here::here(), ".\n",
       "Open Distribution_Models.Rproj (not the repository-level project) so ",
       "here::here() resolves to the workflow folder.", call. = FALSE)
}

# ------------------------------------------------------------
# require_inputs(): full paths to raw inputs, or a loud failure
# ------------------------------------------------------------
# names  Keys of RAW_INPUTS to check and return; NULL (default) checks all.
# Returns a named list of absolute paths. Stops, listing every problem at once,
# if a needed root folder does not exist, or if any requested input (or a
# shapefile's sidecar) is absent.
require_inputs <- function(names = NULL) {

  if (is.null(names)) names <- names(RAW_INPUTS)
  unknown <- setdiff(names, names(RAW_INPUTS))
  if (length(unknown) > 0) {
    stop("Unknown raw input(s): ", paste(unknown, collapse = ", "),
         ". Add them to RAW_INPUTS in 00_config_paths.R.", call. = FALSE)
  }

  # --- Resolve each root folder the requested inputs need ---
  roots_needed <- character(0)
  for (input_name in names) {
    roots_needed <- union(roots_needed, RAW_INPUTS[[input_name]]$root)
  }

  root_dirs     <- list()
  root_problems <- character(0)
  for (root in roots_needed) {
    setting_name <- DATA_ROOTS[[root]]

    # An environment variable of the same name, if set, overrides the default.
    root_value <- Sys.getenv(setting_name, unset = DEFAULT_DATA_DIRS[[setting_name]])
    root_dir   <- normalizePath(root_value, winslash = "/", mustWork = FALSE)

    if (!dir.exists(root_dir)) {
      root_problems <- c(root_problems,
                         paste0(setting_name, " points to a folder that does not exist: ", root_dir))
      next
    }
    root_dirs[[root]] <- root_dir
  }

  if (length(root_problems) > 0) {
    stop(paste(root_problems, collapse = "\n"),
         "\nFix DEFAULT_DATA_DIRS in 00_config_paths.R (or set the same-named ",
         "variable in .Renviron and restart R).", call. = FALSE)
  }

  # --- Build full paths and check every file (plus shapefile sidecars) ---
  full_paths    <- list()
  missing_files <- character(0)
  for (input_name in names) {
    input     <- RAW_INPUTS[[input_name]]
    full_path <- file.path(root_dirs[[input$root]], input$path)
    full_paths[[input_name]] <- full_path

    files_to_check <- full_path
    if (grepl("\\.shp$", full_path)) {
      files_to_check <- c(full_path, paste0(sub("shp$", "", full_path), SHAPEFILE_SIDECARS))
    }
    for (f in files_to_check) {
      if (!file.exists(f)) {
        missing_files <- c(missing_files, paste0("[", DATA_ROOTS[[input$root]], "] ", f))
      }
    }
  }

  if (length(missing_files) > 0) {
    stop(length(missing_files), " required raw input file(s) not found:\n  ",
         paste(missing_files, collapse = "\n  "),
         "\nSee README for the expected data structure.", call. = FALSE)
  }

  full_paths
}
