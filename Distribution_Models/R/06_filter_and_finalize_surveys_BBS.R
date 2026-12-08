# ============================================================
# 06_filter_and_finalize_surveys.R
#
# Build the analysis-ready survey, count, species-summary, prediction-grid and
# per-species products used by the downstream atlas models (07 and 07b).
#
# Outputs
#   data_clean/birds/data_ready_for_analysis.rds
#       study_boundary, bcr_sf, all_surveys, counts, grid_OBBA2, grid_OBBA3,
#       species_detection_summaries, species_modelability,
#       species_modelability_gain, min_squares_per_atlas, checklist_candidates,
#       safe_dates_breeding, hex_grid_25km, date_created
#
#   Counts are BREEDING counts: individuals with no breeding evidence (code X,
#   or no code in OBBA3 point counts/checklists) are removed in section 3d,
#   using data_clean/surveys/breeding_evidence_records.rds from 02.
#
#   data_clean/qa/breeding_evidence_by_species.csv
#       Per species: share of OBBA3 individuals removed by the breeding-evidence
#       rule inside its safe-date windows; flags species whose OBBA2-OBBA3
#       change is not directly comparable.
#
#   data_clean/birds/species_modelability.csv
#       One row per species x mode: detected squares per atlas and whether the
#       species is fit in that mode (rule and modes in R/00_model_modes.R).
#
#   data_clean/birds/species_modelability_gain.csv
#       One row per species: best-atlas detected squares and modelability per
#       mode, and the smallest survey combination that makes it modelable.
#
#   data_clean/birds/species_data/<species>_sp_dat.rds        (one per species)
#       Lightweight per-species record: survey_id + count for every survey inside
#       the species' safe-date window (ALL survey types; 07/07b narrow on load),
#       plus pred_doy and sp_safe_dates. Counts in BCRs with no safe dates for
#       the species are ZEROED here, before any summary is built.
#
#   data_clean/qa/duplicate_surveys_removed.rds
#       Every survey dropped as a duplicate (section 3b), the copy kept instead,
#       and the rule used.
#   data_clean/qa/remaining_near_coincident_surveys.rds
#       Survey pairs still close in space and time after duplicate removal (3c).
#
#   data_clean/spatial/atlas{2,3}_cov_rasterstack.tif   (1-km covariate stacks)
#   data_clean/surveys/surveys.gpkg                     (if save_survey_shapefile)
#
# Important: counts are matched to surveys by survey_id (the natural key), never
# by row position. Keep that when editing this script.
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(sf)
  library(dplyr)
  library(tidyr)
  library(lubridate)
  library(here)
  library(readxl)
  library(ggplot2)
  library(terra)
})

source(here::here("R", "00_config_paths.R"))
source(here::here("R", "00_model_modes.R"))   # mode_settings, MIN_SQUARES_PER_ATLAS
source(file.path(paths$functions, "covariate_processing_utils.R"))  # assign_poly_id(), add_solar_time_covariates_reference(), rasterize_sf()
source(file.path(paths$functions, "inla_model_utils.R"))           # make_sp_dat_record(), select_mode_rows(), assess_modelability(), save_atomic()
source(file.path(paths$functions, "survey_processing_utils.R"))    # as_counts_tbl(), build_pixel_polygon_index()
source(file.path(paths$functions, "spatial_utils.R"))              # make_hex_grid()

in_file     <- file.path(paths$data_clean, "birds", "analysis_data_covariates.rds")
out_file    <- file.path(paths$data_clean, "birds", "data_ready_for_analysis.rds")
species_dir <- file.path(paths$data_clean, "birds", "species_data")

dir.create(file.path(paths$data_clean, "birds"), recursive = TRUE, showWarnings = FALSE)
dir.create(species_dir, recursive = TRUE, showWarnings = FALSE)

# Raw inputs from ONTARIO_ATLAS_DATA; stops here if any are missing.
inputs <- require_inputs("safe_dates")

# ------------------------------------------------------------
# Analysis settings
# ------------------------------------------------------------

safe_levels  <- c(1, 2)   # safe-date levels to include (core breeding + shoulder)
min_safe_doy <- 1
max_safe_doy <- 365

make_diagnostic_plots  <- TRUE   # FALSE to run non-interactively without plots
rebuild_species_data   <- TRUE   # overwrite existing per-species files?
save_species_shapefile <- FALSE  # save shp file of species detections for import into GIS
save_survey_shapefile  <- TRUE   # save survey locations as a GeoPackage (section 4b)

# ------------------------------------------------------------
# Local helper: derived habitat covariates
# ------------------------------------------------------------
# Several covariates represent different vegetation communities, or are
# structurally distinct across BCRs / north-south. Derived covariates let those
# effects be modelled separately.
add_derived_covariates <- function(df,
                                   urban_var     = "LCC_17",
                                   grassland_var = "LCC_10",
                                   shrubland_var = "LCC_8",
                                   wetland_var   = "LCC_14") {
  
  if (!("BCR" %in% names(df))) {
    stop("BCR missing; required for derived covariates.")
  }
  
  get_or_zero <- function(nm) if (nm %in% names(df)) df[[nm]] else rep(0, nrow(df))
  
  df %>%
    mutate(
      Urban   = as.integer(get_or_zero(urban_var) > 0.5),
      On_Road = as.integer(get_or_zero("road") > 0 & Urban == 0),
      
      Grassland_North = if_else(BCR %in% c("76", "77", "74"),   get_or_zero(grassland_var), 0),
      Grassland_South = if_else(!(BCR %in% c("76", "77", "74")), get_or_zero(grassland_var), 0),
      
      Shrubland_South = if_else(BCR == "13", get_or_zero(shrubland_var), 0),
      Shrubland_North = if_else(BCR != "13", get_or_zero(shrubland_var), 0),
      
      Wetland_North = if_else(BCR %in% c("76", "77", "74"),   get_or_zero(wetland_var), 0),
      Wetland_South = if_else(!(BCR %in% c("76", "77", "74")), get_or_zero(wetland_var), 0),
      
      River_Lg_North  = if_else(BCR == "74", get_or_zero("rivers_large"), 0),
      River_Lg_South  = if_else(BCR != "74", get_or_zero("rivers_large"), 0),
      
      River_Sm_North  = if_else(BCR == "74", get_or_zero("rivers_small"), 0),
      River_Sm_South  = if_else(BCR != "74", get_or_zero("rivers_small"), 0)
    ) %>%
    dplyr::rename(
      "GreatLakes"       = "great_lakes",
      "HudsonBayCoast"   = "coastline",
      "Lake_Lg"          = "lakes_large",
      "Lake_Sm"          = "lakes_small",
      "River_Lg"         = "rivers_large",
      "River_Sm"         = "rivers_small",
      "ForestNeedleleaf" = "LCC_1",
      "ForestBroadleaf"  = "LCC_5",
      "ForestMixed"      = "LCC_6",
      "Wetland"          = "LCC_14",
      "Cropland"         = "LCC_15",
      "Grassland"        = "LCC_10",
      "Shrubland"        = "LCC_8"
    )
}

# ============================================================
# 1. Load study area and covariate-enriched survey objects
# ============================================================

study_area     <- readRDS(file.path(paths$data_clean, "spatial", "study_area.rds"))
bcr            <- study_area$bcr
study_boundary <- study_area$boundary

# Retain BCRs 12, 13, 74, 76 and 77 as five separate regions; every downstream
# product is reported for these five. The group_by()/st_union() below only
# dissolves the multiple input features that belong to each individual BCR.
bcr_split <- bcr %>%
  filter(bcr %in% c(12, 13, 74, 76, 77)) %>%
  mutate(
    BCR = case_when(
      bcr == 12 ~ "12", bcr == 13 ~ "13", bcr == 74 ~ "74",
      bcr == 76 ~ "76", bcr == 77 ~ "77"
    ),
    BCR_Label = case_when(
      bcr == 12 ~ "Temperate Mixed",
      bcr == 13 ~ "Lower Great Lakes / St. Lawrence Plain",
      bcr == 74 ~ "Hudson Plains",
      bcr == 76 ~ "Boreal Shield West",
      bcr == 77 ~ "Boreal Shield East"
    )
  ) %>%
  group_by(BCR, BCR_Label) %>%
  summarise(geometry = st_union(geometry), .groups = "drop")

dat <- readRDS(in_file)

all_surveys  <- dat$all_surveys_with_covs
count_matrix <- dat$count_matrix
grid_OBBA2   <- dat$grid_OBBA2
grid_OBBA3   <- dat$grid_OBBA3

stopifnot(inherits(all_surveys, "sf"))
stopifnot(inherits(grid_OBBA2, "sf"))
stopifnot(inherits(grid_OBBA3, "sf"))

all_species_unique <- dat$all_species %>%
  distinct(species_id, .keep_all = TRUE) %>%
  transmute(species_id = as.character(species_id), english_name)

# ============================================================
# 2. Validate required fields and build a stable count table
# ============================================================

if (!("obs_idx" %in% names(all_surveys))) {
  all_surveys <- all_surveys %>% mutate(obs_idx = row_number(), .before = 1)
} else {
  all_surveys <- all_surveys %>% arrange(obs_idx)
}

if (!("DayOfYear" %in% names(all_surveys))) {
  all_surveys <- all_surveys %>% mutate(DayOfYear = yday(Date_Time))
}

# Align count_matrix to survey order BY KEY, then carry survey_id into the count
# table so every downstream subset joins on the key rather than trusting row
# position. (02 and 05 already enforce the ordering; this keeps 06 self-contained.)
stopifnot(
  setequal(rownames(count_matrix), all_surveys$survey_id),
  anyDuplicated(all_surveys$survey_id) == 0
)
count_matrix <- count_matrix[all_surveys$survey_id, , drop = FALSE]

counts <- as_counts_tbl(count_matrix)
counts$survey_id <- rownames(count_matrix)

required_cols <- c("survey_id", "Survey_Duration_Minutes", "DayOfYear",
                   "Date_Time", "Atlas", "Survey_Type")
missing_cols <- setdiff(required_cols, names(all_surveys))
if (length(missing_cols) > 0) {
  stop("Missing required survey columns: ", paste(missing_cols, collapse = ", "))
}

# survey_id is the natural key used to rejoin per-species counts in 07 / 07b.
if (anyDuplicated(all_surveys$survey_id) > 0) {
  stop("survey_id is not unique in all_surveys; the per-species join in 07 will fail.")
}

# ============================================================
# 3. Survey filter
# ============================================================

# --- Tunable constants (kept together so the recode and the stationary rule can
#     never drift apart and reopen a dead zone). ---
STATIONARY_TOL_M    <- 25    # <= this distance counts as stationary
MAX_TRANSECT_M      <- 1000   # upper bound on transect length
MAX_SPEED_M_PER_MIN <- 50    # upper bound on travel speed
MIN_CHECKLIST_MIN   <- 3     # minimum duration for SC and LT
MIN_DURATION_MIN    <- 0.5   # general lower bound
MAX_DURATION_MIN    <- 60    # general upper bound
PC_DURATION_MIN     <- 5     # point counts must be exactly this
ARU_DURATIONS_MIN   <- c(1, 3, 5)
BBS_DURATION_MIN    <- 3     # BBS stops must be exactly this
BBS_MAX_COORD_UNCERTAINTY_M <- 4000  # BBS stops located less precisely than this are dropped
MAX_YEAR            <- 2025
OBBA3_FIRST_YEAR    <- 2021  # surveys from this local year onward belong to OBBA3

SPECIAL_SURVEY_TYPES <- c("Central Ontario Owls","Eastern Screech-Owl Survey","Long-eared Owl Survey","Marshbird Survey","Nightjar Survey Protocol","Northern Ontario Owls","Northern Hawk Owl Survey")

# --- Special surveys: the species each survey type is complete for ---
# Special surveys target particular species, so most are not complete lists of
# every species present. Rules from the atlas coordinator (Dec 2026):
#   - Marshbird Survey (protocol 147): complete for ALL species. Participants
#     were meant to record every species; the data-entry form had no "all
#     species reported" question, which is why these surveys look incomplete.
#   - Nocturnal surveys (Eastern Screech-Owl 132, Nightjar 133, Northern owls
#     134, Central owls 135, Long-eared Owl 161): participants recorded all
#     nocturnal birds, so these are complete for NOCTURNAL_TARGET_SPECIES only.
#   - Northern Hawk Owl Survey (141): complete for Northern Hawk Owl only.
# Each special survey is used ONLY for the species it is complete for: for any
# other species it is left out of that species' data (section 7), rather than
# entering as a zero. "ALL" = complete for every species.
# The rules are applied by Survey_Type, so they also cover surveys of the same
# type from other sources (ONOWLS, NIGHTJAR, MMPBIRDS, the coordinators' file).
# Names must match the English names in the safe-date file (checked in section 7).
NOCTURNAL_TARGET_SPECIES <- c(
  "American Barn Owl", "Short-eared Owl", "Long-eared Owl", "Great Gray Owl",
  "Northern Saw-whet Owl", "Boreal Owl", "Barred Owl", "Eastern Screech-Owl",
  "Great Horned Owl", "Chuck-will's-widow", "Eastern Whip-poor-will",
  "Common Nighthawk", "Ruffed Grouse", "Wilson's Snipe", "American Woodcock"
)
SPECIAL_SURVEY_COMPLETE_FOR <- list(
  "Marshbird Survey"           = "ALL",
  "Eastern Screech-Owl Survey" = NOCTURNAL_TARGET_SPECIES,
  "Nightjar Survey Protocol"   = NOCTURNAL_TARGET_SPECIES,
  "Northern Ontario Owls"      = NOCTURNAL_TARGET_SPECIES,
  "Central Ontario Owls"       = NOCTURNAL_TARGET_SPECIES,
  "Long-eared Owl Survey"      = NOCTURNAL_TARGET_SPECIES,
  "Northern Hawk Owl Survey"   = "Northern Hawk Owl"
)
# Every special survey type needs a rule.
stopifnot(setequal(names(SPECIAL_SURVEY_COMPLETE_FOR), SPECIAL_SURVEY_TYPES))
CHECKLIST_TYPES  <- c("Breeding Bird Atlas", "Linear transect")
STATIONARY_TYPES <- c("ARU", "Breeding Bird Atlas", "Point_Count", "BBS")
RETAINED_TYPES   <- c("Point_Count", "ARU", "Breeding Bird Atlas", "Linear transect", "BBS")

# Every special type a model mode uses must survive this filter, and so must
# every survey type any mode fits (e.g. "BBS").
stopifnot(all(MODEL_SPECIAL_SURVEY_TYPES %in% SPECIAL_SURVEY_TYPES))
for (mode_name in names(mode_settings)) {
  mode_types <- mode_settings[[mode_name]]$survey_types
  missing_types <- setdiff(mode_types, c(RETAINED_TYPES, SPECIAL_SURVEY_TYPES))
  if (length(missing_types) > 0) {
    stop("Mode ", mode_name, " fits survey types that this script drops: ",
         paste(missing_types, collapse = ", "), call. = FALSE)
  }
}

# NA-duration surveys (~30k, almost all checklists) are omitted: without a
# duration they cannot receive the effort/duration handling the model relies on.
# Count and report them here so the omission is explicit in every run rather than
# happening silently inside the filter below. (EffortUnits* investigation into
# whether duration lives elsewhere for these rows is still open.)
n_na_duration <- sum(is.na(all_surveys$Survey_Duration_Minutes))
message("Omitting ", n_na_duration,
        " surveys with NA Survey_Duration_Minutes (almost all checklists).")

# ------------------------------------------------------------
# Incomplete surveys (applied in the filter below)
# ------------------------------------------------------------
# The models treat every species NOT recorded on a survey as absent (count 0).
# That is only true when the observer reported every species detected, and
# counted each one. Two kinds of survey break this and are removed:
#
#   1. Not all species reported (AllSpeciesReported = "N"). Dec 2026: such
#      OBBA3 checklists list a median of 1 species (vs 9 on complete ones):
#      they are single-species reports, mostly breeding evidence, not
#      checklists. Applies to checklists, point counts and ARU surveys.
#      NOT applied to BBS (FLAG_IGNORED_TYPES): every BBS stop in NatureCounts
#      is flagged "N" (all 48,050 in Dec 2026), but the BBS protocol records
#      every species, so the flag is ignored for BBS.
#      Missing AllSpeciesReported is kept (not recorded by every source).
#
#   2. Some species recorded without a count (N_Uncounted_Species > 0, counted
#      in 02). Those species would read as 0 although they were present.
#      Dec 2026: ~7,300 OBBA3 checklists (2% of counted checklists).
#
# SPECIAL SURVEYS ARE EXEMPT FROM BOTH RULES HERE. Their completeness is handled
# species by species instead: each special survey is used only for the species
# it is complete for (SPECIAL_SURVEY_COMPLETE_FOR above; applied in section 7).
# Special surveys with species recorded but not counted (rule 2) are still kept:
# PENDING with the atlas coordinators. The report below shows how many special
# surveys each rule would affect.

if (!"N_Uncounted_Species" %in% names(all_surveys)) {
  stop("Surveys have no N_Uncounted_Species column; rerun 02-05.", call. = FALSE)
}

# Survey types whose AllSpeciesReported flag is ignored (see rule 1).
FLAG_IGNORED_TYPES <- c("BBS")

all_surveys <- all_surveys %>%
  mutate(
    not_all_species_reported = !is.na(AllSpeciesReported) &
      toupper(trimws(AllSpeciesReported)) %in% c("N", "NO", "FALSE", "0") &
      !Survey_Type %in% FLAG_IGNORED_TYPES,
    has_uncounted_species    = N_Uncounted_Species > 0
  )

completeness_report <- all_surveys %>%
  st_drop_geometry() %>%
  mutate(special = Survey_Type %in% SPECIAL_SURVEY_TYPES) %>%
  group_by(special, Survey_Type) %>%
  summarise(
    n_surveys                = n(),
    n_not_all_species        = sum(not_all_species_reported),
    n_uncounted_species      = sum(has_uncounted_species),
    n_either                 = sum(not_all_species_reported | has_uncounted_species),
    .groups = "drop"
  ) %>%
  filter(n_either > 0) %>%
  arrange(special, desc(n_either))
message("Incomplete surveys (rules 1-2 above), before any other filter. ",
        "Non-special surveys (special = FALSE) are removed; special surveys are ",
        "kept here and limited to their target species in section 7:")
print(as.data.frame(completeness_report))

# ------------------------------------------------------------
# BBS stop locations (applied in the filter below)
# ------------------------------------------------------------
# BBS stop coordinates are digitised from route maps of varying quality. Stops
# whose CoordinateUncertaintyInMeters is above BBS_MAX_COORD_UNCERTAINTY_M are
# removed: the habitat covariates extracted at the recorded point may not
# describe the place the birds were counted. Stops with NO recorded uncertainty
# are kept (none are expected; the count is reported below).

if (!"CoordinateUncertaintyInMeters" %in% names(all_surveys)) {
  stop("Surveys have no CoordinateUncertaintyInMeters column; rerun 02-05.", call. = FALSE)
}

# Stored as text by some sources; non-numeric values become NA.
all_surveys$coord_uncertainty_m <- suppressWarnings(
  as.numeric(all_surveys$CoordinateUncertaintyInMeters)
)

is_bbs_survey <- all_surveys$Survey_Type == "BBS"
message("BBS surveys (stop visits): ", sum(is_bbs_survey), ". Coordinate uncertainty > ",
        BBS_MAX_COORD_UNCERTAINTY_M, " m (removed below): ",
        sum(is_bbs_survey & all_surveys$coord_uncertainty_m > BBS_MAX_COORD_UNCERTAINTY_M,
            na.rm = TRUE),
        "; uncertainty not recorded (kept): ",
        sum(is_bbs_survey & is.na(all_surveys$coord_uncertainty_m)), ".")
rm(is_bbs_survey)

surveys_f <- all_surveys %>%
  mutate(
    Survey_Type_raw = Survey_Type,   # provenance: what the provider called it
    is_special      = Survey_Type_raw %in% SPECIAL_SURVEY_TYPES,  # exempt from effort/protocol filters
    
    # Negative distances are impossible: treat as unknown rather than letting
    # them slip past a `<= tolerance` test as if they were stationary.
    Distance_Traveled_m = if_else(
      !is.na(Distance_Traveled_m) & Distance_Traveled_m < 0,
      NA_real_, Distance_Traveled_m
    ),
    
    walking_speed_metres_per_min = Distance_Traveled_m / Survey_Duration_Minutes,
    
    # --- Standardize survey types before filtering ---
    # Within the checklist family, distance decides the protocol, not the
    # incoming label. Unknown distance keeps its raw label (a checklist is
    # assumed stationary; a transect with no distance is dropped downstream).
    Survey_Type = case_when(
      !Survey_Type %in% CHECKLIST_TYPES      ~ Survey_Type,
      is.na(Distance_Traveled_m)             ~ Survey_Type,
      Distance_Traveled_m > STATIONARY_TOL_M ~ "Linear transect",
      TRUE                                   ~ "Breeding Bird Atlas"
    )
  ) %>%
  filter(
    # Retained survey types, plus special surveys (exempt from the effort rules below).
    Survey_Type %in% RETAINED_TYPES | is_special,
    
    # Incomplete surveys (see "Incomplete surveys" above): not all species
    # reported, or some species without a count. Special surveys exempt for now.
    # Applied before duplicate removal (3b), so an incomplete copy of a survey
    # can never be kept in place of a complete one.
    is_special | !not_all_species_reported,
    is_special | !has_uncounted_species,
    
    # NA effort is missing-by-design for several providers, NOT a "Special" protocol designation, so retain it.
    is_special | is.na(EffortMeasurement1) | EffortMeasurement1 != "Special",
    
    lubridate::year(Date_Time) <= MAX_YEAR,
    
    # Omit NA-duration surveys explicitly (counted and reported above), then keep
    # only those inside the general duration bounds. between() would drop the NAs
    # on its own; the explicit test states the intent and keeps the two rules
    # separable.
    is_special | !is.na(Survey_Duration_Minutes),
    is_special | between(Survey_Duration_Minutes, MIN_DURATION_MIN, MAX_DURATION_MIN),
    
    !is.na(rivers_large),
    
    # Protocol-specific duration rules.
    Survey_Type != "Point_Count" | Survey_Duration_Minutes == PC_DURATION_MIN,
    Survey_Type != "ARU"         | Survey_Duration_Minutes %in% ARU_DURATIONS_MIN,
    Survey_Type != "BBS"         | Survey_Duration_Minutes == BBS_DURATION_MIN,
    
    # BBS stops must be located to within BBS_MAX_COORD_UNCERTAINTY_M (see the
    # "BBS stop locations" block above). Missing uncertainty is kept.
    Survey_Type != "BBS" |
      is.na(coord_uncertainty_m) |
      coord_uncertainty_m <= BBS_MAX_COORD_UNCERTAINTY_M,
    
    # Stationary types must not have travelled beyond tolerance.
    !Survey_Type %in% STATIONARY_TYPES |
      is.na(Distance_Traveled_m) |
      Distance_Traveled_m <= STATIONARY_TOL_M,
    
    # Linear-transect distance and speed restrictions.
    Survey_Type != "Linear transect" |
      (!is.na(Distance_Traveled_m) &
         Distance_Traveled_m > STATIONARY_TOL_M &
         Distance_Traveled_m <= MAX_TRANSECT_M &
         Survey_Duration_Minutes >= MIN_CHECKLIST_MIN &
         walking_speed_metres_per_min <= MAX_SPEED_M_PER_MIN),
    
    # Stationary checklist duration restriction.
    Survey_Type != "Breeding Bird Atlas" | Survey_Duration_Minutes >= MIN_CHECKLIST_MIN
  )

# ------------------------------------------------------------
# 3b. Remove duplicate surveys (the same survey stored more than once)
# ------------------------------------------------------------
# WHY
#   The same field survey can be stored more than once: in two source tables
#   (e.g. an owl survey also entered as an atlas checklist, a marshbird survey
#   in both ONATLAS3SS and MMPBIRDS, a CWMP survey in the coordinators' file and
#   as an atlas point count), or twice in one table (e.g. each observer's copy
#   of a shared group checklist). Left in, the same birds are counted twice.
#   02 deliberately keeps every copy (Source_Table is part of survey_id, so
#   copies in different tables are never merged with their counts summed); this
#   step keeps one copy of each survey.
#
# WHY HERE (not in 02)
#   05 extracts covariates for every copy, so changing these rules only needs
#   06 onward to be rerun. And this runs AFTER the survey filter above, so only
#   copies that survive the filter compete: the copy kept is always usable, and
#   checklist types are already final (Breeding Bird Atlas / Linear transect).
#   It runs BEFORE the time-zone correction (section 4), so Date_Time is still
#   the local clock time and "same date" means the same local date.
#
# HOW DUPLICATES ARE FOUND
#   Two surveys are candidates for being the same survey when they are in the
#   same atlas, lie within DEDUP_MAX_DIST_M of each other and start within
#   DEDUP_MAX_START_MIN. Genuine duplicates found in Dec 2026 started within
#   seconds of each other; 2 min (not 5) avoids catching a checklist begun just
#   as a 5-min point count at the same spot ended, which is a separate survey.
#
# WHICH PAIRS ARE TREATED AS DUPLICATES, AND WHICH COPY IS KEPT
#   Exception: ARU recording + in-person point count. Both are KEPT. These are
#     paired surveys (a recorder running while an observer counts, the recording
#     transcribed later in WildTrax; ~2,800 pairs in Dec 2026, median species
#     overlap 0.58, only 2 with identical start time and species). They are
#     independent detection data and inform the ARU-vs-human effect.
#   Rule 1, copies in DIFFERENT source tables: always duplicates; keep the copy
#     whose table ranks highest in DEDUP_SOURCE_RANK. Species overlap is NOT
#     required: special surveys record mainly their target species while a
#     checklist copy lists everything heard, so their species lists differ even
#     when they are the same event (matching place and start time is the evidence).
#   Rule 2, copies in the SAME table and of the same type: duplicates only if
#     their species lists also overlap (Jaccard >= DEDUP_MIN_JACCARD), so that
#     two observers independently surveying the same spot are both kept. Keep
#     the copy with more species (ties: the earlier start, then the first id).
#   Same table but DIFFERENT types (other than the exception) are left alone.
#   Every pair's loser ranks lower on (table rank, then more species, earlier
#   start, first id), so the top copy of any group of matches is never dropped.
#
# OUTPUT
#   Dropped surveys are removed from surveys_f (and so from counts_f below).
#   Each dropped survey, with the copy it lost to and the rule used, is saved to
#   data_clean/qa/duplicate_surveys_removed.rds.

DEDUP_MAX_DIST_M    <- 100   # max distance between two copies of a survey
DEDUP_MAX_START_MIN <- 2     # max difference in start time
DEDUP_MIN_JACCARD   <- 0.5   # rule 2 only: min species overlap

# Rule 1 ranking: 1 = kept first. The principle is to keep the copy with the
# most specific protocol, because the protocol decides how the models treat the
# survey: special survey > point count / ARU > checklist. Among the special-
# survey tables, the atlas's own collection (ONATLAS3SS) comes first, then the
# program collections. Ranks 2-5 never compete with each other in practice
# (different protocols or atlases). Names are the Source_Table values set in 02.
#
# MANUAL_SS (the coordinators' file) ranks below every NatureCounts special-
# survey table, so where a survey is in both, the reproducible NatureCounts
# download is kept. PENDING: confirm this with the atlas coordinators. To prefer
# the coordinators' copy instead, move MANUAL_SS to rank 1 and renumber.
DEDUP_SOURCE_RANK <- c(
  NC_OBBA3_SS       = 1,  # atlas special-survey collection (ONATLAS3SS)
  NC_OBBA3_MM       = 2,  # Marsh Monitoring Program (MMPBIRDS)
  NC_OBBA3_OWLS     = 3,  # Ontario Nocturnal Owl Survey, 2021-2025 (ONOWLS)
  NC_OBBA3_NIGHTJAR = 4,  # Nightjar survey (NIGHTJAR)
  NC_OBBA2_OWLS     = 5,  # Ontario Nocturnal Owl Survey, 2001-2005 (ONOWLS)
  MANUAL_SS         = 6,  # coordinators' file (CWMP marshbird + Atlas-2 owls)
  NC_OBBA3_PC       = 7,  # OBBA3 point counts and ARU recordings
  NC_OBBA2_PC       = 8,  # OBBA2 point counts
  NC_BBS            = 9,  # Breeding Bird Survey stops
  NC_OBBA3_CL       = 10  # OBBA3 checklists
)

if (!"Source_Table" %in% names(surveys_f)) {
  stop("Surveys have no Source_Table column; rerun 02-05 so duplicate surveys ",
       "can be identified.", call. = FALSE)
}
stopifnot(all(unique(surveys_f$Source_Table) %in% names(DEDUP_SOURCE_RANK)))

# --- 1. One row per survey, with its table rank and detected species ---
# Every survey left after the filter above is a type 06 keeps, so all compete.
dedup_units <- surveys_f %>%
  st_drop_geometry() %>%
  select(survey_id, Source_Table, Atlas, Survey_Type, Latitude, Longitude, Date_Time) %>%
  as.data.frame()
dedup_units$source_rank <- unname(DEDUP_SOURCE_RANK[dedup_units$Source_Table])

# Species detected on each survey, read from the count matrix one species
# column at a time (avoids a second full-size copy of the matrix).
matrix_row <- match(dedup_units$survey_id, rownames(count_matrix))
detected_unit    <- integer(0)
detected_species <- character(0)
for (sp in colnames(count_matrix)) {
  units_with_sp    <- which(count_matrix[matrix_row, sp] > 0)
  detected_unit    <- c(detected_unit, units_with_sp)
  detected_species <- c(detected_species, rep(sp, length(units_with_sp)))
}
dedup_units$species_set <- unname(split(detected_species,
                                        factor(detected_unit, levels = seq_len(nrow(dedup_units)))))
dedup_units$n_species   <- lengths(dedup_units$species_set)

# --- 2. Candidate pairs: same atlas, close in space and start time ---
dedup_pairs <- find_nearby_survey_pairs(
  surveys       = dedup_units,
  max_dist_m    = DEDUP_MAX_DIST_M,
  max_time_min  = DEDUP_MAX_START_MIN,
  crs_projected = study_area$crs
)
dedup_pairs <- dedup_pairs[dedup_units$Atlas[dedup_pairs$a] == dedup_units$Atlas[dedup_pairs$b], ]
dedup_pairs$jaccard <- species_jaccard(dedup_units$species_set[dedup_pairs$a],
                                       dedup_units$species_set[dedup_pairs$b])

# --- 3. Decide, pair by pair, whether it is a duplicate and which copy loses ---
dedup_pairs$rule  <- rep(NA_character_, nrow(dedup_pairs))
dedup_pairs$loser <- rep(NA_integer_, nrow(dedup_pairs))   # row index (into dedup_units) of the copy to drop

for (i in seq_len(nrow(dedup_pairs))) {
  a <- dedup_pairs$a[i]
  b <- dedup_pairs$b[i]
  types <- c(dedup_units$Survey_Type[a], dedup_units$Survey_Type[b])
  
  # Exception: ARU + in-person point count are paired surveys; keep both.
  if (setequal(types, c("ARU", "Point_Count"))) next
  
  if (dedup_units$Source_Table[a] != dedup_units$Source_Table[b]) {
    # Rule 1: different tables -> drop the lower-ranked table's copy.
    dedup_pairs$rule[i]  <- "1: different tables, keep higher-ranked table"
    dedup_pairs$loser[i] <- if (dedup_units$source_rank[a] < dedup_units$source_rank[b]) b else a
    
  } else if (types[1] == types[2] && dedup_pairs$jaccard[i] >= DEDUP_MIN_JACCARD) {
    # Rule 2: same table and type with similar species -> keep the copy with
    # more species; ties go to the earlier start, then the first survey_id.
    dedup_pairs$rule[i] <- "2: same table and type, keep more species"
    keep_a <- dedup_units$n_species[a] > dedup_units$n_species[b] ||
      (dedup_units$n_species[a] == dedup_units$n_species[b] &&
         (dedup_units$Date_Time[a] < dedup_units$Date_Time[b] ||
            (dedup_units$Date_Time[a] == dedup_units$Date_Time[b] &&
               dedup_units$survey_id[a] < dedup_units$survey_id[b])))
    dedup_pairs$loser[i] <- if (keep_a) b else a
  }
}

dedup_pairs <- dedup_pairs[!is.na(dedup_pairs$loser), ]
dedup_pairs$winner <- ifelse(dedup_pairs$loser == dedup_pairs$a, dedup_pairs$b, dedup_pairs$a)

# --- 4. Drop every survey that lost at least one pair ---
dropped_surveys <- data.frame(
  dropped_survey_id = dedup_units$survey_id[dedup_pairs$loser],
  kept_survey_id    = dedup_units$survey_id[dedup_pairs$winner],
  dropped_source    = dedup_units$Source_Table[dedup_pairs$loser],
  dropped_type      = dedup_units$Survey_Type[dedup_pairs$loser],
  kept_source       = dedup_units$Source_Table[dedup_pairs$winner],
  kept_type         = dedup_units$Survey_Type[dedup_pairs$winner],
  rule              = dedup_pairs$rule,
  dist_m            = round(dedup_pairs$dist_m, 1),
  time_diff_min     = round(dedup_pairs$time_diff_min, 2),
  jaccard           = round(dedup_pairs$jaccard, 2)
)

message("Duplicate surveys: dropping ", length(unique(dropped_surveys$dropped_survey_id)),
        " of ", nrow(dedup_units), " surveys (within ", DEDUP_MAX_DIST_M, " m and ",
        DEDUP_MAX_START_MIN, " min of a copy that is kept).")
print(as.data.frame(
  dropped_surveys %>%
    distinct(dropped_survey_id, .keep_all = TRUE) %>%
    count(rule, dropped_source, dropped_type, kept_source, kept_type, name = "n_dropped") %>%
    arrange(desc(n_dropped))
))

surveys_f <- surveys_f[!surveys_f$survey_id %in% dropped_surveys$dropped_survey_id, ]

dir.create(file.path(paths$data_clean, "qa"), recursive = TRUE, showWarnings = FALSE)
saveRDS(dropped_surveys, file.path(paths$data_clean, "qa", "duplicate_surveys_removed.rds"))

# ------------------------------------------------------------
# 3c. QA: remaining near-coincident surveys (diagnostic only)
# ------------------------------------------------------------
# Reports pairs of surveys still within QA_MAX_DIST_M and QA_MAX_TIME_MIN of
# each other after duplicate removal, of any type or table, with their species
# overlap, so new kinds of duplicates in future downloads are noticed. Nothing is
# dropped. A wider window than the removal step, to show near misses. Expected:
# mainly ARU + point-count pairs, consecutive ARU recordings, and point counts
# followed by a checklist at the same spot.

QA_MAX_DIST_M      <- 100   # max distance between two surveys to compare them
QA_MAX_TIME_MIN    <- 30    # max difference in start time
QA_LIKELY_JACCARD  <- 0.5   # species overlap at/above which a pair "looks alike"
QA_LIKELY_TIME_MIN <- 5     # ... and start times within this many minutes

qa_units <- dedup_units[dedup_units$survey_id %in% surveys_f$survey_id, ]
qa_pairs <- find_nearby_survey_pairs(
  surveys       = qa_units,
  max_dist_m    = QA_MAX_DIST_M,
  max_time_min  = QA_MAX_TIME_MIN,
  crs_projected = study_area$crs
)
qa_pairs$jaccard <- species_jaccard(qa_units$species_set[qa_pairs$a],
                                    qa_units$species_set[qa_pairs$b])
qa_pairs$looks_alike <- qa_pairs$jaccard >= QA_LIKELY_JACCARD &
  qa_pairs$time_diff_min <= QA_LIKELY_TIME_MIN

# Label each pair by its two "table: type" sides, in alphabetical order, so
# A<->B and B<->A are summarised together.
side_a <- paste0(qa_units$Source_Table[qa_pairs$a], ": ", qa_units$Survey_Type[qa_pairs$a])
side_b <- paste0(qa_units$Source_Table[qa_pairs$b], ": ", qa_units$Survey_Type[qa_pairs$b])
qa_pairs$pair_type   <- ifelse(side_a <= side_b,
                               paste(side_a, "<->", side_b),
                               paste(side_b, "<->", side_a))
qa_pairs$survey_id_a <- qa_units$survey_id[qa_pairs$a]
qa_pairs$survey_id_b <- qa_units$survey_id[qa_pairs$b]

qa_pair_summary <- qa_pairs %>%
  group_by(pair_type) %>%
  summarise(
    n_pairs         = n(),
    n_looks_alike   = sum(looks_alike),
    median_dist_m   = round(median(dist_m), 1),
    median_time_min = median(time_diff_min),
    median_jaccard  = round(median(jaccard), 2),
    .groups = "drop"
  ) %>%
  arrange(desc(n_looks_alike))

message("Duplicate QA: ", nrow(qa_pairs), " remaining survey pairs within ", QA_MAX_DIST_M,
        " m and ", QA_MAX_TIME_MIN, " min; ", sum(qa_pairs$looks_alike),
        " look alike (Jaccard >= ", QA_LIKELY_JACCARD, ", start within ",
        QA_LIKELY_TIME_MIN, " min). Top pair types:")
print(head(as.data.frame(qa_pair_summary), 20))

saveRDS(list(pairs = qa_pairs, summary = qa_pair_summary),
        file.path(paths$data_clean, "qa", "remaining_near_coincident_surveys.rds"))

# ------------------------------------------------------------
# Survey-type indicators and square-atlas keys (after duplicate removal, so the
# integer codes cover exactly the surveys kept)
# ------------------------------------------------------------
surveys_f <- surveys_f %>%
  arrange(obs_idx) %>%
  mutate(
    SC        = as.integer(Survey_Type == "Breeding Bird Atlas"),
    LT        = as.integer(Survey_Type == "Linear transect"),
    ARU       = as.integer(Survey_Type == "ARU"),
    BBS       = as.integer(Survey_Type == "BBS"),
    Checklist = as.integer(Survey_Type %in% CHECKLIST_TYPES),
    
    # Keep the character key alongside the integer code. Integer codes are
    # assigned post-filter, so they shift whenever the filter changes; join on
    # the key, never a cached index.
    square_atlas_key = paste(square_id, Atlas, sep = "-"),
    square_atlas     = as.integer(factor(square_atlas_key))
  )

print(table(as.data.frame(surveys_f)[, c("Atlas", "Survey_Type")]))

# ------------------------------------------------------------
# 3d. Breeding evidence: remove individuals with no evidence of breeding
# ------------------------------------------------------------
# WHY
#   The models represent the relative abundance of BREEDING individuals. Each
#   OBBA3 species record carries an atlas breeding evidence code (reviewed by
#   the atlas team). Individuals judged not to be breeding are removed: their
#   records no longer count, so that species reads as 0 on that survey unless
#   other records of it on the survey carry breeding evidence. The survey itself
#   is kept.
#
# THE RULE 
#   - Code X (observed, no breeding evidence) -> not breeding.
#   - No code -> treated as X (not breeding), but ONLY in tables where every
#     record is expected to carry a code (UNCODED_IS_NON_BREEDING_TABLES).
#     Dec 2026: ~11% of OBBA3 records had no code; most are outside the breeding
#     season (2-5% in June-July), mostly gulls, waterfowl, cormorants, flocking
#     blackbirds and migrants, and are concentrated among a few contributors at
#     migration hotspots.
#   - Every other code (H, S, and all probable/confirmed codes) -> breeding.
#   Applied record by record, so a survey x species with some breeding and some
#   non-breeding records keeps only the breeding individuals.
#
# WHERE IT CANNOT APPLY
#   OBBA2 data and the NatureCounts special-survey collections (ONATLAS3SS,
#   MMPBIRDS, ONOWLS, NIGHTJAR) carry no breeding codes, so their counts are
#   unchanged; the coordinators' file (MANUAL_SS) has codes on its CWMP
#   marshbird records, so its X records are removed. Because OBBA2 point counts
#   cannot be treated the same way, species that lose a noticeable share of
#   OBBA3 point-count / ARU individuals have OBBA2-OBBA3 change estimates biased
#   downward by roughly that share. The per-species report after section 6
#   flags them.
#
# Runs AFTER duplicate removal (3b), which compares raw detections, and BEFORE
# counts are subset below, so every downstream summary and model sees breeding
# counts. Record-level codes come from 02 (breeding_evidence_records.rds).

NON_BREEDING_CODES             <- c("X")
UNCODED_IS_NON_BREEDING_TABLES <- c("NC_OBBA3_PC", "NC_OBBA3_CL")
BREEDING_REPORT_FLAG_PCT       <- 2   # flag species losing >= this % of OBBA3 PC/ARU individuals

breeding_records <- readRDS(file.path(paths$data_clean, "surveys", "breeding_evidence_records.rds"))
breeding_records <- breeding_records[breeding_records$survey_id %in% surveys_f$survey_id, ]

breeding_code <- trimws(breeding_records$BreedingBirdAtlasCode)
breeding_records$non_breeding_reason <- case_when(
  breeding_code %in% NON_BREEDING_CODES ~ "non-breeding code",
  (is.na(breeding_code) | breeding_code == "") &
    breeding_records$Source_Table %in% UNCODED_IS_NON_BREEDING_TABLES ~ "no code",
  TRUE ~ NA_character_
)

# Individuals to remove, per survey x species, split by reason.
removed_by_cell <- breeding_records %>%
  filter(!is.na(non_breeding_reason)) %>%
  group_by(survey_id, species_id) %>%
  summarise(
    n_removed         = sum(ObservationCount),
    n_removed_code    = sum(ObservationCount[non_breeding_reason == "non-breeding code"]),
    n_removed_no_code = sum(ObservationCount[non_breeding_reason == "no code"]),
    .groups = "drop"
  ) %>%
  # Records with a count of 0 remove nothing. Dropping them also matters for the
  # lookup below: a species whose records ALL have count 0 has no column in the
  # count matrix (02's build_count_matrix() keeps only species with a count > 0).
  filter(n_removed > 0) %>%
  as.data.frame()

# Subtract them from the all-detections count matrix, cell by cell.
cell_row <- match(removed_by_cell$survey_id, rownames(count_matrix))
cell_col <- match(as.character(removed_by_cell$species_id), colnames(count_matrix))
stopifnot(!anyNA(cell_row), !anyNA(cell_col))
cell_index      <- cbind(cell_row, cell_col)
breeding_counts <- count_matrix[cell_index] - removed_by_cell$n_removed
if (any(breeding_counts < 0)) {
  # Cannot happen if 02's matrix and record table come from the same run.
  stop(sum(breeding_counts < 0), " survey x species cells would become negative; ",
       "rerun 02 so the count matrix and breeding_evidence_records.rds match.", call. = FALSE)
}
count_matrix[cell_index] <- breeding_counts

# Rebuild the count table from the breeding counts (same construction as section 2).
counts <- as_counts_tbl(count_matrix)
counts$survey_id <- rownames(count_matrix)

removal_summary <- removed_by_cell %>%
  left_join(st_drop_geometry(surveys_f)[, c("survey_id", "Atlas", "Survey_Type")], by = "survey_id") %>%
  group_by(Atlas, Survey_Type) %>%
  summarise(individuals_removed_code    = sum(n_removed_code),
            individuals_removed_no_code = sum(n_removed_no_code),
            .groups = "drop")
message("Breeding evidence: removed ", sum(removed_by_cell$n_removed), " individuals (",
        sum(removed_by_cell$n_removed_code), " coded ", paste(NON_BREEDING_CODES, collapse = "/"),
        ", ", sum(removed_by_cell$n_removed_no_code), " with no code) from ",
        length(unique(removed_by_cell$survey_id)), " surveys.")
print(as.data.frame(removal_summary))
rm(breeding_records, breeding_code)

# ------------------------------------------------------------
# Subset counts to the retained survey rows BY KEY (survey_id), never by row
# position. The join is 1:1 (survey_id is unique on both sides).
# ------------------------------------------------------------

counts_f <- tibble(obs_idx = surveys_f$obs_idx, survey_id = surveys_f$survey_id) %>%
  left_join(counts %>% select(-obs_idx), by = "survey_id")

stopifnot(
  nrow(counts_f) == nrow(surveys_f),
  identical(counts_f$survey_id, surveys_f$survey_id),
  !anyNA(counts_f$survey_id)
)

# ============================================================
# 4. Solar time and region covariates
# ============================================================

# Corrects time zones, adds sunrise/sunset times, and adds a time-of-day
# covariate (Hours_After_Reference, referenced to 3 h before sunrise).
surveys_f <- add_solar_time_covariates_reference(surveys_sf = surveys_f, reference_hours = -3)
# Each survey's Atlas label (from its NatureCounts project) must agree with its
# local survey year. square_atlas (above) and the land-cover / road covariates
# (05) were both built from this label, so stop rather than relabel if any
# survey disagrees.
atlas_from_year  <- if_else(as.integer(substr(surveys_f$Date_Time_Local, 1, 4)) >= OBBA3_FIRST_YEAR,
                            "OBBA3", "OBBA2")
n_atlas_mismatch <- sum(is.na(atlas_from_year) | atlas_from_year != surveys_f$Atlas)
if (n_atlas_mismatch > 0) {
  stop(n_atlas_mismatch, " surveys have an Atlas label that disagrees with their ",
       "local survey year (OBBA3 from ", OBBA3_FIRST_YEAR, "). Inspect them before continuing.")
}

# --- BCR ---
# Every survey and every prediction pixel gets one of the five 2026 BCRs. BCR
# drives the north/south derived covariates, BCR_idx, the species safe-date
# windows (section 6; trimmed per BCR again in 08/09), and BCR-level reporting.
# Points just outside every polygon (e.g. on the coast) take the nearest BCR.
surveys_f$BCR <- assign_poly_id(surveys_f, bcr_split, id_col = "BCR", nearest_fallback = TRUE)

grid_bcr <- assign_poly_id(grid_OBBA2, bcr_split %>% st_transform(st_crs(grid_OBBA2)),
                           id_col = "BCR", nearest_fallback = TRUE)
grid_OBBA2$BCR <- grid_bcr
grid_OBBA3$BCR <- grid_bcr

# --- Survey-level model helper variables ---
surveys_f <- surveys_f %>%
  mutate(
    Atlas3        = if_else(Atlas == "OBBA3", 1L, 0L),
    Atlas3_c      = Atlas3 - 0.5,
    days_rescaled = DayOfYear - 166,
    BCR_idx       = as.integer(factor(BCR))
  )

# --- Derived habitat covariates ---
surveys_f  <- add_derived_covariates(surveys_f)
grid_OBBA2 <- add_derived_covariates(grid_OBBA2)
grid_OBBA3 <- add_derived_covariates(grid_OBBA3)

# ----- Save covariate raster stacks
rast_dir  <- file.path(paths$data_clean, "spatial")
rast_path_a2 <- file.path(rast_dir, "atlas2_cov_rasterstack.tif")
rast_path_a3 <- file.path(rast_dir, "atlas3_cov_rasterstack.tif")

covars_to_rasterize <- c("ForestNeedleleaf", 
                         "ForestBroadleaf", 
                         "ForestMixed", 
                         "Cropland",
                         "Urban", 
                         "On_Road",
                         "Lake_Lg", 
                         "Lake_Sm", 
                         "GreatLakes", 
                         "HudsonBayCoast", 
                         "River_Lg", 
                         "River_Sm",
                         
                         # Modeled with separate north/south effects.
                         "Grassland","Grassland_South", "Grassland_North",
                         "Shrubland","Shrubland_South", "Shrubland_North",
                         "Wetland","Wetland_South",   "Wetland_North")

r2 <- rasterize_sf(
  grid_OBBA2,
  covars_to_rasterize,
  res = 1001,
  metadata = c(description = c("Covariates at 1 km resolution"))
)
writeRaster(r2, filename = rast_path_a2, overwrite = TRUE)

r3 <- rasterize_sf(
  grid_OBBA3,
  covars_to_rasterize,
  res = 1001,
  metadata = c(description = c("Covariates at 1 km resolution"))
)
writeRaster(r3, filename = rast_path_a3, overwrite = TRUE)
# 
# dir.create(file.path(rast_dir,"A2_rasters"), recursive = TRUE, showWarnings = FALSE)
# terra::writeRaster(
#   r2,
#   filename = file.path(rast_dir,"A2_rasters", paste0(names(r2), ".tif")),
#   overwrite = TRUE
# )
# 
# dir.create(file.path(rast_dir,"A3_rasters"), recursive = TRUE, showWarnings = FALSE)
# terra::writeRaster(
#   r3,
#   filename = file.path(rast_dir,"A3_rasters", paste0(names(r3), ".tif")),
#   overwrite = TRUE
# )

# # ============================================================
# # 4b. Save survey locations for GIS
# # ============================================================
# # A GeoPackage rather than a shapefile: surveys now carry every column from 02
# # (~185), and a shapefile cannot hold them (field names cut to 10 characters,
# # which then collide; dates stored as text; 2 GB size limit). A GeoPackage keeps
# # full names and dates, and opens in QGIS and ArcGIS Pro.
# #
# # GeoPackage column names are NOT case-sensitive ("BCR" and "bcr" are the same
# # column), and "fid" is reserved for its row id. Columns that would clash are
# # renamed in the GIS copy only (suffix "_2", "_3", ...) and listed, so they can
# # be checked; surveys_f itself is unchanged.
# if (save_survey_shapefile) {
#   survey_gpkg_path <- file.path(paths$data_clean, "surveys", "surveys.gpkg")
#   if (file.exists(survey_gpkg_path)) file.remove(survey_gpkg_path)
#   
#   gis_surveys <- surveys_f
#   gis_names   <- names(gis_surveys)
#   geom_col    <- attr(gis_surveys, "sf_column")
#   used_names  <- c("fid", tolower(geom_col))   # names already taken, lower case
#   renamed     <- character(0)
#   for (i in seq_along(gis_names)) {
#     if (gis_names[i] == geom_col) next
#     new_name <- gis_names[i]
#     k <- 1
#     while (tolower(new_name) %in% used_names) {
#       k <- k + 1
#       new_name <- paste0(gis_names[i], "_", k)
#     }
#     if (new_name != gis_names[i]) renamed <- c(renamed, paste(gis_names[i], "->", new_name))
#     gis_names[i] <- new_name
#     used_names   <- c(used_names, tolower(new_name))
#   }
#   names(gis_surveys) <- gis_names
#   if (length(renamed) > 0) {
#     message("GeoPackage: renamed columns whose names clash when case is ignored: ",
#             paste(renamed, collapse = "; "))
#   }
#   
#   sf::st_write(gis_surveys, dsn = survey_gpkg_path, layer = "surveys", quiet = TRUE)
#   rm(gis_surveys, gis_names, geom_col, used_names, renamed)
# }
# 

# ============================================================
# 5. Diagnostics
# ============================================================

surveys_f %>%
  st_drop_geometry() %>%
  group_by(Atlas, Survey_Type) %>%
  summarize(n = n(), .groups = "drop") %>%
  print()

surveys_f %>%
  st_drop_geometry() %>%
  group_by(Survey_Type) %>%
  summarise(
    across(Hours_After_Reference,
           list(q0     = ~ quantile(.x, 0,     na.rm = TRUE),
                q0.025 = ~ quantile(.x, 0.025, na.rm = TRUE),
                q0.5   = ~ quantile(.x, 0.5,   na.rm = TRUE),
                q0.975 = ~ quantile(.x, 0.975, na.rm = TRUE),
                q1     = ~ quantile(.x, 1,     na.rm = TRUE)),
           .names = "{.col}_{.fn}"),
    .groups = "drop"
  ) %>%
  print()

if (make_diagnostic_plots) {
  
  print(
    ggplot(surveys_f) +
      geom_histogram(aes(x = hour(Date_Time_Local)), bins = 50) +
      facet_grid(Survey_Type ~ Atlas) + theme_bw() + ggtitle("Local hour of day")
  )
  
  print(
    ggplot(surveys_f %>% filter(Survey_Duration_Minutes %in% c(1, 3, 5) &
                                  Survey_Type %in% c("Point_Count", "ARU"))) +
      geom_histogram(aes(x = Survey_Duration_Minutes)) +
      facet_grid(Atlas ~ Survey_Type) + theme_bw() +
      ggtitle("Survey duration (ARU & point counts only)")
  )
  
  print(
    ggplot(surveys_f) +
      geom_histogram(aes(x = Hours_After_Reference), bins = 24 * 2) +
      facet_grid(Survey_Type ~ .) +
      geom_vline(xintercept = 3, linetype = 2) + theme_bw()
  )
  
  print(
    ggplot() +
      geom_sf(data = study_boundary) +
      geom_sf(data = surveys_f, size = 0.1) +
      facet_grid(Atlas ~ Survey_Type) + theme_bw()
  )
}

# ============================================================
# 6. Species safe-date windows
# ============================================================

# Safe dates are defined per species within each BCR (atlas committee file,
# Nov 2026; earlier files used atlas biological regions). Each row is one
# date range at one level (1 = breeding, 2 = shoulder, 3 = non-breeding) for
# one species in one BCR. The region key throughout is BCR, the same 2026 codes
# assigned to surveys and prediction pixels in section 4.

SAFE_DATE_SHEET <- "for Catherine"   # sheet holding the safe dates

# The file uses PRE-2026 BCR codes; map them to the 2026 codes used here.
# ASSUMPTION, TO CONFIRM WITH THE ATLAS COMMITTEE: the committee's 7 / 8w / 8e
# are the 2026 Hudson Plains (74) / Boreal Shield West (76) / Boreal Shield
# East (77), and 12 / 13 are unchanged. If the committee instead used the old
# BCR 8 with its own east-west line (or old 12/13 boundaries), surveys and
# pixels near those lines may get a neighbouring BCR's safe dates.
SAFE_DATE_BCR_CROSSWALK <- c(
  "7"  = "74",   # Taiga Shield & Hudson Plains (Ontario part) -> Hudson Plains
  "8w" = "76",   # Boreal Softwood Shield, west               -> Boreal Shield West
  "8e" = "77",   # Boreal Softwood Shield, east               -> Boreal Shield East
  "12" = "12",   # Boreal Hardwood Transition                 -> Temperate Mixed
  "13" = "13"    # Lower Great Lakes / St. Lawrence Plain
)

# Day of year is computed from the date columns, not read from the "(julian)"
# columns: in the Nov 2026 file the end-day column is headed "365" instead of
# "end_dt (julian)". (The file's dates are in a non-leap year, 2023.)
safe_dates <- readxl::read_xlsx(path = inputs$safe_dates, sheet = SAFE_DATE_SHEET) %>%
  dplyr::transmute(
    sp_english = english_name,
    BCR_file   = as.character(BCR),
    BCR        = unname(SAFE_DATE_BCR_CROSSWALK[as.character(BCR)]),
    level      = level,
    start_doy  = lubridate::yday(start_dt),
    end_doy    = lubridate::yday(end_dt)
  )

# Every BCR code in the file must be mapped, and every study BCR must appear.
unmapped_codes <- unique(safe_dates$BCR_file[is.na(safe_dates$BCR)])
if (length(unmapped_codes) > 0) {
  stop("Safe-date file has BCR code(s) not in SAFE_DATE_BCR_CROSSWALK: ",
       paste(unmapped_codes, collapse = ", "), call. = FALSE)
}
bcrs_without_rows <- setdiff(bcr_split$BCR, safe_dates$BCR)
if (length(bcrs_without_rows) > 0) {
  stop("Safe-date file has no rows for study BCR(s): ",
       paste(bcrs_without_rows, collapse = ", "), call. = FALSE)
}

# Collapse selected levels to one window per species x BCR: from the earliest
# start to the latest end of any breeding/shoulder range.
safe_date_windows <- safe_dates %>%
  dplyr::filter(level %in% safe_levels) %>%
  dplyr::group_by(sp_english, BCR) %>%
  dplyr::summarise(
    start_doy = min(start_doy, na.rm = TRUE),
    end_doy   = max(end_doy,   na.rm = TRUE),
    .groups   = "drop"
  ) %>%
  dplyr::mutate(
    start_doy = pmax(start_doy, min_safe_doy),
    end_doy   = pmin(end_doy,   max_safe_doy)
  ) %>%
  dplyr::filter(start_doy < end_doy)

# Enumerate EVERY species x BCR combination explicitly, so that
# BCRs where a species has no safe dates are present as rows with NA windows
# (start_doy/end_doy = NA) rather than silently absent. Those NA-window rows are
# load-bearing in both directions:
#   * the loop below fills them with the narrowest cross-regional window, which
#     pulls the species' no-safe-date regions into the fit and bends the SPDE
#     toward zero there;
#   * scripts 08 and 09 read the UNMODIFIED (NA-window) copy, shipped with each
#     prediction file by 07, to force zero predictions in exactly those regions.
region_axis <- bcr_split %>% st_drop_geometry() %>% dplyr::distinct(BCR, BCR_Label)

safe_dates_breeding <- tidyr::expand_grid(
  sp_english = sort(unique(safe_dates$sp_english)),
  BCR        = region_axis$BCR
) %>%
  dplyr::left_join(region_axis,        by = "BCR") %>%
  dplyr::left_join(safe_date_windows,  by = c("sp_english", "BCR")) %>%
  dplyr::mutate(midpoint = (start_doy + end_doy) / 2) %>%
  dplyr::left_join(all_species_unique, by = c("sp_english" = "english_name")) %>%
  dplyr::relocate(sp_english, species_id, BCR, BCR_Label, start_doy, end_doy) %>%
  dplyr::arrange(sp_english)

# Species are matched to NatureCounts by English name; a name that differs
# (e.g. after a taxonomic update) gets no species_id and is skipped below.
unmatched_species <- unique(safe_dates_breeding$sp_english[is.na(safe_dates_breeding$species_id)])
if (length(unmatched_species) > 0) {
  warning(length(unmatched_species), " safe-date species have no matching NatureCounts ",
          "name and will be skipped: ", paste(unmatched_species, collapse = ", "),
          call. = FALSE)
}

# ------------------------------------------------------------
# Breeding-evidence report per species (section 3d), inside safe-date windows
# ------------------------------------------------------------
# For each species: the share of OBBA3 individuals removed by the breeding-
# evidence rule, counted only on surveys the models use for it (inside its
# safe-date window, in BCRs where it has safe dates). OBBA2 point counts carry no
# codes, so for species flagged here (OBBA3 point count / ARU share removed >=
# BREEDING_REPORT_FLAG_PCT) the OBBA2-OBBA3 change estimate is biased downward
# by roughly that share. Saved to data_clean/qa/breeding_evidence_by_species.csv.

report_surveys <- st_drop_geometry(surveys_f)[, c("survey_id", "Atlas", "Survey_Type", "BCR", "DayOfYear")]
is_obba3_pc_aru    <- report_surveys$Atlas == "OBBA3" & report_surveys$Survey_Type %in% c("Point_Count", "ARU")
is_obba3_checklist <- report_surveys$Atlas == "OBBA3" & report_surveys$Survey_Type %in% CHECKLIST_TYPES

breeding_report <- list()
for (sp_id in unique(na.omit(safe_dates_breeding$species_id))) {
  sp_windows <- safe_dates_breeding %>%
    filter(species_id == sp_id, !is.na(start_doy), !is.na(end_doy))
  if (nrow(sp_windows) == 0) next
  sp_col <- as.character(sp_id)
  if (!sp_col %in% names(counts_f)) next
  
  # Surveys inside the species' window in its safe BCRs.
  window_start <- sp_windows$start_doy[match(report_surveys$BCR, sp_windows$BCR)]
  window_end   <- sp_windows$end_doy[match(report_surveys$BCR, sp_windows$BCR)]
  in_window    <- !is.na(window_start) &
    report_surveys$DayOfYear >= window_start & report_surveys$DayOfYear <= window_end
  
  # Breeding individuals kept, and individuals removed, per survey (matched by key).
  kept         <- counts_f[[sp_col]][match(report_surveys$survey_id, counts_f$survey_id)]
  sp_removed   <- removed_by_cell[removed_by_cell$species_id == sp_id, ]
  removed_code <- sp_removed$n_removed_code[match(report_surveys$survey_id, sp_removed$survey_id)]
  removed_none <- sp_removed$n_removed_no_code[match(report_surveys$survey_id, sp_removed$survey_id)]
  removed_code[is.na(removed_code)] <- 0
  removed_none[is.na(removed_none)] <- 0
  
  share_removed <- function(rows, removed) {
    total <- sum(kept[rows]) + sum(removed_code[rows]) + sum(removed_none[rows])
    if (total == 0) return(NA_real_)
    round(100 * sum(removed[rows]) / total, 1)
  }
  pc_rows <- in_window & is_obba3_pc_aru
  cl_rows <- in_window & is_obba3_checklist
  
  breeding_report[[sp_col]] <- data.frame(
    species_id                    = sp_id,
    sp_english                    = sp_windows$sp_english[1],
    obba3_pc_aru_individuals_all  = sum(kept[pc_rows]) + sum(removed_code[pc_rows]) + sum(removed_none[pc_rows]),
    obba3_pc_aru_pct_removed_code = share_removed(pc_rows, removed_code),
    obba3_pc_aru_pct_removed_none = share_removed(pc_rows, removed_none),
    obba3_pc_aru_pct_removed      = share_removed(pc_rows, removed_code + removed_none),
    obba3_checklist_pct_removed   = share_removed(cl_rows, removed_code + removed_none)
  )
}
breeding_report <- bind_rows(breeding_report) %>%
  mutate(change_not_comparable = !is.na(obba3_pc_aru_pct_removed) &
           obba3_pc_aru_pct_removed >= BREEDING_REPORT_FLAG_PCT) %>%
  arrange(desc(obba3_pc_aru_pct_removed))

dir.create(file.path(paths$data_clean, "qa"), recursive = TRUE, showWarnings = FALSE)
write.csv(breeding_report, file.path(paths$data_clean, "qa", "breeding_evidence_by_species.csv"),
          row.names = FALSE)
message("Breeding evidence: ", sum(breeding_report$change_not_comparable), " species lose >= ",
        BREEDING_REPORT_FLAG_PCT, "% of OBBA3 point-count/ARU individuals inside their safe-date ",
        "windows (OBBA2-OBBA3 change not directly comparable):")
print(as.data.frame(breeding_report[breeding_report$change_not_comparable,
                                    c("sp_english", "obba3_pc_aru_individuals_all",
                                      "obba3_pc_aru_pct_removed", "obba3_checklist_pct_removed")]),
      row.names = FALSE)

# ============================================================
# 7. Per-species datasets and detection summaries
# ============================================================
#   (a) species_detection_summaries -- detections AND total surveys per
#       Atlas x Survey_Type, counted over surveys INSIDE the safe-date window
#       (i.e. exactly the surveys stored in <species>_sp_dat.rds, which 07/07b
#       load and model).
#   (b) <species>_sp_dat.rds -- survey_id + count for surveys INSIDE the
#       safe-date window, counts zeroed in no-safe-date regions
#       (make_sp_dat_record()). All survey types are retained, except special
#       surveys of types not complete for the species (SPECIAL_SURVEY_COMPLETE_FOR,
#       section 3), which are left out. (a) and (c) derive from it.
#   (c) species_modelability -- for every mode in mode_settings, detected
#       squares per atlas on exactly the rows that mode fits, and the
#       modelability decision 07 will reach.

survey_df <- surveys_f %>% st_drop_geometry()
species_detection_summaries <- data.frame()
species_modelability        <- data.frame()
species_with_no_detections  <- character(0)
species_with_no_safe_dates  <- character(0)
species_with_no_surveys     <- character(0)

species_ids <- unique(safe_dates_breeding$species_id)
species_ids <- species_ids[!is.na(species_ids)]

# Special-survey target species are matched to species by English name. A name
# not in the safe-date file (misspelt, or a different taxonomic name) would
# silently lose that species its special surveys, so report any.
special_target_names <- setdiff(unique(unlist(SPECIAL_SURVEY_COMPLETE_FOR)), "ALL")
unmatched_targets    <- setdiff(special_target_names, safe_dates_breeding$sp_english)
if (length(unmatched_targets) > 0) {
  warning("Special-survey target species not found in the safe-date file (their ",
          "special surveys will not be used): ", paste(unmatched_targets, collapse = ", "),
          ". Check the spelling in SPECIAL_SURVEY_COMPLETE_FOR.", call. = FALSE)
}

for (sp_id in species_ids) {
  
  sp_safe_dates <- safe_dates_breeding %>% filter(species_id == sp_id)
  sp_name       <- sp_safe_dates$sp_english[1]
  
  # Keep the ORIGINAL definitions (NA windows where the species has no safe
  # dates) before filling. This is the copy 08/09 use to zero predictions.
  sp_safe_dates_unmodified <- sp_safe_dates
  
  # A region is "safe" for this species iff it has a defined window. If no region
  # has one, there is nothing to model -- skip. (With the complete species x
  # region grid, nrow() is never 0, so the test must be on the window, not nrow.)
  has_window <- !is.na(sp_safe_dates$start_doy) & !is.na(sp_safe_dates$end_doy)
  if (!any(has_window)) {
    message("!!!! ", sp_name, " (species_id = ", sp_id,
            ") has no safe dates in any region; skipping")
    species_with_no_safe_dates <- c(species_with_no_safe_dates, sp_name)
    next
  }
  
  # Fill no-safe-date regions with the NARROWEST window shared by the regions
  # that DO have safe dates: [latest start, earliest end]. Surveys in no-safe
  # regions are then trimmed to this window and enter the fit as (mostly zero)
  # observations that bend the SPDE toward zero there. Predictions in those
  # regions are zeroed later in scripts 08 and 09 using sp_safe_dates_unmodified.
  max_start <- max(sp_safe_dates$start_doy[has_window])
  min_end   <- min(sp_safe_dates$end_doy[has_window])
  
  if (max_start >= min_end) {
    # Regional windows do not overlap in time (e.g. early-south / late-north);
    # no common narrow window exists. Fall back to a short window centred on the
    # median regional midpoint so no-safe regions still contribute in-season zeros.
    mids     <- (sp_safe_dates$start_doy[has_window] + sp_safe_dates$end_doy[has_window]) / 2
    centre   <- stats::median(mids)
    half_win <- 7
    max_start <- centre - half_win
    min_end   <- centre + half_win
    warning(sp_name, ": regional safe-date windows do not overlap; using +/-",
            half_win, "-day window centred on DOY ", round(centre),
            " for no-safe-date regions.")
  }
  
  sp_safe_dates$start_doy[is.na(sp_safe_dates$start_doy)] <- max_start
  sp_safe_dates$end_doy[is.na(sp_safe_dates$end_doy)]     <- min_end
  sp_safe_dates$midpoint <- (sp_safe_dates$start_doy + sp_safe_dates$end_doy) / 2
  
  if (!(as.character(sp_id) %in% colnames(counts_f))) {
    message("!!!! ", sp_name, " (species_id = ", sp_id,
            ") was not observed in atlas dataset; skipping")
    species_with_no_detections <- c(species_with_no_detections, sp_name)
    next
  }
  message(sp_name)
  count_vec <- counts_f[[as.character(sp_id)]]
  
  # ---- Special survey types this species may use ----
  # Only the special types complete for this species (SPECIAL_SURVEY_COMPLETE_FOR,
  # section 3). Surveys of the other special types are left out of its record.
  sp_special_types <- character(0)
  for (ss_type in names(SPECIAL_SURVEY_COMPLETE_FOR)) {
    complete_for <- SPECIAL_SURVEY_COMPLETE_FOR[[ss_type]]
    if (identical(complete_for, "ALL") || sp_name %in% complete_for) {
      sp_special_types <- c(sp_special_types, ss_type)
    }
  }
  use_survey <- !surveys_f$is_special | surveys_f$Survey_Type %in% sp_special_types
  
  # ---- (b) per-species record ----
  # Built (or reloaded) FIRST, because the detection summary derives from it.
  sp_path <- sp_data_path(species_dir, sp_name)
  if (file.exists(sp_path) && !rebuild_species_data) {
    sp_record <- readRDS(sp_path)
    if (!isTRUE(sp_record$nonsafe_zeroed)) {
      stop(sp_name, ": per-species record predates non-safe-region zeroing. ",
           "Rerun with rebuild_species_data = TRUE.")
    }
    if (!identical(sort(sp_record$special_types_used), sort(sp_special_types))) {
      stop(sp_name, ": per-species record was built with different special-survey ",
           "rules. Rerun with rebuild_species_data = TRUE.")
    }
  } else {
    sp_record <- make_sp_dat_record(
      surveys_f     = surveys_f[use_survey, ],
      count_vec     = count_vec[use_survey],
      sp_english    = sp_name,
      species_id    = sp_id,
      sp_safe_dates = sp_safe_dates,
      sp_safe_dates_unmodified = sp_safe_dates_unmodified
    )
    if (is.null(sp_record)) {
      message("     no surveys remain inside the safe-date window; no file written")
      species_with_no_surveys <- c(species_with_no_surveys, sp_name)
      next
    }
    sp_record$special_types_used <- sp_special_types   # record-format check on reload
    save_atomic(sp_record, sp_path)
    
    if (save_species_shapefile){
      sp_shapefile_path <- file.path(species_dir, paste0(sp_filename(sp_name), "_data.shp"))
      
      sp_shapefile <- surveys_f %>%
        dplyr::select(survey_id, square_id, Survey_Type, Date_Time_Local,
                      Survey_Duration_Minutes, Distance_Traveled_m) %>%
        dplyr::mutate(survey_id = as.character(survey_id)) %>%
        dplyr::inner_join(
          sp_record$survey_counts %>% dplyr::mutate(survey_id = as.character(survey_id)),
          by = "survey_id"
        ) %>%
        filter(count>0)
      
      sf::st_write(sp_shapefile, dsn = sp_shapefile_path,delete_layer = TRUE)
    }
  }
  
  # ---- (a) detection summary (safe-date window only) ----
  sp_summary <- sp_record$survey_counts %>%
    dplyr::left_join(
      dplyr::select(survey_df, survey_id, Atlas, square_id, Survey_Type),
      by = "survey_id"
    ) %>%
    dplyr::group_by(Atlas, Survey_Type) %>%
    dplyr::summarize(
      n_det         = sum(count > 0),
      n_surveys     = dplyr::n(),
      n_sq          = dplyr::n_distinct(square_id[count > 0]),
      n_sq_surveyed = dplyr::n_distinct(square_id),
      .groups       = "drop"
    ) %>%
    dplyr::mutate(sp_english = sp_name, species_id = sp_id) %>%
    dplyr::relocate(sp_english, species_id)
  species_detection_summaries <- bind_rows(species_detection_summaries, sp_summary)
  
  # ---- (c) modelability in every mode ----
  # Same row-set helpers 07 uses (filter_survey_rows -> select_mode_rows ->
  # assess_modelability), so this table is the decision 07 will reach.
  sp_rows <- sp_record$survey_counts %>%
    dplyr::inner_join(
      dplyr::select(survey_df, survey_id, Atlas, square_id, Survey_Type,
                    Survey_Duration_Minutes),
      by = "survey_id"
    )
  
  for (m in names(mode_settings)) {
    mode_m <- mode_settings[[m]]
    
    sel <- select_mode_rows(
      sp_dat               = filter_survey_rows(sp_dat           = sp_rows,
                                                survey_types     = mode_m$survey_types,
                                                survey_durations = mode_m$survey_durations),
      special_survey_types = mode_m$special_survey_types,
      min_special_squares  = mode_m$min_special_squares
    )
    ma <- assess_modelability(sp_dat = sel$sp_dat, min_squares = MIN_SQUARES_PER_ATLAS)
    
    if (nrow(ma$by_atlas) == 0) next   # no surveys of this mode's types
    
    species_modelability <- bind_rows(
      species_modelability,
      ma$by_atlas %>%
        dplyr::mutate(
          sp_english   = sp_name,
          species_id   = as.character(sp_id),
          mode         = m,
          is_modelable = ma$is_modelable,
          special_ok   = sel$special_ok,
          special_kept = paste(sel$special_keep, collapse = "; "),
          will_fit     = ma$is_modelable & (sel$special_ok | !SS_SKIP_IF_NO_SPECIAL)
        ) %>%
        dplyr::relocate(sp_english, species_id, mode)
    )
  }
}

message(
  "\nPer-species data written to: ", species_dir,
  "\n  files created:                ", length(list.files(species_dir, pattern = "_sp_dat\\.rds$")),
  "\n  species with no safe dates:   ", length(species_with_no_safe_dates),
  "\n  species never detected:       ", length(species_with_no_detections),
  "\n  species with no safe surveys: ", length(species_with_no_surveys)
)
print(head(species_detection_summaries, 20))

# ------------------------------------------------------------
# Modelability summary (rule: >= MIN_SQUARES_PER_ATLAS detected squares in a
# single atlas, on each mode's own rows; see R/00_model_modes.R)
# ------------------------------------------------------------

# Wide, one row per species x mode, for sharing / review.
species_modelability_wide <- species_modelability %>%
  dplyr::select(sp_english, species_id, mode, Atlas, n_squares,
                is_modelable, special_ok, special_kept, will_fit) %>%
  tidyr::pivot_wider(names_from = Atlas, values_from = n_squares,
                     names_prefix = "n_sq_det_", values_fill = 0) %>%
  dplyr::arrange(mode, sp_english)

species_modelability_wide %>%
  dplyr::group_by(mode) %>%
  dplyr::summarise(n_species_evaluated = dplyr::n(),
                   n_modelable         = sum(is_modelable),
                   n_will_fit          = sum(will_fit),
                   .groups             = "drop") %>%
  print()

write.csv(species_modelability_wide,
          file.path(paths$data_clean, "birds", "species_modelability.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# Which data make each species modelable?
# ------------------------------------------------------------
# Modes are nested: PC_ARU is contained in PC_ARU_CL and PC_ARU_SS, and both are
# contained in PC_ARU_CL_SS, so best-atlas detected squares never decrease along
# either path. data_needed is the smallest survey combination that clears
# MIN_SQUARES_PER_ATLAS; sq_gain_* is the best-atlas squares each source adds.
stopifnot(all(c("PC_ARU", "PC_ARU_CL", "PC_ARU_SS", "PC_ARU_CL_SS") %in%
                names(mode_settings)))

species_modelability_gain <- species_modelability %>%
  dplyr::group_by(sp_english, species_id, mode) %>%
  dplyr::summarise(max_sq       = max(n_squares),
                   is_modelable = dplyr::first(is_modelable),
                   .groups      = "drop") %>%
  tidyr::pivot_wider(names_from  = mode,
                     values_from = c(max_sq, is_modelable),
                     values_fill = list(max_sq = 0L, is_modelable = FALSE)) %>%
  dplyr::left_join(
    species_modelability %>%
      dplyr::filter(mode == "PC_ARU_CL_SS") %>%
      dplyr::distinct(sp_english, species_id, special_kept),
    by = c("sp_english", "species_id")
  ) %>%
  dplyr::mutate(
    special_kept = dplyr::coalesce(special_kept, ""),
    data_needed  = dplyr::case_when(
      is_modelable_PC_ARU                             ~ "PC_ARU alone",
      is_modelable_PC_ARU_CL & is_modelable_PC_ARU_SS ~ "checklists OR special surveys",
      is_modelable_PC_ARU_CL                          ~ "checklists",
      is_modelable_PC_ARU_SS                          ~ "special surveys",
      is_modelable_PC_ARU_CL_SS                       ~ "checklists + special surveys combined",
      TRUE                                            ~ "not modelable"
    ),
    sq_gain_CL = max_sq_PC_ARU_CL - max_sq_PC_ARU,
    sq_gain_SS = max_sq_PC_ARU_SS - max_sq_PC_ARU
  ) %>%
  dplyr::arrange(data_needed, sp_english)

print(table(species_modelability_gain$data_needed))

write.csv(species_modelability_gain,
          file.path(paths$data_clean, "birds", "species_modelability_gain.csv"),
          row.names = FALSE)

# ------------------------------------------------------------
# Checklist triage: species disproportionately detected in checklists
# ------------------------------------------------------------

checklist_types  <- c("Linear transect", "Breeding Bird Atlas")
structured_types <- c("ARU", "Point_Count")
min_det <- 50   # per class; below this the ratio is mostly noise

checklist_triage <- species_detection_summaries %>%
  filter(Atlas == "OBBA3") %>%                        # checklist types are OBBA3-only
  mutate(class = case_when(
    Survey_Type %in% checklist_types  ~ "chk",
    Survey_Type %in% structured_types ~ "str"
  )) %>%
  filter(!is.na(class)) %>%
  group_by(sp_english, species_id, class) %>%
  summarize(det = sum(n_det), srv = sum(n_surveys), .groups = "drop") %>%
  pivot_wider(names_from = class, values_from = c(det, srv)) %>%
  mutate(across(c(det_chk, det_str), ~ replace_na(., 0L))) %>%
  mutate(
    rate_chk  = det_chk / srv_chk,
    rate_str  = det_str / srv_str,
    # +0.5 continuity correction so zero-detection classes stay finite.
    log_rr    = log((det_chk + 0.5) / srv_chk) - log((det_str + 0.5) / srv_str),
    se_log_rr = sqrt(1 / (det_chk + 0.5) + 1 / (det_str + 0.5)),
    rr        = exp(log_rr),
    rr_lo     = exp(log_rr - 1.96 * se_log_rr),
    rr_hi     = exp(log_rr + 1.96 * se_log_rr)
  )

med_log_rr <- median(checklist_triage$log_rr[checklist_triage$det_chk >= min_det &
                                               checklist_triage$det_str >= min_det], na.rm = TRUE)
checklist_triage <- checklist_triage %>% mutate(rel_log_rr = log_rr - med_log_rr)

checklist_candidates <- checklist_triage %>%
  filter(det_chk >= min_det) %>%
  mutate(
    over_rep = rr_lo > 1,        # checklist rate reliably exceeds structured
    thin_str = det_str < 250,    # structured surveys alone can't carry the fit
    priority = over_rep & thin_str
  ) %>%
  arrange(desc(rel_log_rr)) %>%
  select(sp_english, species_id, det_str, det_chk,
         rate_str, rate_chk, rr, rr_lo, rr_hi, rel_log_rr, priority)
print(head(as.data.frame(checklist_candidates), 50))

# ============================================================
# 8. Build 25-km hex grid and pixel-to-hex lookup
# ============================================================

set.seed(123)
hex_grid_25km <- make_hex_grid(study_boundary, width_km = 25)

grid_OBBA2 <- grid_OBBA2 %>% mutate(Atlas = "OBBA2")
grid_OBBA3 <- grid_OBBA3 %>% mutate(Atlas = "OBBA3")

hex_idx <- build_pixel_polygon_index(
  grid_sf     = grid_OBBA2,
  polygons_sf = hex_grid_25km,
  poly_id_col = "hex_id",
  join        = "within"
)

prediction_hex_lookup <- tibble(
  pixel_id = grid_OBBA2$pixel_id,
  hex_id   = hex_idx$pix_poly_id
) %>%
  filter(!is.na(hex_id))

grid_OBBA2 <- grid_OBBA2 %>% left_join(prediction_hex_lookup, by = "pixel_id") %>% na.omit()
grid_OBBA3 <- grid_OBBA3 %>% left_join(prediction_hex_lookup, by = "pixel_id") %>% na.omit()

# ============================================================
# 9. Save analysis-ready objects
# ============================================================

save_atomic(
  list(
    study_boundary = study_boundary,
    bcr_sf         = bcr_split,
    
    all_surveys = surveys_f,
    counts      = counts_f,
    grid_OBBA2  = grid_OBBA2,
    grid_OBBA3  = grid_OBBA3,
    
    species_detection_summaries = species_detection_summaries,
    species_modelability        = species_modelability,        # species x mode x atlas
    species_modelability_gain   = species_modelability_gain,   # species: data needed to model
    min_squares_per_atlas       = MIN_SQUARES_PER_ATLAS,
    checklist_candidates        = checklist_candidates,
    safe_dates_breeding         = safe_dates_breeding,
    hex_grid_25km               = hex_grid_25km,
    
    date_created = Sys.time()
  ),
  out_file
)

message("06_filter_and_finalize_surveys.R complete")
