# ============================================================
# 02_load_format_all_data.R
#
# Purpose
#   - Load and harmonize NatureCounts OBBA2/OBBA3 point counts + OBBA3 checklists
#   - Load and harmonize OBBA2/OBBA3 SPECIAL SURVEYS (owl / nightjar / marshbird
#     protocols) into the same long table, tagged Special_Survey = "Special"
#   - Remove unusable surveys (missing date/time/lat/lon/species/count)
#   - Load the atlas coordinators' manual special-survey file (CWMP marshbird
#     + Atlas-2 owls)
#   - Load Breeding Bird Survey (BBS) stop-level counts, trimmed here to the study
#     area and atlas years
#   - Lump a handful of species_id discrepancies within/between atlases
#   - Tag every row with its Source_Table (part of survey_id), so copies of one
#     survey stored in two tables stay separate; 06 removes duplicates
#   - Build a survey-level sf object and a survey x species count matrix
#   - Enforce identical row order between the two before saving
#
# Inputs
#   data_clean/spatial/study_area.rds
#   NatureCounts collections (raw pulls cached in data_clean/surveys/nc_downloads/):
#     point counts  ONATLAS3PC, OBBA2PC
#     checklists    ONATLAS3BE_DO
#     special       ONATLAS3SS, ONOWLS, NIGHTJAR, MMPBIRDS
#     BBS           BBS50-CAN (all Canadian stops; trimmed on load)
#   Downloads use the NatureCounts account in NC_USERNAME below (needed only
#   when a download is not already cached). A NATURECOUNTS_USER environment
#   variable, if set, overrides it.
#   R/functions/survey_processing_utils.R
#
# Outputs
#   data_clean/surveys/surveys_raw.rds
#   data_clean/surveys/count_matrix_raw.rds
#   data_clean/surveys/breeding_evidence_records.rds   (read directly by 06)
#   data_clean/metadata/species_list.rds
#
# Note: the count matrix retains ALL species (point counts, checklists and
# special surveys together). Downstream scripts subset by survey type / species
# as needed; nothing is dropped here.
# ============================================================

rm(list = ls())

suppressPackageStartupMessages({
  library(dplyr)
  library(sf)
  library(lubridate)
  library(naturecounts)
  library(purrr)
  library(readr)
  library(tidyr)
  library(here)
})

source(here::here("R", "00_config_paths.R"))
source(file.path(paths$functions, "survey_processing_utils.R"))

study_area <- readRDS(file.path(paths$data_clean, "spatial", "study_area.rds"))
crs_aea_km <- study_area$crs

# ------------------------------------------------------------
# Download cache
# ------------------------------------------------------------
# nc_data_dl() pulls can take hours. Each raw download is cached to disk on the
# first run and reloaded on every run after. Set REFRESH_DOWNLOADS <- TRUE to
# force fresh pulls (e.g. after new records are submitted to NatureCounts), or
# delete individual files in download_cache_dir to refresh only those.

REFRESH_DOWNLOADS  <- FALSE

# Atlas windows used to label surveys OBBA2 / OBBA3 by year (coordinators' file
# and BBS; match 06).
OBBA2_YEARS <- 2001:2005
OBBA3_YEARS <- 2021:2025

# NatureCounts username. A NATURECOUNTS_USER environment variable, if set,
# overrides this default (e.g. for someone else running the workflow).
NC_USERNAME_DEFAULT <- "ilesd"
NC_USERNAME         <- Sys.getenv("NATURECOUNTS_USER", unset = NC_USERNAME_DEFAULT)
download_cache_dir <- file.path(paths$data_clean, "surveys", "nc_downloads")
dir.create(download_cache_dir, recursive = TRUE, showWarnings = FALSE)

# Wraps nc_data_dl(): returns the cached download if present, otherwise pulls and
# caches it. `cache_file` names the on-disk copy; `...` is forwarded to
# nc_data_dl() unchanged, so the collection-specific arguments stay at each call
# site. Only the raw download is cached; the light select()/mutate() reshaping
# that builds each *_raw object re-runs each time (fast) so it stays editable
# without forcing a re-download.
nc_data_dl_cached <- function(cache_file, ..., refresh = REFRESH_DOWNLOADS) {
  cache_path <- file.path(download_cache_dir, cache_file)
  if (!refresh && file.exists(cache_path)) {
    message("  loading cached download: ", cache_file)
    return(readRDS(cache_path))
  }
  if (!nzchar(NC_USERNAME) || NC_USERNAME == "YOUR_NC_USERNAME") {
    stop("No cached copy of ", cache_file, " and no NatureCounts username is set. ",
         "Set NC_USERNAME_DEFAULT near the top of this script.", call. = FALSE)
  }
  message("  downloading (uncached): ", cache_file)
  dat <- nc_data_dl(...)
  saveRDS(dat, cache_path)
  dat
}

# Special-survey zero-detection rows: NoObservations == "NoObs" marks a genuine
# survey with no detections. Recode species_id/count to 0 so the survey survives
# the !is.na(species_id) filter below. Inert when the column is absent (the
# select(where(...)) step drops it when it is entirely NA, as in current MMPBIRDS
# downloads).
recode_noobs <- function(df) {
  if (!"NoObservations" %in% names(df)) return(df)
  df %>%
    mutate(
      species_id       = case_when(NoObservations == "NoObs" ~ 0, .default = species_id),
      ObservationCount = case_when(NoObservations == "NoObs" ~ 0, .default = ObservationCount)
    )
}

# ------------------------------------------------------------
# Species list (NatureCounts canonical)
# ------------------------------------------------------------

all_species <- search_species_code() %>%
  rename(sp_code = BSCDATA, species_scientific_name = scientific_name)

english_lookup <- all_species %>%
  group_by(species_id) %>%
  summarise(english_name = dplyr::first(english_name), .groups = "drop")

# ------------------------------------------------------------
# Breeding Bird Survey (BBS): stop-level counts
# ------------------------------------------------------------
# BBS50-CAN holds every Canadian BBS stop (~5.3 million records). One record is
# one species at one stop on one run of a route. Each stop is a 3-minute,
# unlimited-distance point count; a route is 50 stops, run once in June,
# starting about half an hour before sunrise.
#
# TRIMMED HERE, NOT IN 06 like the other data: only stops inside the study area
# (the 5-km boundary buffer, the area where 05 extracts covariates) and in atlas
# years are kept, so 05 does not extract covariates for records that would be
# discarded anyway.
#
# Adjustments to the NatureCounts fields:
#   - Duration: DurationInHours is for the whole route (~4-4.5 h); each stop is
#     a 3-minute count.
#   - Start time: TimeObservationsStarted is the ROUTE start time, the same for
#     all 50 stops. Each stop's start is interpolated as
#       route start + (stop number - 1) x route duration / 50,
#     i.e. stops spread evenly over the run. Approximate; it feeds the
#     time-of-day covariates in 06.
#   - Coordinates: stop locations are approximate (LatLongComments says "use
#     with caution"); CoordinateUncertaintyInMeters is reported below.
#   - No breeding codes and no "nothing detected" rows: a stop where no bird was
#     recorded has no records and is absent (rare on BBS).
#
# Survey_Type "BBS" is a separate type because the 3-min BBS protocol differs
# from the 5-min atlas point counts. NOTE: 06 does not keep it yet (not in
# RETAINED_TYPES); how BBS enters the models (own intercept, or point counts
# with a duration effect) is still to be decided.

BBS_STOPS_PER_ROUTE <- 50
BBS_STOP_MINUTES    <- 3

BBS_raw <- nc_data_dl_cached(cache_file = "BBS50-CAN.rds",
                             collections = "BBS50-CAN", username = NC_USERNAME,
                             fields_set = "core", info = "Ontario Atlas")

# --- 1. Atlas years, then a fast bounding-box cut to the study area ---
study_buffer_wgs84 <- st_transform(study_area$boundary_buffer_5km, 4326)
study_bbox         <- st_bbox(study_buffer_wgs84)

NC_BBS <- BBS_raw %>%
  filter(survey_year %in% c(OBBA2_YEARS, OBBA3_YEARS)) %>%
  mutate(across(c(DecimalLatitude, DecimalLongitude, DurationInHours,
                  species_id, ObservationCount), as.numeric)) %>%
  filter(between(DecimalLongitude, study_bbox[["xmin"]], study_bbox[["xmax"]]),
         between(DecimalLatitude,  study_bbox[["ymin"]], study_bbox[["ymax"]]))
n_bbs_records_all <- nrow(BBS_raw)
rm(BBS_raw)

# --- 2. Exact cut: stops inside the 5-km study-area buffer ---
# Tested once per distinct stop location rather than per record.
bbs_stop_locations <- NC_BBS %>%
  distinct(SiteCode, DecimalLatitude, DecimalLongitude) %>%
  filter(!is.na(DecimalLatitude), !is.na(DecimalLongitude))
bbs_stop_sf <- st_as_sf(bbs_stop_locations, coords = c("DecimalLongitude", "DecimalLatitude"),
                        crs = 4326)
bbs_stop_locations$inside <- lengths(st_intersects(bbs_stop_sf, study_buffer_wgs84)) > 0

stop_keys_inside <- with(bbs_stop_locations[bbs_stop_locations$inside, ],
                         paste(SiteCode, DecimalLatitude, DecimalLongitude))
NC_BBS <- NC_BBS[paste(NC_BBS$SiteCode, NC_BBS$DecimalLatitude, NC_BBS$DecimalLongitude) %in%
                   stop_keys_inside, ]

# --- 3. Stop-level duration and start time; atlas from year ---
NC_BBS$stop_number <- as.integer(sub(".*Stop", "", NC_BBS$SiteCode))
if (anyNA(NC_BBS$stop_number) || any(!NC_BBS$stop_number %in% seq_len(BBS_STOPS_PER_ROUTE))) {
  stop("Could not read a stop number (1-", BBS_STOPS_PER_ROUTE, ") from every BBS SiteCode ",
       "(expected e.g. 'Rgn68Rte101Stop47').", call. = FALSE)
}

NC_BBS <- NC_BBS %>%
  mutate(
    route_start_hours = as.numeric(TimeObservationsStarted),
    route_hours       = DurationInHours,
    stop_start_hours  = route_start_hours + (stop_number - 1) * route_hours / BBS_STOPS_PER_ROUTE,
    TimeObservationsStarted = as.character(round(stop_start_hours, 4)),
    DurationInHours   = BBS_STOP_MINUTES / 60,
    Date_Time = make_datetime_from_frac_hours(
      ymd(paste(survey_year, survey_month, survey_day, sep = "-")),
      stop_start_hours, tz = "UTC"
    ),
    Project_Name   = if_else(survey_year %in% OBBA2_YEARS, "OBBA2", "OBBA3"),
    Data_Source    = "NatureCounts",
    Survey_Type    = "BBS",
    Special_Survey = "No"
  ) %>%
  select(-route_start_hours, -route_hours, -stop_start_hours) %>%
  select(where(~ sum(!is.na(.x)) > 0)) %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type, Special_Survey,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  )

# --- Report ---
bbs_runs <- NC_BBS %>% distinct(SamplingEventIdentifier, RouteIdentifier, Project_Name)
message("BBS: kept ", nrow(NC_BBS), " of ", n_bbs_records_all, " records: ",
        length(unique(NC_BBS$SiteCode)), " stops on ", length(unique(bbs_runs$RouteIdentifier)),
        " routes, ", nrow(bbs_runs), " route runs (",
        sum(bbs_runs$Project_Name == "OBBA2"), " OBBA2, ",
        sum(bbs_runs$Project_Name == "OBBA3"), " OBBA3). ",
        length(unique(NC_BBS$SamplingEventIdentifier[is.na(NC_BBS$Date_Time)])),
        " runs lack a start time or duration (stop times unknown; removed below).")
if ("CoordinateUncertaintyInMeters" %in% names(NC_BBS)) {
  message("BBS stop coordinate uncertainty (m), number of stops:")
  print(table(NC_BBS %>% distinct(SiteCode, CoordinateUncertaintyInMeters) %>%
                pull(CoordinateUncertaintyInMeters), useNA = "ifany"))
}
rm(bbs_stop_locations, bbs_stop_sf, stop_keys_inside, bbs_runs)

# ------------------------------------------------------------
# Atlas 3 point counts
# ------------------------------------------------------------

NC_OBBA3_PC_raw <- nc_data_dl_cached(cache_file = "ONATLAS3PC.rds",
                                     collections = "ONATLAS3PC", username = NC_USERNAME,
                                     fields_set = "core", info = "Ontario Atlas") %>%
  select(where(~ sum(!is.na(.x)) > 0)) %>%
  mutate(
    Date_Time = make_datetime_from_frac_hours(
      ymd(ObservationDate), as.numeric(TimeObservationsStarted), tz = "UTC"
    ),
    Project_Name   = "OBBA3",
    Data_Source    = "NatureCounts",
    Special_Survey = if_else(EffortMeasurement1 == "Special", "Special", "No")
  )

NC_OBBA3_PC <- NC_OBBA3_PC_raw %>%
  mutate(across(c(DecimalLatitude, DecimalLongitude, DurationInHours,
                  species_id, ObservationCount), as.numeric)) %>%
  mutate(DecimalLongitude = if_else(DecimalLongitude > 0, -DecimalLongitude, DecimalLongitude)) %>%
  mutate(
    # Infer survey type from NatureCounts free-text/effort fields.
    Survey_Type = infer_survey_type_OBBA3_PC(
      Remarks, Remarks2, EffortMeasurement1, SurveyAreaIdentifier
    )
  ) %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type, Special_Survey,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  )

# ------------------------------------------------------------
# Atlas 3 checklists
# ------------------------------------------------------------

NC_OBBA3_CL_raw <- nc_data_dl_cached(cache_file = "ONATLAS3BE_DO.rds",
                                     collections = "ONATLAS3BE_DO", username = NC_USERNAME,
                                     fields_set = "extended", info = "Ontario Atlas") %>%
  select(where(~ sum(!is.na(.x)) > 0)) %>%
  mutate(across(c(species_id, DecimalLatitude, DecimalLongitude,
                  TimeObservationsStarted, DurationInHours, ObservationCount), as.numeric)) %>%
  mutate(
    Survey_Type         = ProtocolType,
    Distance_Traveled_m = as.numeric(EffortMeasurement1),
    Date_Time           = make_datetime_from_frac_hours(
      ymd(ObservationDate), TimeObservationsStarted, tz = "UTC"
    ),
    Project_Name   = "OBBA3",
    Data_Source    = "NatureCounts",
    Special_Survey = if_else(EffortMeasurement1 == "Special", "Special", "No")
  ) %>%
  # Drop mislabeled effort units.
  filter(EffortUnits1 == "distance_meters")

NC_OBBA3_CL <- NC_OBBA3_CL_raw %>%
  mutate(
    Survey_Type = infer_survey_type_OBBA3_CL(
      Survey_Type, Remarks, Remarks2, EffortMeasurement1, SurveyAreaIdentifier
    )
  ) %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  ) %>%
  mutate(TimeObservationsStarted = as.character(TimeObservationsStarted))

# ------------------------------------------------------------
# Atlas 3 special surveys
# ------------------------------------------------------------
# Owl / nightjar / marshbird protocols. Tagged Special_Survey = "Special" and
# given a descriptive Survey_Type from protocol_id (or a fixed label for the
# single-protocol collections). Every special-survey collection passes through
# recode_noobs() (defined above) so zero-detection surveys are retained.

# Special-survey collection (ONATLAS3SS): several protocols in one pull.
NC_OBBA3_SS_raw <- nc_data_dl_cached(cache_file = "ONATLAS3SS.rds",
                                     collections = "ONATLAS3SS", username = NC_USERNAME,
                                     fields_set = "extended", info = "Ontario Atlas") %>%
  select(where(~ sum(!is.na(.x)) > 0))

# This download no longer carries a filled ObservationDate; rebuild it from the
# separate year/month/day fields (kept as text to match the other collections).
NC_OBBA3_SS_raw$ObservationDate <- format(make_survey_date(NC_OBBA3_SS_raw), "%Y-%m-%d")

NC_OBBA3_SS_raw <- NC_OBBA3_SS_raw %>%
  mutate(
    Date_Time = make_datetime_from_frac_hours(
      ymd(ObservationDate), as.numeric(TimeObservationsStarted), tz = "UTC"
    ),
    Project_Name   = "OBBA3",
    Data_Source    = "NatureCounts",
    Special_Survey = "Special"
  )

NC_OBBA3_SS <- NC_OBBA3_SS_raw %>%
  mutate(across(c(DecimalLatitude, DecimalLongitude, DurationInHours,
                  species_id, ObservationCount), as.numeric)) %>%
  mutate(
    Survey_Type = case_when(
      protocol_id == 132 ~ "Eastern Screech-Owl Survey",
      protocol_id == 133 ~ "Nightjar Survey Protocol",
      protocol_id == 134 ~ "Northern Ontario Owls",
      protocol_id == 135 ~ "Central Ontario Owls",
      protocol_id == 141 ~ "Northern Hawk Owl Survey",
      protocol_id == 147 ~ "Marshbird Survey",
      protocol_id == 161 ~ "Long-eared Owl Survey",
      .default = NA
    )
  ) %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type, Special_Survey,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  ) %>%
  recode_noobs()

# OBBA3 owls (ONOWLS, 2021-2025).
NC_OBBA3_OWLS_raw <- nc_data_dl_cached(cache_file = "ONOWLS_2021_2025.rds",
                                       collections = "ONOWLS", years = c(2021, 2025),
                                       username = NC_USERNAME, fields_set = "extended",
                                       info = "Ontario Atlas") %>%
  select(where(~ sum(!is.na(.x)) > 0)) %>%
  mutate(
    Date_Time = make_datetime_from_frac_hours(
      ymd(paste(survey_year, survey_month, survey_day, sep = "-")),
      as.numeric(TimeObservationsStarted), tz = "UTC"
    ),
    Project_Name   = "OBBA3",
    Data_Source    = "NatureCounts",
    Special_Survey = "Special"
  )

NC_OBBA3_OWLS <- NC_OBBA3_OWLS_raw %>%
  mutate(across(c(DecimalLatitude, DecimalLongitude, DurationInHours,
                  species_id, ObservationCount), as.numeric)) %>%
  mutate(
    Survey_Type = case_when(
      protocol_id == 22 ~ "Northern Ontario Owls",
      protocol_id == 36 ~ "Central Ontario Owls",
      .default = NA
    )
  ) %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type, Special_Survey,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  ) %>%
  recode_noobs()

# OBBA3 nightjar surveys (NIGHTJAR, Ontario, 2021-2025).
NC_OBBA3_NIGHTJAR_raw <- nc_data_dl_cached(cache_file = "NIGHTJAR.rds",
                                           collections = "NIGHTJAR", region = list(statprov = "ON"),
                                           years = c(2021, 2025), username = NC_USERNAME,
                                           fields_set = "extended", info = "Ontario Atlas") %>%
  select(where(~ sum(!is.na(.x)) > 0)) %>%
  mutate(
    Date_Time = make_datetime_from_frac_hours(
      ymd(paste(survey_year, survey_month, survey_day, sep = "-")),
      as.numeric(TimeObservationsStarted), tz = "UTC"
    ),
    Project_Name   = "OBBA3",
    Data_Source    = "NatureCounts",
    Special_Survey = "Special"
  )

NC_OBBA3_NIGHTJAR <- NC_OBBA3_NIGHTJAR_raw %>%
  mutate(across(c(DecimalLatitude, DecimalLongitude, DurationInHours,
                  species_id, ObservationCount), as.numeric)) %>%
  mutate(Survey_Type = "Nightjar Survey Protocol") %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type, Special_Survey,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  ) %>%
  recode_noobs()

# OBBA3 marshbird surveys (MMPBIRDS, Ontario, 2021-2025).
NC_OBBA3_MM_raw <- nc_data_dl_cached(cache_file = "MMPBIRDS.rds",
                                     collections = "MMPBIRDS", region = list(statprov = "ON"),
                                     years = c(2021, 2025), username = NC_USERNAME,
                                     fields_set = "extended", info = "Ontario Atlas") %>%
  select(where(~ sum(!is.na(.x)) > 0)) %>%
  mutate(
    Date_Time = make_datetime_from_frac_hours(
      ymd(paste(survey_year, survey_month, survey_day, sep = "-")),
      as.numeric(TimeObservationsStarted), tz = "UTC"
    ),
    Project_Name   = "OBBA3",
    Data_Source    = "NatureCounts",
    Special_Survey = "Special"
  )

NC_OBBA3_MM <- NC_OBBA3_MM_raw %>%
  mutate(across(c(DecimalLatitude, DecimalLongitude, DurationInHours,
                  species_id, ObservationCount), as.numeric)) %>%
  mutate(Survey_Type = "Marshbird Survey") %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type, Special_Survey,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  ) %>%
  recode_noobs()

# NOTE: some marshbird surveys are in BOTH ONATLAS3SS (protocol 147) and
# MMPBIRDS. Both copies are kept here; 06 resolves them with all other
# duplicates ("Remove duplicate surveys" in 06_filter_and_finalize_surveys.R).

# ------------------------------------------------------------
# Atlas 2 point counts
# ------------------------------------------------------------

NC_OBBA2_PC_raw <- nc_data_dl_cached(cache_file = "OBBA2PC.rds",
                                     collections = "OBBA2PC", username = NC_USERNAME,
                                     fields_set = "extended", info = "Ontario Atlas") %>%
  select(where(~ sum(!is.na(.x)) > 0)) %>%
  rename(TimeObservationsStarted = TimeCollected) %>%
  mutate(
    Date_Time = make_datetime_from_frac_hours(
      ymd(paste(YearCollected, MonthCollected, DayCollected, sep = "-")),
      as.numeric(TimeObservationsStarted), tz = "UTC"
    ),
    Project_Name   = "OBBA2",
    Data_Source    = "NatureCounts",
    Survey_Type    = "Point_Count",
    Special_Survey = "No"
  )

NC_OBBA2_PC <- NC_OBBA2_PC_raw %>%
  mutate(across(c(DecimalLatitude, DecimalLongitude, DurationInHours,
                  species_id, ObservationCount), as.numeric)) %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type, Special_Survey,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  )

# ------------------------------------------------------------
# Atlas 2 special surveys
# ------------------------------------------------------------
# OBBA2 owls (ONOWLS, 2001-2005). This collection can carry rows with an
# unparseable date, so drop NA Date_Time at the source (the OBBA3 special blocks
# rely on the shared NC_long filter instead; both routes end up clean).

NC_OBBA2_OWLS_raw <- nc_data_dl_cached(cache_file = "ONOWLS_2001_2005.rds",
                                       collections = "ONOWLS", years = c(2001, 2005),
                                       username = NC_USERNAME, fields_set = "extended",
                                       info = "Ontario Atlas") %>%
  select(where(~ sum(!is.na(.x)) > 0)) %>%
  mutate(
    Date_Time = make_datetime_from_frac_hours(
      ymd(paste(survey_year, survey_month, survey_day, sep = "-")),
      as.numeric(TimeObservationsStarted), tz = "UTC"
    ),
    Project_Name   = "OBBA2",
    Data_Source    = "NatureCounts",
    Special_Survey = "Special"
  )

NC_OBBA2_OWLS <- NC_OBBA2_OWLS_raw %>%
  mutate(across(c(DecimalLatitude, DecimalLongitude, DurationInHours,
                  species_id, ObservationCount), as.numeric)) %>%
  mutate(
    Survey_Type = case_when(
      protocol_id == 22 ~ "Northern Ontario Owls",
      protocol_id == 36 ~ "Central Ontario Owls",
      .default = NA
    )
  ) %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type, Special_Survey,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  ) %>%
  filter(!is.na(Date_Time)) %>%
  recode_noobs()

# ------------------------------------------------------------
# Manually supplied special surveys (atlas coordinators, both atlases)
# ------------------------------------------------------------
# One Excel file laid out like a NatureCounts export, holding:
#   - Great Lakes Coastal Wetland Monitoring Program (CWMP) marshbird surveys,
#     same 10-min protocol as the atlas marshbird surveys
#   - Atlas-2 owl surveys: Central Owl and Eastern Screech-Owl protocols, plus
#     a few general atlassing checklists (silent listening)
# Per the coordinators these match existing atlas protocols, so they reuse the
# existing Survey_Type labels (no new intercepts). Atlas is assigned from year.
# Several rows per survey x species are expected; build_count_matrix() sums
# them, because rows from one survey share a survey_id.

# protocol_id -> Survey_Type. Labels must match SPECIAL_SURVEY_TYPES in 06.
# 132/135/147 are the ONATLAS3SS codes, 36 the ONOWLS Central Owl code. If the
# file uses other codes, the check below stops and lists them: add them here,
# or to MANUAL_DROP_PROTOCOLS.
MANUAL_PROTOCOL_LOOKUP <- c(
  "132" = "Eastern Screech-Owl Survey",
  "135" = "Central Ontario Owls",
  "36"  = "Central Ontario Owls",
  "147" = "Marshbird Survey"
)

# protocol_ids deliberately excluded:
#   95 (NORAC): the Atlas-2 general atlassing checklists (silent listening),
#   119 rows in the Dec 2026 file. Atlas-2 has no checklist data elsewhere and
#   the checklist model terms are OBBA3-only (see 06).
MANUAL_DROP_PROTOCOLS <- c("95")

# In this file, marshbird counts are in ObservationCount2, not ObservationCount.
# TRUE copies ObservationCount2 into ObservationCount for Marshbird Survey rows.
# Checked Dec 2026 on surveys present in both sources: the file's
# ObservationCount2 matched the NatureCounts ObservationCount for ~90% of
# species records (vs ~26% for NatureCounts ObservationCount2), so the
# NatureCounts marshbird blocks correctly use ObservationCount.
MANUAL_MARSHBIRD_COUNT_IN_COUNT2 <- TRUE

manual_path <- require_inputs("manual_special")$manual_special

MANUAL_raw <- readxl::read_xlsx(path = manual_path, guess_max = 100000) %>%
  as.data.frame() %>%
  select(where(~ sum(!is.na(.x)) > 0))

# --- Dates and start times ---
# Excel may store dates/times as date-time cells; convert to the text date and
# fractional hours that the NatureCounts blocks use.
if ("ObservationDate" %in% names(MANUAL_raw) &&
    inherits(MANUAL_raw$ObservationDate, c("POSIXct", "Date"))) {
  MANUAL_raw$ObservationDate <- format(MANUAL_raw$ObservationDate, "%Y-%m-%d")
}
if (inherits(MANUAL_raw$TimeObservationsStarted, "POSIXct")) {
  start_time <- MANUAL_raw$TimeObservationsStarted
  MANUAL_raw$TimeObservationsStarted <- hour(start_time) + minute(start_time) / 60 +
    second(start_time) / 3600
}
MANUAL_raw$ObservationDate <- format(make_survey_date(MANUAL_raw), "%Y-%m-%d")

MANUAL_raw <- MANUAL_raw %>%
  mutate(
    Date_Time = make_datetime_from_frac_hours(
      ymd(ObservationDate), as.numeric(TimeObservationsStarted), tz = "UTC"
    ),
    survey_year_local = year(Date_Time),
    Project_Name = case_when(
      survey_year_local %in% OBBA2_YEARS ~ "OBBA2",
      survey_year_local %in% OBBA3_YEARS ~ "OBBA3",
      .default = NA_character_
    ),
    Data_Source    = "Atlas coordinators (manual file)",
    Special_Survey = "Special",
    protocol_key   = as.character(protocol_id),
    Survey_Type    = unname(MANUAL_PROTOCOL_LOOKUP[protocol_key])
  )

# --- Every protocol must be mapped or deliberately dropped ---
unmapped <- MANUAL_raw %>%
  filter(is.na(Survey_Type), !protocol_key %in% MANUAL_DROP_PROTOCOLS) %>%
  count(protocol_id, across(any_of(c("ProtocolCode", "collection"))))
if (nrow(unmapped) > 0) {
  print(unmapped)
  stop("Manual special-survey file has protocol(s) not in MANUAL_PROTOCOL_LOOKUP ",
       "or MANUAL_DROP_PROTOCOLS (listed above).", call. = FALSE)
}

# --- Report, then drop, rows outside both atlas windows or protocols excluded ---
message("Manual file: dropping ",
        sum(MANUAL_raw$protocol_key %in% MANUAL_DROP_PROTOCOLS), " rows from excluded protocols and ",
        sum(is.na(MANUAL_raw$Project_Name)), " rows outside the atlas years (or undated).")

MANUAL_SS <- MANUAL_raw %>%
  filter(!is.na(Survey_Type), !is.na(Project_Name)) %>%
  mutate(across(c(DecimalLatitude, DecimalLongitude, DurationInHours,
                  species_id, ObservationCount), as.numeric))

if (MANUAL_MARSHBIRD_COUNT_IN_COUNT2) {
  is_marsh <- MANUAL_SS$Survey_Type == "Marshbird Survey"
  MANUAL_SS$ObservationCount[is_marsh] <- as.numeric(MANUAL_SS$ObservationCount2[is_marsh])
}

MANUAL_SS <- MANUAL_SS %>%
  select(-protocol_key, -survey_year_local) %>%
  dplyr::relocate(
    Data_Source, Project_Name, Survey_Type, Special_Survey,
    DecimalLatitude, DecimalLongitude, Date_Time, DurationInHours,
    species_id, ObservationCount
  ) %>%
  recode_noobs()

print(table(Atlas = MANUAL_SS$Project_Name, Survey_Type = MANUAL_SS$Survey_Type))

# --- Match column types to the NatureCounts tables ---
# read_xlsx() guesses types (e.g. numeric where NatureCounts gives text), which
# would make bind_rows() fail. Copy each shared column's type from the first
# NatureCounts atlas table that has it. The BBS table (a different download
# with the "core" field set) gets the same treatment.
nc_tables <- list(NC_OBBA3_PC, NC_OBBA2_PC, NC_OBBA3_CL, NC_OBBA3_SS,
                  NC_OBBA3_OWLS, NC_OBBA3_NIGHTJAR, NC_OBBA3_MM, NC_OBBA2_OWLS)
MANUAL_SS <- match_column_types(df = MANUAL_SS, reference_tables = nc_tables)
NC_BBS    <- match_column_types(df = NC_BBS,    reference_tables = nc_tables)

# NOTE: some of these surveys are also on NatureCounts (Dec 2026: ~185 OBBA3
# marshbird surveys, about 80% of their species records with identical counts,
# plus some CWMP surveys also entered as atlas point counts). Both copies are
# kept here; 06 resolves them with all other duplicates ("Remove duplicate
# surveys" in 06_filter_and_finalize_surveys.R).

# ------------------------------------------------------------
# Combine atlases and basic cleaning
# ------------------------------------------------------------

# NOTE: the longitude filter removes obvious data errors (e.g. missing sign).
# A stricter within-boundary spatial filter happens later in the pipeline.
# Source_Table records which table each row came from. It is part of survey_id
# and is saved in the survey table, so copies of one survey stored in two
# tables stay separate here; 06 decides which copy to keep (see "Remove
# duplicate surveys" in 06_filter_and_finalize_surveys.R).
NC_long <- bind_rows(
  NC_OBBA3_PC       = NC_OBBA3_PC,       NC_OBBA2_PC   = NC_OBBA2_PC,
  NC_OBBA3_CL       = NC_OBBA3_CL,       NC_OBBA3_SS   = NC_OBBA3_SS,
  NC_OBBA3_OWLS     = NC_OBBA3_OWLS,     NC_OBBA3_NIGHTJAR = NC_OBBA3_NIGHTJAR,
  NC_OBBA3_MM       = NC_OBBA3_MM,       NC_OBBA2_OWLS = NC_OBBA2_OWLS,
  MANUAL_SS         = MANUAL_SS,         NC_BBS        = NC_BBS,
  .id = "Source_Table"
)

# ------------------------------------------------------------
# QA: whole surveys removed by the row filter below (report only)
# ------------------------------------------------------------
# The filter below keeps only rows with a location, a date, a species_id and an
# ObservationCount. A survey whose rows ALL fail it disappears from the
# pipeline. That is expected for unusable records (no location or date), but it
# would wrongly remove:
#   - genuine zero-detection surveys whose "nothing detected" row has no
#     species_id and was not recoded by recode_noobs() (only the special-survey
#     blocks call it; NoObservations == "NoObs" flags such rows);
#   - surveys whose only records have a species but no numeric count (e.g. "X",
#     which as.numeric() turns into NA).
# This report counts such surveys by source table and survey type. Nothing is
# changed here.

has_noobs_col <- "NoObservations" %in% names(NC_long)

# Date_Time = calendar date + start time, so a missing START TIME alone makes
# Date_Time NA. The calendar date is rebuilt separately here so the report can
# tell "no date" from "date but no start time".
qa_survey_date <- suppressWarnings(make_survey_date(NC_long))
qa_rows <- NC_long %>%
  mutate(
    survey_date   = qa_survey_date,
    qa_survey_key = paste(Source_Table, Project_Name, round(DecimalLatitude, 6),
                          round(DecimalLongitude, 6), survey_date,
                          TimeObservationsStarted, Survey_Type),
    has_location  = !is.na(DecimalLatitude) & !is.na(DecimalLongitude),
    location_ok   = has_location & DecimalLongitude < -60 & DecimalLatitude < 60,
    has_date      = !is.na(survey_date),
    has_time      = !is.na(Date_Time),
    has_species   = !is.na(species_id),
    has_count     = !is.na(ObservationCount),
    row_kept      = location_ok & has_time & has_species & has_count,
    flagged_noobs = if (has_noobs_col) NoObservations %in% "NoObs" else FALSE
  )

# --- Surveys removed entirely, with the first reason that applies ---
qa_lost_surveys <- qa_rows %>%
  group_by(Source_Table, Survey_Type, qa_survey_key) %>%
  summarise(
    survives       = any(row_kept),
    no_location    = !any(has_location),
    bad_location   = !any(location_ok),
    no_date        = !any(has_date),
    no_time        = !any(has_time),
    no_species     = !any(has_species),
    any_noobs_flag = any(flagged_noobs),
    .groups = "drop"
  ) %>%
  filter(!survives) %>%
  mutate(reason = case_when(
    no_location  ~ "no location",
    bad_location ~ "location out of range",
    no_date      ~ "no date",
    no_time      ~ "date but no start time",
    no_species   ~ "no species_id on any row",
    TRUE         ~ "species present but no numeric count (e.g. 'X')"
  ))

message("QA: ", nrow(qa_lost_surveys), " surveys are removed entirely by the row filter ",
        "(", sum(qa_lost_surveys$any_noobs_flag), " of them carry a NoObs flag).")
if (nrow(qa_lost_surveys) > 0) {
  print(as.data.frame(
    qa_lost_surveys %>%
      group_by(Source_Table, Survey_Type, reason) %>%
      summarise(n_surveys_lost = n(), n_with_noobs_flag = sum(any_noobs_flag), .groups = "drop") %>%
      arrange(desc(n_surveys_lost))
  ))
}

# --- Uncounted records dropped from surveys that are otherwise kept ---
# A species recorded without a numeric count (e.g. "X") on a survey that is
# kept becomes an apparent ABSENCE (count 0) for that species on that survey.
qa_partial <- qa_rows %>%
  filter(location_ok, has_time, has_species, !has_count) %>%
  filter(qa_survey_key %in% qa_rows$qa_survey_key[qa_rows$row_kept]) %>%
  group_by(Source_Table, Survey_Type) %>%
  summarise(
    n_surveys_affected   = n_distinct(qa_survey_key),
    n_records_uncounted  = n(),
    .groups = "drop"
  ) %>%
  arrange(desc(n_records_uncounted))

message("QA: ", sum(qa_partial$n_records_uncounted), " species records without a numeric ",
        "count are dropped from ", sum(qa_partial$n_surveys_affected),
        " surveys that are otherwise kept (those species read as 0 there).")
if (nrow(qa_partial) > 0) print(as.data.frame(qa_partial))
rm(qa_rows, qa_survey_date)

# ------------------------------------------------------------
# Species recorded without a count, per survey (saved for 06)
# ------------------------------------------------------------
# The row filter below removes species records with no numeric count. On a
# survey that is otherwise kept, such a species would then read as 0 (absent)
# although it was recorded. Count them per survey here, before they are
# removed, so 06 can drop those surveys (N_Uncounted_Species > 0). Dec 2026:
# ~7,300 OBBA3 checklists have some counted and some uncounted species
# (uncounted records carry a breeding-evidence code but no count).
# The key is built exactly like survey_id below (make_survey_id() rounds the
# coordinates to 6 decimals itself).
uncounted_by_survey <- NC_long %>%
  filter(!is.na(species_id), is.na(ObservationCount)) %>%
  mutate(survey_id = make_survey_id(source_table = Source_Table, project_name = Project_Name,
                                    lat = DecimalLatitude, lon = DecimalLongitude,
                                    date_time = Date_Time, survey_type = Survey_Type)) %>%
  group_by(survey_id) %>%
  summarise(N_Uncounted_Species = n_distinct(species_id), .groups = "drop")

NC_long <- NC_long %>%
  filter(
    !is.na(DecimalLatitude), !is.na(DecimalLongitude),
    DecimalLongitude < -60, DecimalLatitude < 60,
    !is.na(species_id), !is.na(ObservationCount), !is.na(Date_Time)
  ) %>%
  rename(Latitude = DecimalLatitude, Longitude = DecimalLongitude) %>%
  mutate(
    # Enforce stable ID construction across reruns/adaptations.
    Latitude  = round(Latitude, 6),
    Longitude = round(Longitude, 6),
    Survey_Duration_Minutes = round(DurationInHours * 60),
    Max_Distance_Metres     = Inf,
    survey_id = make_survey_id(source_table = Source_Table, project_name = Project_Name,
                               lat = Latitude, lon = Longitude,
                               date_time = Date_Time, survey_type = Survey_Type)
  )

# ------------------------------------------------------------
# Fix species_id discrepancies within/between atlases (lump synonyms/subspecies)
# ------------------------------------------------------------

# Common (40919), Hoary (20400) and Redpolls (45264) -> lump to 45264.
NC_long$species_id[NC_long$species_id %in% c(40919, 20400, 45264)] <- 45264
# Northern Flicker auratus/luteus (10470) -> Colaptes auratus (48798).
NC_long$species_id[NC_long$species_id %in% c(10470, 48798)] <- 48798
# Common/Wilson's Snipe (4940, 4950) -> 4950.
NC_long$species_id[NC_long$species_id %in% c(4940, 4950)] <- 4950
# Yellow-rumped Warbler coronata (16620) -> YRWA (16610).
NC_long$species_id[NC_long$species_id %in% c(16620, 16610)] <- 16610
# Red-winged Blackbird listed under two ids (40876 not in the NC species table).
NC_long$species_id[NC_long$species_id %in% c(40876, 19530)] <- 19530
# Winter Wren (14830, 40702) -> 40702.
NC_long$species_id[NC_long$species_id %in% c(14830, 40702)] <- 40702

# ------------------------------------------------------------
# Optional QA: flag species with large cross-atlas differences
# ------------------------------------------------------------
# Extreme OBBA2-vs-OBBA3 differences can indicate species_id mislabelling
# between atlases; this print-out informs the manual lumping above. It does not
# feed any saved output, so it can be commented out for non-interactive runs.

large_differences <- NC_long %>%
  left_join(unique(all_species[, c("species_id", "species_scientific_name")]), by = "species_id") %>%
  group_by(species_id, Project_Name) %>%
  summarize(sum_count = sum(ObservationCount, na.rm = TRUE), .groups = "drop") %>%
  pivot_wider(names_from = Project_Name, values_from = sum_count, values_fill = 0) %>%
  mutate(
    total    = OBBA2 + OBBA3,
    log_fold = log((OBBA3 + 1) / (OBBA2 + 1))
  ) %>%
  left_join(unique(all_species[, c("species_id", "species_scientific_name")]), by = "species_id") %>%
  filter(total >= 100, abs(log_fold) >= abs(log(0.7))) %>%
  arrange(desc(total)) %>%
  left_join(english_lookup, by = "species_id")

print(as.data.frame(large_differences))

# ------------------------------------------------------------
# Survey-level table
# ------------------------------------------------------------
# One row per survey, carrying EVERY survey-level column from the downloads
# (not a hand-picked subset), so a new filter in 06 does not require rerunning
# 02 and 05. 05 and 06 keep all columns they receive.
#
# Record-level columns, which differ between the species records of one survey
# (species, taxonomy, counts, breeding codes, record identifiers), are left out:
# they belong to the count matrix / breeding_evidence_records.rds, and a single
# survey-level value would be arbitrary. Every other column takes its value from
# the survey's first record. Add a column to RECORD_LEVEL_COLUMNS to drop it.

RECORD_LEVEL_COLUMNS <- c(
  # Record identifiers and edit history
  "record_id", "GlobalUniqueIdentifier", "CatalogNumber", "DateLastModified",
  "LastModifiedAction",
  # Species and taxonomy
  "species_id", "ScientificName", "CommonName", "SpeciesCode", "TaxonConceptID",
  "HigherTaxon", "Kingdom", "Phylum", "Class", "OrderTaxon", "Family", "Genus",
  "SpecificEpithet", "InfraspecificRank", "InfraspecificEpithet",
  "ScientificNameAuthor", "IdentificationQualifier",
  "TaxonomicAuthorityAuthors", "TaxonomicAuthorityVersion", "TaxonomicAuthorityYear",
  # Counts, breeding evidence and per-record details
  "ObservationCount", "BreedingBirdAtlasCode", "breeding_rank", "NoObservations",
  "Sex", "LifeStage", "ImageURL", "RelatedInformation"
)
record_level_patterns <- "^ObservationCount[0-9]+$|^ObservationDescriptor[0-9]*$"

survey_columns <- names(NC_long)[!names(NC_long) %in% RECORD_LEVEL_COLUMNS &
                                   !grepl(record_level_patterns, names(NC_long))]

# First record of each survey (same values summarise(first()) gave before).
survey_info <- NC_long[!duplicated(NC_long$survey_id), survey_columns]

# Duration: median over the survey's records, as before (guards against a
# record with a different duration).
duration_by_survey <- NC_long %>%
  group_by(survey_id) %>%
  summarise(DurationInHours = median(DurationInHours, na.rm = TRUE), .groups = "drop")
survey_info$DurationInHours <- duration_by_survey$DurationInHours[
  match(survey_info$survey_id, duration_by_survey$survey_id)]
survey_info$Survey_Duration_Minutes <- round(survey_info$DurationInHours * 60)

survey_info <- survey_info %>%
  dplyr::relocate(survey_id, Source_Table, Project_Name, Data_Source, Survey_Type,
                  Special_Survey, Latitude, Longitude, Date_Time, DurationInHours,
                  Survey_Duration_Minutes) %>%
  # Species recorded without a count (see "Species recorded without a count"
  # above); 0 where every recorded species was counted.
  left_join(uncounted_by_survey, by = "survey_id") %>%
  mutate(N_Uncounted_Species = coalesce(N_Uncounted_Species, 0L)) %>%
  st_as_sf(coords = c("Longitude", "Latitude"), crs = 4326, remove = FALSE)

message("Survey table: ", nrow(survey_info), " surveys x ", ncol(survey_info), " columns.")
rm(duration_by_survey)

# ------------------------------------------------------------
# Survey x species count matrix
# ------------------------------------------------------------
# Retains ALL species (point counts, checklists and special surveys together).
# No species subsetting here; downstream scripts narrow by survey type / species.

count_matrix <- build_count_matrix(
  NC_long,
  survey_id_col = "survey_id",
  species_col   = "species_id",
  count_col     = "ObservationCount"
)

# ------------------------------------------------------------
# CRS transform
# ------------------------------------------------------------

survey_info <- survey_info %>%
  mutate(Atlas = Project_Name) %>%
  st_transform(crs_aea_km) %>%
  relocate(geometry, .after = last_col())

# ------------------------------------------------------------
# CRITICAL: enforce identical row order between survey_info and count_matrix
# ------------------------------------------------------------
# survey_info rows come from group_by(survey_id) %>% summarise() (dplyr's group
# ordering, C locale in dplyr >= 1.1), while count_matrix rownames come from
# build_count_matrix()'s sort(unique(survey_id)) (base sort() under LC_COLLATE).
# Those two ordering engines DISAGREE on a non-C locale, so the same set of
# surveys can be held in DIFFERENT row orders. 05 and 06 re-key by survey_id
# before using the counts, but the saved pair is kept aligned here so any
# positional use of it is also safe. Re-key count_matrix into survey_info's
# order and assert it.

stopifnot(
  length(unique(NC_long$survey_id)) == nrow(survey_info),
  length(unique(rownames(count_matrix))) == nrow(survey_info),
  setequal(rownames(count_matrix), survey_info$survey_id),
  anyDuplicated(survey_info$survey_id)  == 0,
  anyDuplicated(rownames(count_matrix)) == 0
)
count_matrix <- count_matrix[survey_info$survey_id, , drop = FALSE]
stopifnot(identical(rownames(count_matrix), survey_info$survey_id))

# ------------------------------------------------------------
# Save outputs
# ------------------------------------------------------------

dir.create(file.path(paths$data_clean, "surveys"),  recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(paths$data_clean, "metadata"), recursive = TRUE, showWarnings = FALSE)

saveRDS(survey_info,  file.path(paths$data_clean, "surveys",  "surveys_raw.rds"))
saveRDS(count_matrix, file.path(paths$data_clean, "surveys",  "count_matrix_raw.rds"))
saveRDS(all_species,  file.path(paths$data_clean, "metadata", "species_list.rds"))

# Record-level breeding evidence codes, one row per species record (after the
# species lumping above, so species_id matches the count-matrix columns). The
# count matrix holds ALL detections; 06 uses this table to remove individuals
# without breeding evidence (see "Breeding evidence" in 06), so that rule can be
# changed without rerunning 02-05. Only tables that carry breeding codes are
# kept; "nothing detected" rows (species_id 0) are left out.
breeding_records <- NC_long %>%
  filter(Source_Table %in% c("NC_OBBA3_PC", "NC_OBBA3_CL", "MANUAL_SS"), species_id != 0) %>%
  transmute(survey_id, Source_Table, species_id, ObservationCount, BreedingBirdAtlasCode) %>%
  as.data.frame()
saveRDS(breeding_records, file.path(paths$data_clean, "surveys", "breeding_evidence_records.rds"))

message("02_load_format_all_data.R complete.")
