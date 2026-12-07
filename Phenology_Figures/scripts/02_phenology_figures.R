# Generate Atlas-3 phenology figures #
# Author: Sarah Mueller
# Last updated: Dec 7, 2026

# NOTES:
# NU not included as a breeding code (dates do not indicate active breeding)
# observations > 30 days from the next observation in their breeding category
#   are considered outliers and can optionally be dropped from figures
# BCR-breeding category combos with only one observation date are dropped from figures

# Run script 01 to download Atlas database

# Set-up -----------------

# load packages
library(sf)
library(tidyverse)
library(cowplot)
library(ggh4x)

# Settings -------------

# define CRS for Atlas geospatial operations
nad83 <- 4269

# color palette for figures
code_colors <- viridis::viridis_pal(begin = 0.2,
                                    option = "D")(4)

##### Paths -------------

# raw data
data_dir <- Sys.getenv("ONTARIO_ATLAS_DATA", unset = "")

# stored NatureCounts download
nc_data_dir <- Sys.getenv("NC_DATA", unset = "")

# output figures
output_dir <- Sys.getenv("OUTPUT_DIR", unset = "")

# create the directory if it doesn't exist already
if (!dir.exists(output_dir)) dir.create(output_dir)

##### Atlas-3 codes ------------

# See https://www.birdsontario.org/breeding-codes/

# Simplified codes for phenology figures:
# Observed: X
# Likely breeding: H, S, M, P, T, D
# Nesting: V, A, B, N, NB, DD, AE, FS, CF, NE, NY
#   Nest with eggs: NE
#   Nest with young: NY, FS
# Fledged: FY

observed_codes <- "X"
likely_codes <- c("H", "S", "M", "P", "T", "D")
nesting_codes <- c("V", "A", "B", "N", "NB", "DD", "AE", "FS", "CF", "NE", "NY")
egg_codes <- "NE"
young_codes <- c("NY", "FS")
fledged_codes <- "FY"

# Helper functions -----------

# min/max functions that return NA (not Inf and a warning) when every value in a group is NA
safe_min <- function(x) if (all(is.na(x))) NA_real_ else min(x, na.rm = TRUE)
safe_max <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

# Read in data -------------------

# Atlas-3 data
atlas3_complete <- readRDS(paste0(nc_data_dir, "atlas3_complete.rds"))

# Atlas squares with BCRs
atlas_squares <- read_sf(paste0(data_dir, "atlas_squares_complete_with_BCR/atlas_squares_with_bcr.shp"))

# Atlas-3 species list
species_list <- read_csv(paste0(data_dir, "atlas3_specieslist.csv"))

# Prep data ------------------------------------

# Prepare for plotting
# 1) Make a simplified breeding code
# 2) Make a nest stage variable (nest with eggs or young)
# 3) Drop records with no simplified code (no code or coded as NU)
# 4) Join BCR numbers by UTM square ID
# 5) Lump and shorten BCRs for display
phenology_data <- atlas3_complete %>% 
  mutate(
    # 1) simple breeding code
    simple_code = factor(
      case_when(
        breeding_bird_atlas_code %in% observed_codes ~ "Observed",
        breeding_bird_atlas_code %in% likely_codes ~ "Likely",
        breeding_bird_atlas_code %in% nesting_codes ~ "Nesting",
        breeding_bird_atlas_code %in% fledged_codes ~ "Fledged",
        TRUE ~ NA_character_),
      # assign ordered levels
      levels = c("Observed", "Likely", "Nesting", "Fledged")),
    # 2) nest stage 
    nest_stage = case_when(
      breeding_bird_atlas_code %in% egg_codes ~ "Eggs",
      breeding_bird_atlas_code %in% young_codes ~ "Young",
      TRUE ~ NA
    ),
    # make survey date date type and get day of year
    survey_date = ymd(observation_date),
    day_of_year = yday(survey_date)) %>%
  # 3) drop records with no breeding code
  drop_na(simple_code) %>%
  # 4) join BCR numbers 
  # first fix some wrong UTM square IDs in the Atlas data
  mutate(utm_square = case_when(
    utm_square == "16THR78" ~ "17TML17",
    utm_square == "16THS73" ~ "17TMM12",
    utm_square == "45UZS98" ~ "15UWS26",
    TRUE ~ utm_square
  )) %>%
  # then join
  left_join(st_drop_geometry(atlas_squares),
            by = "utm_square") %>%
  # 5) shorten BCR names, lump the two Boreal Softwood regions, and order for display
  mutate(bcr_name = factor(
    case_when(
      bcr_name %in% c("Boreal Softwood Shield East", "Boreal Softwood Shield West") ~ "Boreal Softwood",
      bcr_name == "Lower Great Lakes / St. Lawrence Plain" ~ "Lower Great Lakes",
      bcr_name == "Boreal Hardwood Transition" ~ "Temperate Mixed",
      TRUE ~ bcr_name
    ),
    levels = c("Lower Great Lakes",
               "Temperate Mixed",
               "Boreal Softwood",
               "Hudson Plains")))

# Function to generate phenology figures ----------------

# Arguments:
# 1) scientific_name
# 2) df = phenology dataframe
# 3) include_outliers = logical, whether to include dates > 30 days away from 
#                       the next closest observation in the breeding code category
# 4) palette = colour palette 
generate_phenology_figure <- function(species_name, 
                                      df = phenology_data, 
                                      include_outliers = c(TRUE, FALSE),
                                      palette = code_colors){
  
  # Return NULL with warning if species is not in dataset
  if(!species_name %in% df$scientific_name){
    warning("Species name as entered not in Atlas dataset: ", species_name)
    return(NULL)
  } 
  
  # Filter and prepare Atlas data for the focal species
  species_data <- df %>%
    filter(scientific_name == species_name) %>%
    # normalize all dates to same reference year for plotting
    mutate(survey_date2 = make_date(year = 2021,
                                    month = survey_month,
                                    day = survey_day)) %>%
    # fix error that turns survey date "2024-02-28" into Feb 29
    mutate(survey_date2 = as.Date(ifelse(survey_date == "2024-02-28",
                                         make_date(year = 2021,
                                                   month = 2,
                                                   day = 28),
                                         survey_date2),
                                  origin = "1970-01-01")) %>%
    # rename new survey date column and drop original
    select(-survey_date) %>%
    rename(survey_date = survey_date2) %>%
    # drop breeding code-BCR combos that have data on only one date
    group_by(simple_code, bcr_number) %>%
    mutate(n_dates = length(unique(survey_date))) %>% # number of obs dates in the code-bcr group
    filter(n_dates > 1) %>%
    ungroup()
  
  # Find outlier dates 
  # outlier if:
  # 1) the distance to the next record is > 30 and it's earlier than 
  #    the mean date for the group (early outlier)
  # 2) the distance to the previous record is > 30 and it's later than 
  #    the mean date for the group (late outlier)
  outlier_dates <- species_data %>%
    group_by(simple_code) %>%
    arrange(survey_date, .by_group = TRUE) %>%
    # Calculate distance to nearest neighboring observation
    mutate(dist_prev = as.numeric(survey_date - lag(survey_date)),
           dist_next = as.numeric(lead(survey_date) - survey_date)) %>%
    # Check for outlying dates
    mutate(# get the mean date for the group
      mean_date = mean(survey_date),
      outlier_date = if_else((dist_next > 30 & survey_date < mean_date) |
                               (dist_prev > 30 & survey_date > mean_date),
                             survey_date,
                             NA)) %>%
    drop_na(outlier_date) %>%
    pull(outlier_date) %>%
    unique()
  
  # if not including outliers, remove outlying dates
  if(!include_outliers){
    species_data <- species_data %>%
      filter(!survey_date %in% outlier_dates)
  }
  
  # Warn and return NULL if species has no usable data after filtering
  if(nrow(species_data) == 0){
    warning(species_name, " has no usable data after filtering")
    return(NULL)
  } 
    
  # Calculate mean and SD dates of nests with eggs and young
  species_summary <- species_data %>%
    drop_na(nest_stage) %>%
    group_by(bcr_name, nest_stage, simple_code) %>%
    summarize(sd = sd(survey_date),
              survey_date = mean(survey_date),
              n = n(),
              .groups = "drop") 
  
  # sample size and date summary
  sample_summary <- species_data %>%
    group_by(bcr_name, simple_code) %>%
    summarize(n_obs = n(),
              max_date = safe_max(survey_date),
              min_date = safe_min(survey_date),
              .groups = "drop") %>%
    mutate(max_date_all = safe_max(max_date),
           min_date_all = safe_min(min_date)) %>%
    # drop groups with n_obs = 1 (not plotted) 
    filter(n_obs > 1)
  
  # Calculate space for sample size label
  v_adj <- -0.8
  label_frac <- 0.2 # fraction of the date range reserved for labels
  
  min_date <- sample_summary$min_date_all[1]
  max_date <- sample_summary$max_date_all[1]
  date_range <- as.numeric(max_date - min_date)
  label_pad <- ceiling(date_range * label_frac) # days of blank space, scales with range
  label_gap <- ceiling(date_range * 0.01) # small gap between data and labels
  
  # Generate plot
  species_plot <- ggplot(species_data,
                         aes(survey_date, 
                             bcr_name, 
                             fill = simple_code)) +
    geom_violin(color = NA) +
    geom_pointrange(data = species_summary, 
                    aes(xmin = survey_date - sd,
                        xmax = survey_date + sd,
                        shape = nest_stage),
                    position = position_dodge(width = 0.75),
                    color = "black",
                    size = 0.5) +
    scale_x_date(date_labels = "%b %d",
                 limits = c(min_date, max_date + label_pad),
                 expand = c(0,0)) +
    facet_wrap2(~simple_code, 
                ncol = 1,
                drop = FALSE,
                strip.position = "right",
                strip = strip_themed(background_y = elem_list_rect(fill = code_colors),
                                     text_y = elem_list_text(color = c("white", "white", "black", "black")))) +
    scale_fill_manual(values = code_colors, drop = FALSE) +
    guides(fill = "none") +
    labs(shape = "Nest stage",
         x = "Date") +
    theme_cowplot() +
    theme(axis.title.y = element_blank(),
          legend.position = "bottom",
          legend.justification = "right") +
    # add sample size annotations
    geom_text(data = sample_summary,
              aes(x = max_date + label_gap,
                  y = bcr_name,
                  label = paste0("n = ", n_obs), 
                  vjust = v_adj),
              hjust = 0,
              inherit.aes = F,
              size = 3.5) 
  
  return(species_plot)
  
}

# Generate and save figures for all species -----------------

# loop through the species account list and generate and save figures
for(i in seq_len(nrow(species_list))){
  
  # get the scientific name of species i
  species_i <- species_list$ScientificName[i]
  
  # only attempt species that are in the phenology dataset used for modelling
  if(!species_i %in% phenology_data$scientific_name) next
  
  # one failure shouldn't kill the whole run
  phenology_fig <- tryCatch(
    generate_phenology_figure(species_i, include_outliers = FALSE),
    error = function(e){
      message("FAILED: ", species_i, " - ", conditionMessage(e))
      NULL
    }
  )

  # if the figure exists, save it
  if(!is.null(phenology_fig)){
  
    # file path
    fig_path <- paste0(output_dir, 
                       str_replace_all(species_list$CommonName[i], " |'", ""),
                       "_phenology_figure.png")
    
    # save the file
    ggsave(fig_path,
           height = 7,
           width = 6,
           bg = "white")
  }
}

