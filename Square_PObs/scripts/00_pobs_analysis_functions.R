# Functions for PObs analysis #
# Author: Sarah Mueller
# Last updated: Dec 2, 2026

# Functions:
# 1) get_species_data returns a subset of data for one species for the analysis
# 2) fit_species_model_auto fits model with appropriate terms for a species
# 3) predict_20h genenerates model predictions at 20 h effort
#       returns list(prediction table, ggplot, model)
# 4) save_species_plot saves model and species prediction plot 
#       returns prediction table


# Get the subset of data for a species --------------

# Filters applied for data subset, in order:
#   1. drop outliers in total effort hours ( > mean + 4 SD)
#   2. drop BCRs with 0 detections
#   3. drop Atlas periods with 0 detections
#   4. drop BCR-Atlas period combinations with fewer than 2 detections
# Returns NULL (with a warning) if the species is not in the dataset
get_species_data <- function(species_name, 
                             df = all_data_model_sub) {
  
  # Return NULL with warning if species is not in dataset
  if(!species_name %in% df$scientific_name){
    warning("Species name as entered not in Atlas dataset: ", species_name)
    return(NULL)
  } 
  
  # get data for only the focal species
  species_df <- df %>%
    filter(scientific_name == species_name)
  
  # if the species is warbling vireo, drop BCR 74
  if(species_name == "Vireo gilvus"){
    species_df <- species_df %>%
      filter(!bcr_number == "74")
  }
  
  # apply data filters
  species_df %>%
    # drop square-atlasser-year records with outlying total effort hours
    filter(total_hours_rounded <= (mean(total_hours_rounded) + 4 * sd(total_hours_rounded))) %>%
    # drop BCRs with 0 detections
    group_by(bcr_number) %>%
    filter(sum(detected) > 0) %>%
    ungroup() %>%
    # drop Atlas periods with 0 detections
    group_by(atlas_period) %>%
    filter(sum(detected) > 0) %>%
    ungroup() %>%
    # drop BCR-Atlas combinations with fewer than 2 detections
    group_by(bcr_number, atlas_period) %>%
    filter(sum(detected) > 1) %>%
    ungroup() %>%
    # factor versions of variables used in models
    mutate(atlasser_id.f = factor(collector_number),
           square_id.f = factor(utm_square),
           bcr.f = droplevels(factor(bcr_number, levels = bcr_number_order)),
           atlas_period.f = factor(atlas_period)) 
}

# Functions to fit and check model -------------

# Logistic regression

# Response: binary, species detected or not in a square-year
# Fixed effects:
#   BCR
#   Atlas period
#   BCR x atlas period
#   Log effort
#   Habitat covariates
# Random effects:
#   Atlasser ID (intercept)
#   Square (intercept)

# fit full model with BCR x Atlas period interaction
fit_species_model <- function(species_data){
  
  glmmTMB(detected ~ bcr.f*atlas_period.f + log_effort_rounded + 
            ilr1 + ilr2 + ilr3 + ilr4 +
            (1|atlasser_id.f) + (1|square_id.f),
          family = binomial,
          data = species_data)
  
}

# fit model for species present in only one BCR (no BCR effects)
fit_species_model_noBCR <- function(species_data){
  
  glmmTMB(detected ~ atlas_period.f + log_effort_rounded + 
            ilr1 + ilr2 + ilr3 + ilr4 +
            (1|atlasser_id.f) + (1|square_id.f),
          family = binomial,
          data = species_data)
  
}

# fit model for species present in only one Atlas period (no Atlas period effects)
fit_species_model_noPeriod <- function(species_data){
  
  glmmTMB(detected ~ bcr.f + log_effort_rounded + 
            ilr1 + ilr2 + ilr3 + ilr4 +
            (1|atlasser_id.f) + (1|square_id.f),
          family = binomial,
          data = species_data)
  
}

# fit model for species present in only one Atlas period and one BCR
# (no Atlas period or BCR effects)
fit_species_model_none <- function(species_data){
  
  glmmTMB(detected ~ log_effort_rounded + 
            ilr1 + ilr2 + ilr3 + ilr4 +
            (1|atlasser_id.f) + (1|square_id.f),
          family = binomial,
          data = species_data)
  
}

# pick and fit the appropriate model based on the BCRs/Atlas periods present
fit_species_model_auto <- function(species_data){

  # whether or not to incude BCR and period
  include_bcr <- n_distinct(species_data$bcr_number) > 1
  include_period <- n_distinct(species_data$atlas_period) > 1
  
  if (include_bcr & include_period) {
    # fit model with all terms
    fit_species_model(species_data)
  } else if (!include_bcr & !include_period) {
    # fit model with no BCR and no period
    fit_species_model_none(species_data)
  } else if (!include_bcr) {
    # fit model with no BCR terms
    fit_species_model_noBCR(species_data)
  } else {
    # fit model with no Atlas period terms
    fit_species_model_noPeriod(species_data)
  }
  
}

# Predict detection probability after 20 h of effort and plot --------

# predictions generated at 20 h of effort,
# mean habitat covariate values (across the species dataset),
# and for a typical atlasser and square
# optionally, drop records with no peak-season observations

# returns list(prediction table, ggplot, model, species data)
predict_20h <- function(species_name,
                        drop_no_peak_obs = FALSE){
  
  # get species data
  species_data <- get_species_data(species_name) %>%
    mutate(bcr.f = droplevels(bcr.f))
  
  # drop records with no peak-season observations form the model, if specified
  if(drop_no_peak_obs){
    species_data <- species_data %>%
      filter(!none_in_window)
  }
  
  # if there is no data for the species, warn and return NULL
  if(is.null(species_data) || nrow(species_data) == 0){
    warning("predict_20h(): no data for this species, returning NULL")
    return(NULL)
  }
  
  # fit appropriate model for the species
  species_mod <- fit_species_model_auto(species_data)
  
  # get terms actually in model (atlas period and/or bcr)
  variable_names <- names(fixef(species_mod)$cond)
  has_bcr <- any(str_detect(variable_names, "bcr.f"))
  has_period <- any(str_detect(variable_names, "atlas_period.f"))
  
  # summarize sample size by BCR and atlas period
  species_n <- species_data %>%
    group_by(atlas_period.f, bcr.f) %>%
    summarize(n_total_obs = n(), 
              n_detections = sum(detected),
              .groups = "drop")
  
  # summarize sample size province-wide in each Atlas period
  species_n_overall <- species_n %>%
    group_by(atlas_period.f) %>%
    summarize(n_total_obs = sum(n_total_obs),
              n_detections = sum(n_detections))
  
  # define set of covariate values for predictions
  covariate_values <- list(log_effort_rounded = log(20))
  
  # function to add plotting group (BCR-level vs. range-wide) and order BCRs
  format_bcr <- function(x){
    x %>%
      mutate(grouping = factor(if_else(bcr.f == "Range-wide", "province", "bcr")),
             bcr.f = droplevels(factor(as.character(bcr.f),
                                       levels = c(bcr_number_order, "Range-wide"))))
  }
  
  # get mean ILR values across all atlas period x BCRs present in species data
  cell_vals <- mean_ilr %>%
    filter(paste(atlas_period, bcr_number) %in% paste(species_data$atlas_period, species_data$bcr_number)) %>%
    mutate(atlas_period.f = factor(atlas_period),
           bcr.f = factor(bcr_number, levels = bcr_number_order))
  
  # add the fixed effort value for prediction
  newdat <- cell_vals %>%
    mutate(log_effort_rounded = covariate_values$log_effort_rounded)
  
  # Generate logit-scale predictions
  # re.form = NA sets random effects to 0
  pred <- predict(species_mod, 
                  newdata = newdat, 
                  type = "link", 
                  re.form = NA, 
                  se.fit = TRUE)
  
  # Back-transform predictions and add BCR areas (number of squares)
  newdat <- newdat %>%
    mutate(fit = pred$fit,
           conf.low = plogis(fit - 1.96*pred$se.fit),
           conf.high = plogis(fit + 1.96*pred$se.fit),
           predicted = plogis(fit)) %>%
    left_join(n_squares, by = "bcr.f") %>%
    # join sample size by BCR and period
    left_join(species_n, by = c("atlas_period.f", "bcr.f"))

  # If the model has a BCR term, estimate range-wide PObs weighted by BCR area
  if(has_bcr) {
    
    # Design matrix and fixed-effect parameters - always has BCR, may not have period
    if(has_bcr & has_period){
      X <- model.matrix(~ bcr.f * atlas_period.f + log_effort_rounded +
                          ilr1 + ilr2 + ilr3 + ilr4,
                        data = newdat)
    } else{
      X <- model.matrix(~ bcr.f + log_effort_rounded +
                          ilr1 + ilr2 + ilr3 + ilr4,
                        data = newdat)
    }
    
    beta <- glmmTMB::fixef(species_mod)$cond
    V <- vcov(species_mod)$cond
    
    # Get any coefficients with non-finite estimates or variance
    # (from BCR x period groups with no data)
    bad <- names(beta)[!is.finite(beta)]
    
    # coefficients to keep
    keep <- setdiff(names(beta), bad)
    beta <- beta[keep]
    
    # remove "bad" coefficients
    V <- V[keep, keep, drop = FALSE]
    X <- X[, keep, drop = FALSE]
    
    # check
    stopifnot(identical(colnames(X), names(beta)))
    
    # simulate CIs from sampling distribution of the coefficients
    # take 5,000 draws of the weighted mean for a period, then take mean and quantiles to get estimate and CI
    set.seed(1)
    B <- MASS::mvrnorm(5000, beta, V)
    P <- plogis(X %*% t(B)) # matrix of predicted probabilities with one row per BCR x period and one column per simulation draw
    # P[i,j] is the predicted probability for bcr x period i under the j-th plausible set of coefficients
    
    overall_predictions <- lapply(levels(newdat$atlas_period.f), function(per){
      i <- newdat$atlas_period.f == per
      # weight = n squares in the bcr x period / n squares in all bcrs in the period
      w <- newdat$n_squares[i] / sum(newdat$n_squares[i])
      d <- colSums(w * P[i, , drop = FALSE])
      data.frame(atlas_period = per,
                 predicted = mean(d),
                 conf.low = quantile(d, 0.025),
                 conf.high = quantile(d, 0.975))
    }) %>%
      bind_rows() %>%
      mutate(atlas_period.f = factor(atlas_period),
             bcr.f = "Range-wide") %>%
      # join sample size in each period
      left_join(species_n_overall, by = "atlas_period.f")
    
    # add overall predictions to bcr-specific ones
    newdat <- bind_rows(newdat,
                        overall_predictions) 
    
  } 
  
  # add grouping variable for plotting if relevant (bcr-level vs. overall)
  species_predictions <- format_bcr(newdat) %>%
    # complete rows to make cols in plot equal width
    complete(nesting(bcr.f, grouping), atlas_period.f)
  
  # dodge constant
  dodge <- 0.7
  
  # Plot ------
  
  species_plot <- ggplot(species_predictions, aes(bcr.f, predicted, 
                                                  color = atlas_period.f,
                                                  fill = atlas_period.f)) +
    geom_col(width = 0.7,
             position = position_dodge(width = dodge),
             alpha = 0.7,
             na.rm = T) +
    geom_errorbar(aes(ymin = conf.low, ymax = conf.high),
                  position = position_dodge(width = dodge),
                  width = 0.15) +
    geom_text(aes(y = conf.high,
                  label = paste0("n = ", n_detections, "/", n_total_obs)),
              position = position_dodge(width = dodge),
              hjust = -0.1,
              color = "black",
              size = 3,
              show.legend = F,
              na.rm = T) +
    cowplot::theme_cowplot() +
    scale_color_manual(values = atlas_colors,
                       aesthetics = c("color", "fill")) +
    scale_y_continuous(expand = expansion(mult = c(0, 0.24)),
                       labels = scales::percent) +
    labs(y = "Square-level probability of observation (%)",
         x = "BCR",
         color = "",
         fill = "") +
    guides(color = guide_legend(reverse = T),
           fill = guide_legend(reverse = T)) +
    coord_flip() +
    facet_wrap(~grouping,
               ncol = 1,
               scales = "free_y",
               space = "free_y") +
    theme(strip.text = element_blank(),
          strip.background = element_blank())
  
  return(list(species_predictions, species_plot, species_mod, species_data))
  
}

# Save the model, prediction plot, and table for one species -----------

# saves model and prediction plot
# returns prediction table (or NULL if species can't be modelled)
# optionally, include only records with at least one peak season survey
save_species_plot <- function(species_name,
                              drop_no_peak = FALSE){
  
  # get data, fit model, generate predictions, and plot
  species_pred_list <- predict_20h(species_name, drop_no_peak_obs = drop_no_peak)
  
  # skip and return NULL for species with no predictions
  if(is.null(species_pred_list)){
    message("Skipping ", species_name, ": no predictions")
    return(NULL)
  }
  
  # get species data
  species_data <- species_pred_list[[4]]
  
  # get common name
  common_name <- species_data$common_name[1]
  
  # common name for file name (spaces and hyphens -> underscore, apostrophes removed)
  common_name_file <- common_name %>%
    str_replace_all("[ -]", "_") %>%
    str_remove_all("'")
  
  # flag models whose Hessian is not positive definite (unreliable SEs/CIs)
  species_model <- species_pred_list[[3]]
  if(!isTRUE(species_model$sdr$pdHess)){
    warning(species_name, ": non-positive-definite Hessian, check this model")
  }
  
  # save the model object
  save(species_model, file = file.path(model_dir, paste0(common_name_file, ".RData")))
  
  # save plot
  ggsave(species_pred_list[[2]], 
         file = file.path(final_output_dir, paste0(common_name_file, "_PObs.png")),
         bg = "white",
         height = 5.5,
         width = 7.5,
         dpi = 400)
  
  # make a table of PObs by BCR and Atlas period
  # change_from_prev is only filled in when the previous row is the immediately
  # preceding Atlas (e.g. Atlas 3 - Atlas 2); it is NA if that period is missing
  species_table <- species_pred_list[[1]] %>%
    mutate(common_name = common_name) %>%
    select(common_name, bcr.f, atlas_period.f, predicted, conf.low, conf.high, 
           n_total_obs, n_detections) %>%
    # calculate change from previous Atlas
    mutate(period_num = as.integer(str_extract(as.character(atlas_period.f), "\\d+"))) %>%
    arrange(bcr.f, period_num) %>%
    group_by(bcr.f) %>%
    mutate(change_from_prev = ifelse(period_num - lag(period_num) == 1,
                                     predicted - lag(predicted),
                                     NA_real_)) %>%
    ungroup() %>%
    select(-period_num) %>%
    mutate(bcr.f = as.character(bcr.f),
           atlas_period.f = as.character(atlas_period.f))
  
  return(species_table)
}
