library(tidyverse)
library(brms) # Load brms for Bayesian modeling
library(parallel) # Load parallel for detecting cores
library(bayesplot)
library(posterior) # To extract posterior draws for plotting
library(flextable) # Advanced, theme‑able tables (HTML, LaTeX, Word, PPT)
library(officer) # “office” file constructor (DOCX, PPTX, XLSX)

# Optimize Bayesian modeling process!
library(cmdstanr)
options(brms.backend = "cmdstanr")

# Load relevant data & model
master_data <- read_rds("fc_master_dataset.rds")
bayesian_model <- read_rds("BML_fc_recall_success_model.rds")

# Print model summary
summary(bayesian_model)

## Sanity check: Contrast coding for model factors
# Why: Marginal slope weights assume treatment coding (0 = baseline, 1 = condition).
# If contrasts differ (e.g., sum coding), marginal effect estimates will be incorrect.
contrasts(master_data$delay)
# 'delay' should use 0/1 coding: [0] = 0 (baseline), [2] = 1 (delay2)
contrasts(master_data$window)
# 'window' should use 0/1 coding: middle = 0 (baseline), offset = 1 (windowoffset)

# Summon the draws
posterior_df <- as_draws_df(bayesian_model)

################################################
#### Set desired credible interval [GLOBAL] ####
################################################
ci_level <- 0.95 # Change this to 0.90 or 0.95 as needed
# Calculate tail probabilities for the CI
lower_tail <- (1 - ci_level) / 2
upper_tail <- 1 - lower_tail

###############################
#### Delay fixed covariate ####
###############################
# Extract draws for the delay fixed-effect parameter
draws <- posterior_df[["b_delay2"]]

# Summarize
delay_summary <- tibble(
  term = "Delay",
  mean = mean(draws),
  median = median(draws),
  P_plus = mean(draws > 0),
  P_minus = mean(draws < 0),
  CrI_lower = quantile(draws, probs = lower_tail),
  CrI_upper = quantile(draws, probs = upper_tail)
)

# View
print(delay_summary)

###################################
#### ROI pair FC model effects ####
###################################
roi_pairs <- unique(master_data$roi_pair) # Use the unique ROI pair strings directly from the data
roi_pairs_split <- str_split(roi_pairs, "_") # Split each ROI pair into a list of character vectors: list(c("HC", "AT"), c("MD", "PMN"), ...)

# Function to extract and summarize posterior draws for a given term
get_pair_effect <- function(posterior_df, roi1, roi2, term, w = c(0.5, 0.5)) { # need to divide by 2 to match default 0.5/0.5 mm weights; no need if you fit sum-coded mm with `scale=FALSE`)
  (w[1] * posterior_df[[sprintf("r_mmnet1_labelnet2_label[%s,%s]", roi1, term)]] + 
     w[2] * posterior_df[[sprintf("r_mmnet1_labelnet2_label[%s,%s]", roi2, term)]]
  )
}

#------------------------------------------------------
# Define the composite-effects “terms” you want to test
#------------------------------------------------------
# Each list element is a *named numeric vector*:
# names = existing coefficient names in the model
# values = how much weight each coefficient gets in the marginal effect
# The list name (e.g. "FC_main") is what will be used as the key in ppd_summaries.
fc_terms <- list(
  fc_main = c( # FC main effect averaged over delay & window
    `fc_mc` = 1, # base FC term
    `fc_mc:delay2` = 0.5, # delay moderation (averaged over 2 delay levels)
    `fc_mc:windowoffset` = 0.5, # window moderation (averaged over 2 window levels)
    `fc_mc:delay2:windowoffset` = 0.25 # joint effect (averaged over 4 total combinations)
  ),
  fc_delay = c( # FC × delay interaction averaged over window
    `fc_mc:delay2` = 1,
    `fc_mc:delay2:windowoffset` = 0.5
  ),
  fc_window = c( # FC × window interaction averaged over delay
    `fc_mc:windowoffset` = 1,
    `fc_mc:delay2:windowoffset` = 0.5
  ),
  fc_delay_window = c( # keep the pure three-way term
    `fc_mc:delay2:windowoffset` = 1
  )
)

# Sanity check: warn if any expected fixed-effect column is absent.
# Silent absence is treated as 0, so a name mismatch would quietly
# reproduce the no-fixed-effects result (i.e., varying-slopes only).
missing <- setdiff(paste0("b_", unique(unlist(lapply(fc_terms, names)))),
                   names(posterior_df))
if (length(missing)) message("No population-level column for: ", paste(missing, collapse = ", "))

#--------------------
# P+ Summary Indices 
#--------------------
# Empty list to store results
ppd_summaries <- list()

# Loop through terms and calculate P+ for each ROI pair
for (term in names(fc_terms)) {
  
  weights <- fc_terms[[term]]
  
  ppd_summary <- purrr::map_dfr(roi_pairs_split, function(pair) {
    roi1 <- pair[1]
    roi2 <- pair[2]
    
    # --------------------------------------------------------
    # Compute a weighted linear combination of posterior draws
    # for a given ROI pair across multiple model coefficients
    # --------------------------------------------------------
    # For example, if weights = c("fc_mc" = 1, "fc_mc:delay2" = 0.5),
    # then we compute: draws = 1 * β_fc_mc + 0.5 * β_fc_mc:delay2
    # Where each β is a vector of posterior draws for the ROI pair
    
    draws <- Reduce(`+`, # Reduce() adds together the list of weighted draw vectors
                    Map( # Map() applies a function to each (coef, weight) pair
                      function(coef, w) {
                        
                        # Population-level draws for this coefficient (brms names them "b_<coef>").
                        # Returns 0 if the column isn't there, which adds harmlessly to the draws vector.
                        fx <- if (is.null(posterior_df[[paste0("b_", coef)]])) 0 else posterior_df[[paste0("b_", coef)]]
                        
                        # We multiply each posterior draws vector by its corresponding weight
                        w * (fx + get_pair_effect(posterior_df, roi1, roi2, coef)) # Full pair-level effect = population-level draws + ROI-pair deviation
                      },
                      names(weights), # First argument: the coefficient names (e.g., "fc_mc:delay2")
                      weights # Second argument: their associated weights (e.g., 0.5)
                    )
    )
    
    tibble(
      RP = paste(roi1, roi2, sep = "–"),
      roi1 = roi1,
      roi2 = roi2,
      mean = mean(draws),
      median = median(draws),
      P_plus = mean(draws > 0),
      P_minus = mean(draws < 0),
      CrI_lower = quantile(draws, probs = lower_tail),
      CrI_upper = quantile(draws, probs = upper_tail)
    )
  })
  
  # Save to list under the current term name
  ppd_summaries[[term]] <- ppd_summary
  
  ## Optional: Print summary table for given term
  # cat("\n\n==============================\n")
  # cat("Term:", term, "\n")
  # cat("==============================\n")
  # print(ppd_summary %>% arrange(desc(P_plus)))
}

# Access P+ summary table for a given term
ppd_summaries[["fc_main"]]          # main FC effect (avg over delay + window)
ppd_summaries[["fc_delay"]]         # FC × delay (avg over window)
ppd_summaries[["fc_window"]]        # FC × window (avg over delay)
ppd_summaries[["fc_delay_window"]]  # pure three-way interaction

#------------------------
# P+ Full Visualizations 
#------------------------
# Load extra packages
library(ggridges) # for stacked density ridges
library(forcats) # for easy factor re‑ordering
library(scales) # for `rescale()` used in colour scale

# Map each term to the desired title fragment
term_labels <- c(
  fc_main = "FC main effect",
  fc_delay = "FC × Delay",
  fc_window = "FC × Window",
  fc_delay_window = "FC × Delay × Window"
)

# Create an empty list to keep plots (optional, but handy)
fc_plots <- list()

###############################################################################
# CUSTOM TRANSFORMATION: 25% / 50% / 25% LEGEND SPLIT FOR P+
#
# Purpose:
# By default, the middle "uncertain" region (P+ ∈ 0.15–0.85) occupies 70% of the
# colorbar, visually compressing the informative tails. This custom transform
# redistributes the legend space to:
#   • 25% for P+ ∈ [0, 0.15]    → decent negative evidence (purple)
#   • 50% for P+ ∈ (0.15, 0.85) → ambiguous evidence (grey)
#   • 25% for P+ ∈ [0.85, 1]    → decent positive evidence (teal-yellow)
#
# This enhances visual interpretability without altering the data:
#   – the thresholds (0.15, 0.85) remain fixed
#   – color mapping and tick positions remain accurate
#   – only the visual spacing on the legend is adjusted
#
# The transform is applied via scales::trans_new() in ggplot2.
###############################################################################
compress_mid_25_50_25 <- scales::trans_new(
  name = "compress_mid_25_50_25",
  
  ## forward: real P+ --> legend coordinate (0-1)
  transform = function(x) dplyr::case_when(
    x <= 0.15 ~ x * 0.25 / 0.15, # lower 25%
    x >= 0.85 ~ 0.75 + (x - 0.85) * 0.25 / 0.15, # upper 25%
    TRUE ~ 0.25 + (x - 0.15) * 0.50 / 0.70 # middle 50%
  ),
  
  ## inverse: legend coordinate --> real P+
  inverse = function(y) dplyr::case_when(
    y <= 0.25 ~ y * 0.15 / 0.25, # back to 0-0.15
    y >= 0.75 ~ 0.85 + (y - 0.75) * 0.15 / 0.25, # back to 0.85-1
    TRUE ~ 0.15 + (y - 0.25) * 0.70 / 0.50 # back to 0.15-0.85
  ),
  
  breaks = c(0, 0.15, 0.85, 1) # keep the canonical four tick marks on the colorbar
)
###############################################################################

# Loop over each term and build the plot
for (term in names(fc_terms)) {
  
  weights <- fc_terms[[term]] 
  
  # ----- a. Gather draws & compute P+ for every ROI pair -----
  all_draws_df <- purrr::map_dfr(roi_pairs_split, function(pair) {
    roi1 <- pair[1]
    roi2 <- pair[2]
    
    # -----------------------------------------------
    # Compute a weighted linear combination of posterior draws
    # for a given ROI pair across multiple model coefficients
    # -----------------------------------------------
    # For example, if weights = c("fc_mc" = 1, "fc_mc:delay2" = 0.5),
    # then we compute: draws = 1 * β_fc_mc + 0.5 * β_fc_mc:delay2
    # Where each β is a vector of posterior draws for the ROI pair
    
    draws <- Reduce(`+`, # Reduce() adds together the list of weighted draw vectors
                    Map( # Map() applies a function to each (coef, weight) pair
                      function(coef, w) {
                        
                        # Population-level draws for this coefficient (brms names them "b_<coef>").
                        # Returns 0 if the column isn't there, which adds harmlessly to the draws vector.
                        fx <- if (is.null(posterior_df[[paste0("b_", coef)]])) 0 else posterior_df[[paste0("b_", coef)]]
                        
                        # We multiply each posterior draws vector by its corresponding weight
                        w * (fx + get_pair_effect(posterior_df, roi1, roi2, coef)) # Full pair-level effect = population-level draws + ROI-pair deviation
                      },
                      names(weights), # First argument: the coefficient names (e.g., "fc_mc:delay2")
                      weights # Second argument: their associated weights (e.g., 0.5)
                    )
    )
    
    tibble(
      RP = paste(roi1, roi2, sep = "–"),
      draw = draws + rnorm(length(draws), 0, 1e-6) # tiny jitter of identical values in the density estimation
    )
  })
  
  ppd_df <- all_draws_df %>% 
    group_by(RP) %>% 
    summarise(
      mean = mean(draw),
      median = median(draw),
      P_plus = mean(draw > 0),
      .groups = "drop"
    )
  
  all_draws_df <- left_join(all_draws_df, ppd_df, by = "RP")
  
  # ----- b. Re‑order ROI pairs by manual ordering -----
  # Define your manual order (use en-dash "–" to match paste(..., sep = "–"))
  manual_order <- c(
    "HC–AT", "HC–MD", "HC–LGN", 
    "AT–MPN", "AT–MTN", "AT–PMN", 
    "MD–MPN", "MD–MTN", "MD–PMN",
    "LGN–MPN", "LGN–MTN", "LGN–PMN"
  )
  
  all_draws_df <- all_draws_df %>%
    mutate(RP = factor(RP, levels = rev(manual_order)))
  ppd_df <- ppd_df %>%
    mutate(RP = factor(RP, levels = rev(manual_order)))
  
  # # ----- OR... b. Re‑order ROI pairs by P+ -----
  # all_draws_df <- all_draws_df %>%
  #   mutate(RP = fct_reorder(RP, P_plus))
  # ppd_df <- ppd_df %>%
  #   mutate(RP = fct_reorder(RP, P_plus))
  
  # ----- c. Build custom three-zone colour scale -----
  # 0‒0.15: purple → strong negative evidence
  # 0.15‒0.85: grey → little / ambiguous evidence
  # 0.85‒1: teal-yellow → strong positive evidence
  col_vals <- c("#440154", "#2A788E", "#DADADA", "#DADADA", "#5DC863", "#FDE725") # Viridis-derived diverging palette; color-blind friendly
  anchor_raw <- c(0, 0.15, 0.15001, 0.85, 0.85001, 1)
  col_break <- compress_mid_25_50_25$transform(anchor_raw) # <- transformed!
  
  # ----- d. Ridge plot -----
  # Compute adaptive x-axis limits with padding
  xmin <- min(all_draws_df$draw)
  xmax <- max(all_draws_df$draw)
  
  # Add a little padding (e.g., 5% of the total range)
  xrange <- xmax - xmin
  xmin_padded <- xmin - 0.05 * xrange
  xmax_padded <- xmax + 0.05 * xrange
  
  # >>> CONDITIONAL OVERRIDE FOR SPECIFIC TERMS <<<
  if (term == "fc_main") {
    xmax_padded <- xmax_padded + 0.05 # Increase right side of axis
    break_by <- 0.5 # Use finer x-axis breaks
  } else if (term == "fc_delay_window") { # Remove this if ordering ROI-pairs by P+ !
    xmax_padded <- xmax_padded + 0.2 # Increase right side of axis
    break_by <- 1
  } else {
    break_by <- 1 # Default for all other terms
  }

  # Pick the pretty label for this term
  plot_term_label <- term_labels[[term]]
  
  p <- ggplot(all_draws_df, aes(x = draw, y = RP, fill = P_plus)) +
    
    # density ridges
    geom_density_ridges(
      linewidth = 0.8, # thickens the outlines
      scale = 2, # vertical spacing
      rel_min_height = 0.01,
      colour = "grey30",
      alpha = 1,
      quantile_lines = TRUE, # enables the median
      quantiles = 0.5 # specify the median only
    ) +
    
    # vertical reference at zero
    geom_vline(xintercept = 0, colour = "black", linewidth = 1) +
    
    # right‑side P+ value labels
    geom_text(
      data = ppd_df,
      aes(y = RP, label = sprintf("%.3f", P_plus)),
      x = xmax_padded, # right edge; value captured immediately outside aes()
      hjust = -0.15, # x-position offset (0=left-align; 0.5=center; 1=right-align)
      vjust = -0.10, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
      size = 2.75
    ) +
    
    # right-side top header label "P+"
    annotate(
      "text",
      x = xmax_padded, # right edge
      y = Inf,
      label = "P+",
      hjust = -0.5, # x-position offset (0=left-align; 0.5=center; 1=right-align)
      vjust = 0.75, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
      size = 3.75
    ) +
    
    # insert two foot‑notes at opposite ends of the x‑axis
    annotate(
      "text",
      x = xmin_padded, # left edge
      y = -Inf,
      label = "(event forgotten > recalled)",
      hjust = 0.20, # x-position offset (0=left-align; 0.5=center; 1=right-align)
      vjust = 4.25, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
      size = 2.75
    ) +
    annotate(
      "text",
      x = xmax_padded, # right edge
      y = -Inf,
      label = "(recalled > forgotten)",
      hjust = 0.80, # x-position offset (0=left-align; 0.5=center; 1=right-align)
      vjust = 4.25, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
      size = 2.75
    ) +
    
    # axes & scales
    scale_x_continuous(
      limits = c(xmin_padded, xmax_padded),
      breaks = seq(floor(xmin_padded), ceiling(xmax_padded), by = break_by),
      expand = expansion(mult = c(0, 0)) # disable default padding
    ) +
    
    scale_fill_gradientn(
      colours = col_vals,
      values = col_break,
      trans = compress_mid_25_50_25,
      limits = c(0, 1),
      name = "P+",
      breaks = c(0, .15, .85, 1),
      labels = c("0.00", "0.15", "0.85", "1.00"),
      
      guide = guide_colorbar(
        barheight = unit(32, "pt"),
        barwidth = unit(8,  "pt"),
        frame.colour = "black", # adjusts outline of the color bar itself
        frame.linewidth = 0.4,
        title.position = "top",
        title.hjust = 0.5) # x-position offset (0=left-align; 0.5=center; 1=right-align)
    ) +
    
    # Disable clipping so text outside plot panel isn’t chopped
    coord_cartesian(clip = "off") +
    
    labs(
      title = glue::glue("{plot_term_label}"),
      #subtitle = "Colour encodes posterior probability of a positive effect (P+)",
      x = NULL,
      y = NULL
    ) +
    
    theme(
      text = element_text(size = 10), # manually set base font size
      
      # Ensure all text and lines are unified in black
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.ticks.length.x = unit(5, "pt"),
      #axis.ticks.length.y = unit(3, "pt"), # omit to use the default
      
      axis.line = element_line(color = "black", linewidth = 0.5),
      
      axis.text.y = element_text(vjust = -0.10, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
                                 margin = margin(r = 4)), # adds padding to the right of the y-axis labels

      panel.background = element_blank(),
      panel.grid.major.y = element_line(colour = "grey85", # re-enable the y-axis major grid lines
                                        linewidth = 1.2), 
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      
      legend.position = c(0.85, 0.25), #x-axis-y-axis
      legend.background = element_rect(colour = "black", 
                                       linewidth = 0.4, # border thickness
                                       fill = "white"),
      legend.text  = element_text(size = 5),
      legend.title = element_text(size = 8, margin = margin(b = 1.5)),
      
      legend.margin = margin(t = 3, r = 3, b = 5, l = 3), # top‑right‑bottom‑left; adds padding inside the framed box

      plot.title.position = "plot", # ensures positioning is relative to full plot
      plot.title = element_text(hjust = 0.65, # x-position offset (0=left-align; 0.5=center; 1=right-align)
                                size = 12,
                                #face = "bold", 
                                margin = margin(b = 10)), # adds vertical spacing *below* the main plot title
      
      plot.margin = margin(10, # top margin
                           35, # right margin; extra space for labels
                           15, # bottom margin
                           5.5) # left margin
    )
  
  print(p)
  
  # Keep a copy in named list  (handy if you want to re‑use later)
  fc_plots[[term]] <- p
}

# Export chosen FC term of interest
ggsave(
  filename = "[insert filename here].tiff", # adjust ".tiff" or ".svg"
  plot     = fc_plots[["[insert FC term of interest here]"]], # Options: "fc_main", "fc_delay", "fc_window", "fc_delay_window"
  device   = ragg::agg_tiff, # `ragg::agg_tiff` (tiff) OR `svglite::svglite` (svg)
  width    = 8.5, # 1-column = 8.5 cm; 1.5-column = 11.6 cm; 2-column = 17.6 cm
  height   = 6.5, # 1-column = 6.5 cm; 1.5-column = 9.5 cm; 2-column = 12.7 cm
  units    = "cm",
  dpi      = 600 # set this for image formats (e.g., .tiff), ignore for vector formats (e.g., .svg)
)

##########################################################
#### Conditional ROI-pair FC effects (delay × window) ####
##########################################################

#### RE-SPECIFY these if necessary ####
roi_pairs <- unique(master_data$roi_pair) # Use the unique ROI pair strings directly from the data
roi_pairs_split <- str_split(roi_pairs, "_") # Split each ROI pair into a list of character vectors: list(c("HC", "AT"), c("MD", "PMN"), ...)

# Function to extract and summarize posterior draws for a given term
get_pair_effect <- function(posterior_df, roi1, roi2, term, w = c(0.5, 0.5)) { # need to divide by 2 to match default 0.5/0.5 mm weights; no need if you fit sum-coded mm with `scale=FALSE`)
  (w[1] * posterior_df[[sprintf("r_mmnet1_labelnet2_label[%s,%s]", roi1, term)]] +
     w[2] * posterior_df[[sprintf("r_mmnet1_labelnet2_label[%s,%s]", roi2, term)]]
  )
}

# The goal here is to decompose the condition-specific marginal slopes 
# of the "FC x Delay x Window" three-way interaction term!
# (of interest based on above ROI-pair effects)

# helper that returns a named list of draws for a given ROI pair
get_condition_draws <- function(posterior_df, roi1, roi2) {
  
  # b(): population-level draws for a coefficient, or 0 if that column
  #   isn't in posterior_df (e.g. a model with no population-level FC terms).
  b <- function(nm) if (is.null(posterior_df[[nm]])) 0 else posterior_df[[nm]]
  
  # individual components;
  # full pair-level effect = population-level draws + ROI-pair deviation
  fc_main    <- b("b_fc_mc")                     + get_pair_effect(posterior_df, roi1, roi2, "fc_mc")
  fc_delay   <- b("b_fc_mc:delay2")              + get_pair_effect(posterior_df, roi1, roi2, "fc_mc:delay2")
  fc_window  <- b("b_fc_mc:windowoffset")        + get_pair_effect(posterior_df, roi1, roi2, "fc_mc:windowoffset")
  fc_int3way <- b("b_fc_mc:delay2:windowoffset") + get_pair_effect(posterior_df, roi1, roi2, "fc_mc:delay2:windowoffset")
  
  # compose the four “conditions” outlined
  list(
    baseline       = fc_main,
    delay_only     = fc_main + fc_delay,
    window_only    = fc_main + fc_window,
    full_interact  = fc_main + fc_delay + fc_window + fc_int3way
  )
}

# tidy summariser for a numeric vector of draws
summarise_draws <- function(draws) {
  tibble(
    mean        = mean(draws),
    median      = median(draws),
    P_plus      = mean(draws > 0),
    P_minus     = mean(draws < 0),
    CrI_lower   = quantile(draws, probs = lower_tail),
    CrI_upper   = quantile(draws, probs = upper_tail)
  )
}

# Set up list of condition labels
cond_names <- c("baseline", "delay_only", "window_only", "full_interact")

# Build one P+ summary tibble per condition
cond_ppd_summaries <- purrr::set_names(cond_names) |>
  purrr::map(function(cond) {
    
    # loop over ROI pairs and summarise the chosen condition
    purrr::map_dfr(roi_pairs_split, function(pair) {
      roi1 <- pair[1]
      roi2 <- pair[2]
      
      draws <- get_condition_draws(posterior_df, roi1, roi2)[[cond]]
      
      summarise_draws(draws) |>
        mutate(
          RP   = paste(roi1, roi2, sep = "–"),
          roi1 = roi1,
          roi2 = roi2,
          .before = mean #Insert new identifier columns before the specified 'mean' column
        )
    })
  })

# Access P+ summary table for a marginal slope
cond_ppd_summaries[["baseline"]] # delay=0, window=middle
cond_ppd_summaries[["delay_only"]] # delay=2, window=middle
cond_ppd_summaries[["window_only"]] # delay=0, window=offset
cond_ppd_summaries[["full_interact"]] # delay=2, window=offset

#----------------------------------------------
# Posterior Summary Table: Conditional effects
#----------------------------------------------

# #---- 1) collapse the 4 condition‑specific tibbles into one long frame ----
# tbl_long <- bind_rows(cond_ppd_summaries, .id = "condition") %>%  # “condition” = list names
#   mutate(
#     mark = ifelse(CrI_lower > 0 | CrI_upper < 0, "\u2020", ""), # \u2020 is the Unicode for †
#     cell = sprintf("%.2f [%+.2f, %+.2f] %s", # format for the cell text
#                    median, CrI_lower, CrI_upper, mark)
#   ) %>% 
#   select(RP, condition, cell)
# 
# #---- 2) pivot wide so every condition becomes its own column ----
# tbl_wide <- tbl_long %>% 
#   pivot_wider(names_from = condition,
#               values_from = cell) %>% 
#   arrange(RP) %>%
#   rename(
#     `Imm. | Middle` = baseline,
#     `2-day | Middle` = delay_only,
#     `Imm. | Offset` = window_only,
#     `2-day | Offset` = full_interact
#   )
# 
# # Create a plain, unstyled table
# ft <- flextable(tbl_wide) %>%
#   set_caption("Table 1. Posterior median and 95% credible intervals for ROI-pair FC effects across conditions.") %>%
#   set_table_properties(layout = "autofit", width = 1) %>%  # allows Word to adjust layout
#   fontsize(size = 10, part = "all") %>%
#   line_spacing(space = 2) # double-spacing
# 
# # Save as .docx
# doc <- read_docx() %>%
#   body_add_flextable(ft) %>%
#   body_end_section_landscape()
# 
# print(doc, target = "[insert desired filename here].docx")

#---------------------------------------------
# P+ Full Visualizations: Conditional effects 
#---------------------------------------------

# extra packages
library(ggridges)
library(forcats)
library(scales)
library(patchwork) # to place the two plots beside each other

# Set up the four CONDITION labels produced earlier (if necessary)
cond_names   <- c("baseline", "delay_only", "window_only", "full_interact")
cond_labels  <- c(
  baseline      = "Imm. Recall, Middle",
  delay_only    = "2-Day Recall, Middle",
  window_only   = "Imm. Recall, Offset",
  full_interact = "2-Day Recall, Offset"
)

# Empty list to keep the four plots
fc_cond_plots <- list()

# Helper function to build ONE condition plot
build_cond_plot <- function(cond, 
                            add_footnotes = TRUE, 
                            roi_levels = NULL,
                            pad = c(top = 10, right = 25, bottom = 10, left = 6)) {
  
  # ----- a. Gather draws & compute P+ for every ROI pair -----
  all_draws_df <- purrr::map_dfr(roi_pairs_split, function(pair) {
    roi1 <- pair[1]
    roi2 <- pair[2]
    
    # grab the vector of posterior draws for the chosen condition
    draws <- get_condition_draws(posterior_df, roi1, roi2)[[cond]]
    
    tibble(
      RP = paste(roi1, roi2, sep = "–"),
      draw = draws + rnorm(length(draws), 0, 1e-6) # tiny jitter of identical values in the density estimation
    )
  })
  
  ppd_df <- all_draws_df %>% 
    group_by(RP) %>% 
    summarise(
      mean = mean(draw),
      median = median(draw),
      P_plus = mean(draw > 0),
      .groups = "drop"
    )
  
  all_draws_df <- left_join(all_draws_df, ppd_df, by = "RP")
  
  # ----- b. Re‑order ROI pairs by P+ & assign fixed y-position -----
  if (is.null(roi_levels)) {
    # fall back to the per-plot ordering
    all_draws_df <- all_draws_df %>% mutate(RP = fct_reorder(RP, P_plus))
    ppd_df <- ppd_df %>% mutate(RP = fct_reorder(RP, P_plus))
  } else {
    # enforce the fixed order taken from the specified "roi_levels"
    all_draws_df <- all_draws_df %>% mutate(RP = factor(RP, levels = roi_levels))
    ppd_df <- ppd_df %>% mutate(RP = factor(RP, levels = roi_levels))
  }

  # ----- c. Build custom three-zone colour scale -----
  # 0‒0.15: purple → strong negative evidence
  # 0.15‒0.85: grey → little / ambiguous evidence
  # 0.85‒1: teal-yellow → strong positive evidence
  col_vals <- c("#440154", "#2A788E", "#DADADA", "#DADADA", "#5DC863", "#FDE725") # Viridis-derived diverging palette; color-blind friendly
  anchor_raw <- c(0, 0.15, 0.15001, 0.85, 0.85001, 1)
  col_break <- compress_mid_25_50_25$transform(anchor_raw) # <- transformed!
  
  # ----- d. Ridge plot -----
  # Compute adaptive x-axis limits with padding
  xmin <- min(all_draws_df$draw)
  xmax <- max(all_draws_df$draw)
  
  # Add a little padding (e.g., 5% of the total range)
  xrange <- xmax - xmin
  xmin_padded <- xmin - 0.05 * xrange
  xmax_padded <- xmax + 0.05 * xrange
  
  # Pick the pretty label for this term
  plot_cond_label <- cond_labels[[cond]]
  
  p <- ggplot(all_draws_df, aes(x = draw, y = RP, fill = P_plus)) +
    
    # density ridges
    geom_density_ridges(
      linewidth = 0.6, # thickens the outlines
      scale = 1.5, # vertical spacing
      rel_min_height = 0.01,
      colour = "grey30",
      alpha = 1,
      quantile_lines = TRUE, # enables the median
      quantiles = 0.5, # specify the median only
      panel_scaling = FALSE # ensures all plots share the same vertical reference
    ) +
    
    # vertical reference at zero
    geom_vline(xintercept = 0, colour = "black", linewidth = 0.8) +
    
    # right‑side P+ value labels
    geom_text(
      data = ppd_df,
      aes(y = RP, label = sprintf("%.3f", P_plus)),
      x = xmax_padded, # treat x as a literal constant to allow "patchwork"
      hjust = -0.15, # x-position offset (0=left-align; 0.5=center; 1=right-align)
      vjust = -0.10, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
      size = 2.75
    ) +
    
    # right-side top header label "P+"
    annotate(
      "text",
      x = xmax_padded, y = Inf,
      label = "P+",
      hjust = -0.5, # x-position offset (0=left-align; 0.5=center; 1=right-align)
      vjust = -0.15, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
      size = 3.75
    ) +
    
    # OPTIONAL: insert two foot‑notes at opposite ends of the x‑axis
    {if (add_footnotes)
      annotate(
        "text",
        x = xmin_padded, # left edge
        y = -Inf,
        label = "(event forgotten > recalled)",
        hjust = 0.15, # x-position offset (0=left-align; 0.5=center; 1=right-align)
        vjust = 4, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
        size = 3
      )} +
    {if (add_footnotes)
      annotate(
        "text",
        x = xmax_padded, # right edge
        y = -Inf,
        label = "(recalled > forgotten)",
        hjust = 0.65, # x-position offset (0=left-align; 0.5=center; 1=right-align)
        vjust = 4, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
        size = 3
      )} +
    
    # axes & scales
    scale_x_continuous(
      limits = c(xmin_padded, xmax_padded),
      breaks = seq(floor(xmin_padded), ceiling(xmax_padded), by = 1),
      expand = expansion(mult = c(0, 0)) # disable default padding
    ) +
    
    # Assign global y-axis factor levels
    scale_y_discrete(limits = roi_levels) +

    scale_fill_gradientn(
      colours = col_vals,
      values = col_break,
      trans = compress_mid_25_50_25,
      limits = c(0, 1),
      name = "P+",
      breaks = c(0, .15, .85, 1),
      labels = c("0.00", "0.15", "0.85", "1.00"),
      
      guide = guide_colorbar(
        barheight = unit(70, "pt"),
        barwidth = unit(16,  "pt"),
        frame.colour = "black", # adjusts outline of the color bar itself
        frame.linewidth = 0.5,
        title.position = "top",
        title.hjust = 0.5) # x-position offset (0=left-align; 0.5=center; 1=right-align)
    ) +
    
    # Disable clipping so text outside plot panel isn’t chopped
    coord_cartesian(
      ylim = c(1, length(roi_levels) + 0.5), # c(space below bottom ROI pair, space above top ROI pair)
      clip = "off") +
    
    labs(
      title = glue::glue("{plot_cond_label}"),
      #subtitle = "Colour encodes posterior probability of a positive effect (P+)",
      x = NULL,
      y = NULL
    ) +
    
    theme(
      text = element_text(size = 10), # manually set base font size
      
      # Ensure all text and lines are unified in black
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.ticks.length.x = unit(4, "pt"),
      #axis.ticks.length.y = unit(3, "pt"), # omit to use the default
      
      axis.line = element_line(color = "black", linewidth = 0.5),
      
      axis.text.y = element_text(vjust = -0.10, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
                                 margin = margin(r = 3)), # adds padding to the right of the y-axis labels 
      
      panel.background = element_blank(),
      panel.grid.major.y = element_line(colour = "grey85", # re-enable the y-axis major grid lines
                                        linewidth = 1), 
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      
      legend.position = c(0.85, 0.25), # x-axis, y-axis
      legend.background = element_rect(colour = "black", 
                                       linewidth = 0.5, # border thickness
                                       fill = "white"),
      legend.text  = element_text(size = 7),
      legend.title = element_text(size = 10, margin = margin(b = 3)),
      legend.margin = margin(t = 6, r = 3, b = 8, l = 3), # top‑right‑bottom‑left; adds padding inside the framed box
      
      plot.title.position = "plot", # ensures positioning is relative to full plot
      plot.title = element_text(hjust = 0.5, # x-position offset (0=left-align; 0.5=center; 1=right-align)
                                size = 10, 
                                #face = "bold", 
                                margin = margin(b = 8)), # adds vertical spacing *below* the main plot title

      plot.margin = margin(
        pad["top"], pad["right"], pad["bottom"], pad["left"]
      )
    )

  p
}

# OPTIONAL: Fix the ROI pair ordering of all plots to a set reference
# Define your manual order (use en-dash "–" to match paste(..., sep = "–"))
manual_order <- c(
  "HC–AT", "HC–MD", "HC–LGN", 
  "AT–MPN", "AT–MTN", "AT–PMN", 
  "MD–MPN", "MD–MTN", "MD–PMN",
  "LGN–MPN", "LGN–MTN", "LGN–PMN"
)
roi_levels_full <- rev(manual_order)

# # OR... Run this instead to get ROI-pair levels ranked by P+ for a specific condition
# roi_levels_full <- purrr::map_dfr(roi_pairs_split, function(pair) {
#   tibble(
#     RP   = paste(pair[1], pair[2], sep = "–"),
#     draw = get_condition_draws(posterior_df, 
#                                pair[1], pair[2])[["full_interact"]] #adjust reference condition here
#   )
# }) %>% 
#   group_by(RP) %>% 
#   summarise(P_plus = mean(draw > 0), .groups = "drop") %>% 
#   arrange(P_plus) %>% # fct_reorder()’s default
#   pull(RP) # vector of ordered levels

# Build each panel
fc_cond_plots <- list(
  # TOP-LEFT
  baseline = build_cond_plot("baseline", add_footnotes = FALSE, roi_levels = roi_levels_full,
                             pad = c(top = 10, right = 25, bottom = 10, left = 10)) + theme(legend.position = "none"),
  # TOP-RIGHT
  delay_only = build_cond_plot("delay_only", add_footnotes = FALSE, roi_levels = roi_levels_full,
                               pad = c(top = 10, right = 35, bottom = 10, left = 0)) + theme(legend.position = "none"),
  # BOTTOM-LEFT
  window_only = build_cond_plot("window_only", add_footnotes = FALSE, roi_levels = roi_levels_full,
                                pad = c(top = 0, right = 25, bottom = 12, left = 10)) + theme(legend.position = "none"),
  # BOTTOM-RIGHT
  full_interact = build_cond_plot("full_interact", add_footnotes = TRUE, roi_levels = roi_levels_full,
                                  pad = c(top = 0, right = 35, bottom = 12, left = 0))
)

#### POST-HOC PLOT CUSTOMIZATIONS ####
# Personalized helper to strip y-axis labels on RIGHT plots
theme_no_y <- theme(
  axis.title.y = element_blank(), # no axis title
  axis.text.y = element_blank(), # no tick labels
  axis.ticks.y = element_blank(), # no tick marks
  axis.line.y = element_blank() # remove axis line
)

# Personalized helper to shift plot title on LEFT plots
shift_title_hjust <- theme(
  plot.title = element_text(hjust = 0.70) # x-position offset (0=left-align; 0.5=center; 1=right-align)
)

# Combine the four plots
combined_fc_cond_plot <- 
  ((fc_cond_plots[["baseline"]] + shift_title_hjust) + 
     (fc_cond_plots[["delay_only"]] + theme_no_y)) /
  ((fc_cond_plots[["window_only"]] + shift_title_hjust) + 
     (fc_cond_plots[["full_interact"]] + theme_no_y))

# Add a right-side spacer column to nudge the legend
final_fc_cond_plot <- 
  (combined_fc_cond_plot | guide_area()) + # add a dedicated column for the collected legend
  plot_layout(widths = c(1, 0.08), # allocate ~1.5% of the total width to the guide column
              guides = "collect") & # gather all individual legends into one shared guide
  theme(
    legend.position = "right",
    legend.justification = "center",
    legend.direction = "vertical",
    # Tightens spacing *outside* the legend box (between legend and plot)
    legend.box.margin = margin(0, 0, 0, 0), # top‑right‑bottom‑left
  )

# Then display it
final_fc_cond_plot

# Export combined plot
ggsave(
  filename = "[insert filename here].tiff", # adjust ".tiff" or ".svg"
  plot     = final_fc_cond_plot, 
  device   = ragg::agg_tiff, # `ragg::agg_tiff` (tiff) OR `svglite::svglite` (svg)
  width    = 17.6, # 1-column = 8.5 cm; 1.5-column = 11.6 cm; 2-column = 17.6 cm
  height   = 12.7, # 1-column = 6.5 cm; 1.5-column = 9.5 cm; 2-column = 12.7 cm
  units    = "cm",
  dpi      = 600 # set this for image formats (e.g., .tiff), ignore for vector formats (e.g., .svg)
)
