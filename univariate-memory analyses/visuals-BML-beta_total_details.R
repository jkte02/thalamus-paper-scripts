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
master_data <- read_rds("beta_master_dataset.rds")
bayesian_model <- read_rds("BML_beta_total_details_model.rds")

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

###########################################
#### ROI mask univariate model effects ####
###########################################
masks <- as.character(unique(master_data$mask)) # Use the unique ROI strings directly from the data
masks <- masks[masks %in% c("HC", "AT", "LGN", "MD", "MPN", "MTN", "PMN")] # Focus on target masks

# Function to extract and summarize posterior draws for a given term
get_mask_effect <- function(posterior_df, roi, term) {
  (posterior_df[[sprintf("r_mask[%s,%s]", roi, term)]])
}

#------------------------------------------------------
# Define the composite-effects “terms” you want to test
#------------------------------------------------------
# Each list element is a *named numeric vector*:
# names = existing coefficient names in the model
# values = how much weight each coefficient gets in the marginal effect
# The list name (e.g. "pe_main") is what will be used as the key in ppd_summaries.
pe_terms <- list(
  pe_main = c( # univariate PE main effect averaged over delay & window
    `pe_z` = 1, # base PE term
    `pe_z:delay2` = 0.5, # delay moderation (averaged over 2 delay levels)
    `pe_z:windowoffset` = 0.5, # window moderation (averaged over 2 window levels)
    `pe_z:delay2:windowoffset` = 0.25 # joint effect (averaged over 4 total combinations)
  ),
  pe_delay = c( # PE × delay interaction averaged over window
    `pe_z:delay2` = 1,
    `pe_z:delay2:windowoffset` = 0.5
  ),
  pe_window = c( # PE × window interaction averaged over delay
    `pe_z:windowoffset` = 1,
    `pe_z:delay2:windowoffset` = 0.5
  ),
  pe_delay_window = c( # keep the pure three-way term
    `pe_z:delay2:windowoffset` = 1
  )
)

# Sanity check: warn if any expected fixed-effect column is absent.
# Silent absence is treated as 0, so a name mismatch would quietly
# reproduce the no-fixed-effects result (i.e., varying-slopes only).
missing <- setdiff(paste0("b_", unique(unlist(lapply(pe_terms, names)))),
                   names(posterior_df))
if (length(missing)) message("No population-level column for: ", paste(missing, collapse = ", "))

#--------------------
# P+ Summary Indices 
#--------------------
# Empty list to store results
ppd_summaries <- list()

# Loop through terms and calculate P+ for each ROI mask
for (term in names(pe_terms)) {
  
  weights <- pe_terms[[term]]
  
  ppd_summary <- purrr::map_dfr(masks, function(mask) {

    # --------------------------------------------------------
    # Compute a weighted linear combination of posterior draws
    # for a given ROI mask across multiple model coefficients
    # --------------------------------------------------------
    # For example, if weights = c("pe_z" = 1, "pe_z:delay2" = 0.5),
    # then we compute: draws = 1 * β_pe_z + 0.5 * β_pe_z:delay2
    # Where each β is a vector of posterior draws for the ROI mask
    
    draws <- Reduce(`+`, # Reduce() adds together the list of weighted draw vectors
                    Map( # Map() applies a function to each (coef, weight) mask
                      function(coef, w) {
                        
                        # Population-level draws for this coefficient (brms names them "b_<coef>").
                        # Returns 0 if the column isn't there, which adds harmlessly to the draws vector.
                        fx <- if (is.null(posterior_df[[paste0("b_", coef)]])) 0 else posterior_df[[paste0("b_", coef)]]
                        
                        # We multiply each posterior draws vector by its corresponding weight
                        w * (fx + get_mask_effect(posterior_df, mask, coef)) # Full pair-level effect = population-level draws + ROI-level deviation
                      },
                      names(weights), # First argument: the coefficient names (e.g., "pe_z:delay2")
                      weights # Second argument: their associated weights (e.g., 0.5)
                    )
    )
    
    tibble(
      mask = mask,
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
ppd_summaries[["pe_main"]]          # main PE effect (avg over delay + window)
ppd_summaries[["pe_delay"]]         # PE × delay (avg over window)
ppd_summaries[["pe_window"]]        # PE × window (avg over delay)
ppd_summaries[["pe_delay_window"]]  # pure three-way interaction

#------------------------
# P+ Full Visualizations 
#------------------------
# Load extra packages
library(ggridges) # for stacked density ridges
library(forcats) # for easy factor re‑ordering
library(scales) # for `rescale()` used in colour scale

# Map each term to the desired title fragment
term_labels <- c(
  pe_main = "β main effect",
  pe_delay = " β × Delay",
  pe_window = "β × Window",
  pe_delay_window = "   β × Delay × Window"
)

# Create an empty list to keep plots (optional, but handy)
pe_plots <- list()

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
for (term in names(pe_terms)) {
  
  weights <- pe_terms[[term]] 
  
  # ----- a. Gather draws & compute P+ for every ROI mask -----
  all_draws_df <- purrr::map_dfr(masks, function(mask) {

    # -----------------------------------------------
    # Compute a weighted linear combination of posterior draws
    # for a given ROI mask across multiple model coefficients
    # -----------------------------------------------
    # For example, if weights = c("pe_z" = 1, "pe_z:delay2" = 0.5),
    # then we compute: draws = 1 * β_pe_z + 0.5 * β_pe_z:delay2
    # Where each β is a vector of posterior draws for the ROI mask
    
    draws <- Reduce(`+`, # Reduce() adds together the list of weighted draw vectors
                    Map( # Map() applies a function to each (coef, weight) mask
                      function(coef, w) {
                        
                        # Population-level draws for this coefficient (brms names them "b_<coef>").
                        # Returns 0 if the column isn't there, which adds harmlessly to the draws vector.
                        fx <- if (is.null(posterior_df[[paste0("b_", coef)]])) 0 else posterior_df[[paste0("b_", coef)]]
                        
                        # We multiply each posterior draws vector by its corresponding weight
                        w * (fx + get_mask_effect(posterior_df, mask, coef)) # Full pair-level effect = population-level draws + ROI-level deviation
                      },
                      names(weights), # First argument: the coefficient names (e.g., "pe_z:delay2")
                      weights # Second argument: their associated weights (e.g., 0.5)
                    )
    )
    
    tibble(
      mask = mask,
      draw = draws + rnorm(length(draws), 0, 1e-6) # tiny jitter of identical values in the density estimation
    )
  })
  
  ppd_df <- all_draws_df %>% 
    group_by(mask) %>% 
    summarise(
      mean = mean(draw),
      median = median(draw),
      P_plus = mean(draw > 0),
      .groups = "drop"
    )
  
  all_draws_df <- left_join(all_draws_df, ppd_df, by = "mask")
  
  # ----- b. Re‑order ROI masks by P+ (or by mean) -----
  all_draws_df <- all_draws_df %>% 
    mutate(mask = fct_reorder(mask, P_plus))
  ppd_df <- ppd_df %>% 
    mutate(mask = fct_reorder(mask, P_plus))
  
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
  if (term %in% c("pe_main", "pe_window")) {
    xmax_padded <- xmax_padded + 0.005 # Increase right side of axis
    break_by <- 0.05 # Use finer x-axis breaks
  } else {
    break_by <- 0.1 # Default for all other terms
  }
  if (term == "pe_delay") {
    xmax_padded <- xmax_padded + 0.01 # Increase right side of axis
  }
  
  # Pick the pretty label for this term
  plot_term_label <- term_labels[[term]]
  
  p <- ggplot(all_draws_df, aes(x = draw, y = mask, fill = P_plus)) +
    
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
      aes(y = mask, label = sprintf("%.3f", P_plus)),
      x = xmax_padded, # right edge; value captured immediately outside aes()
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
      vjust = 2, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
      size = 3.75
    ) +
    
    # insert two foot‑notes at opposite ends of the x‑axis
    annotate(
      "text",
      x = xmin_padded, # left edge
      y = -Inf,
      label = "(details forgotten > retrieved)",
      hjust = 0.20, # x-position offset (0=left-align; 0.5=center; 1=right-align)
      vjust = 4.25, # y-position offset (0=bottom-align; 0.5=center; 1=top-align)
      size = 2.75
    ) +
    annotate(
      "text",
      x = xmax_padded, # right edge
      y = -Inf,
      label = "(retrieved > forgotten)",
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
  pe_plots[[term]] <- p
}

# Export chosen PE term of interest
ggsave(
  filename = "[insert filename here].png", # adjust ".png" or ".svg"
  plot     = pe_plots[["[insert FC term of interest here]"]], # Options: "pe_main", "pe_delay", "pe_window", "pe_delay_window"
  device   = ragg::agg_tiff, # `ragg::agg_tiff` (png) OR `svglite::svglite` (svg)
  width    = 8.5, # 1-column = 8.5 cm; 1.5-column = 11.6 cm; 2-column = 17.6 cm
  height   = 6.5, # 1-column = 6.5 cm; 1.5-column = 9.5 cm; 2-column = 12.7 cm
  units    = "cm",
  dpi      = 600 # set this for image formats (e.g., .png), ignore for vector formats (e.g., .svg)
)

#-----------------------------------------------
# P+ Full Visualizations: 4 terms in one figure
#-----------------------------------------------
library(patchwork)

# 1) Fix a global y-axis order of masks (using pe_main as reference; change if preferred)
mask_levels_full <- purrr::map_dfr(masks, function(mask) {
  weights <- pe_terms[["pe_main"]]  # reference term for ordering (can change)
  draws <- Reduce(`+`,
                  Map(function(coef, w) {
                    fx  <- if (is.null(posterior_df[[paste0("b_", coef)]])) 0 else posterior_df[[paste0("b_", coef)]]
                    w * (fx + get_mask_effect(posterior_df, mask, coef))
                  }, 
                  names(weights), weights))
  tibble(mask = mask, draw = draws)
}) %>%
  group_by(mask) %>%
  summarise(P_plus = mean(draw > 0), .groups = "drop") %>%
  arrange(P_plus) %>%
  pull(mask)

# 2) Helper to build ONE term panel (very close to your original)
build_term_plot <- function(term,
                            mask_levels = NULL,
                            add_footnotes = TRUE,
                            pad = c(top = 10, right = 25, bottom = 10, left = 6),
                            collect_legend = FALSE) {
  
  weights <- pe_terms[[term]]
  
  # ----- a. Gather draws & compute P+ for every ROI mask -----
  all_draws_df <- purrr::map_dfr(masks, function(mask) {
    draws <- Reduce(`+`,
                    Map(function(coef, w) {
                      fx  <- if (is.null(posterior_df[[paste0("b_", coef)]])) 0 else posterior_df[[paste0("b_", coef)]]
                      w * (fx + get_mask_effect(posterior_df, mask, coef))
                    }, 
                    names(weights), weights))
    tibble(
      mask = mask,
      draw = draws + rnorm(length(draws), 0, 1e-6)
    )
  })
  
  ppd_df <- all_draws_df %>%
    group_by(mask) %>%
    summarise(
      mean = mean(draw),
      median = median(draw),
      P_plus = mean(draw > 0),
      .groups = "drop"
    )
  
  all_draws_df <- left_join(all_draws_df, ppd_df, by = "mask")
  
  # ----- b. Re-order masks globally or per-panel -----
  if (is.null(mask_levels)) {
    all_draws_df <- all_draws_df %>% mutate(mask = fct_reorder(mask, P_plus))
    ppd_df <- ppd_df %>% mutate(mask = fct_reorder(mask, P_plus))
  } else {
    all_draws_df <- all_draws_df %>% mutate(mask = factor(mask, levels = mask_levels))
    ppd_df <- ppd_df %>% mutate(mask = factor(mask, levels = mask_levels))
  }
  
  # ----- c. Three-zone colour scale (same as your script) -----
  col_vals  <- c("#440154", "#2A788E", "#DADADA", "#DADADA", "#5DC863", "#FDE725")
  anchor_raw <- c(0, 0.15, 0.15001, 0.85, 0.85001, 1)
  col_break  <- compress_mid_25_50_25$transform(anchor_raw)
  
  # ----- d. Axis limits and ticks (keep your conditional override) -----
  xmin <- min(all_draws_df$draw)
  xmax <- max(all_draws_df$draw)
  xrange <- xmax - xmin
  xmin_padded <- xmin - 0.05 * xrange
  xmax_padded <- xmax + 0.05 * xrange
  
  if (term %in% c("pe_main", "pe_window")) {
    break_by <- 0.05 # Use finer x-axis breaks
  } else {
    break_by <- 0.1 # Default for all other terms
  }
  if (term == "pe_delay") {
    xmax_padded <- xmax_padded + 0.01 # Increase right side of axis
  }

  plot_term_label <- term_labels[[term]]
  
  p <- ggplot(all_draws_df, aes(x = draw, y = mask, fill = P_plus)) +
    geom_density_ridges(
      linewidth = 0.6,
      scale = 1.5,
      rel_min_height = 0.01,
      colour = "grey30",
      alpha = 1,
      quantile_lines = TRUE,
      quantiles = 0.5,
      panel_scaling = FALSE
    ) +
    geom_vline(xintercept = 0, colour = "black", linewidth = 0.8) +
    
    # right-side P+ values (treat x as a literal so patchwork behaves)
    geom_text(
      data = ppd_df,
      aes(y = mask, label = sprintf("%.3f", P_plus)),
      x = xmax_padded,
      hjust = -0.15,
      vjust = -0.10,
      size = 2.75
    ) +
    annotate("text", x = xmax_padded, y = Inf, label = "P+",
             hjust = -0.5, vjust = 0.75, size = 3.75) +
    
    # footnotes (optional)
    {if (add_footnotes)
      annotate("text", x = xmin_padded, y = -Inf, label = "(details forgotten > retrieved)",
               hjust = 0.20, vjust = 4, size = 3)} +
    {if (add_footnotes)
      annotate("text", x = xmax_padded, y = -Inf, label = "(retrieved > forgotten)",
               hjust = 0.70, vjust = 4, size = 3)} +
    
    scale_x_continuous(
      limits = c(xmin_padded, xmax_padded),
      breaks = seq(floor(xmin_padded), ceiling(xmax_padded), by = break_by),
      expand = expansion(mult = c(0, 0))
    ) +
    scale_y_discrete(limits = mask_levels) +
    scale_fill_gradientn(
      colours = col_vals,
      values  = col_break,
      trans   = compress_mid_25_50_25,
      limits  = c(0, 1),
      name    = "P+",
      breaks  = c(0, .15, .85, 1),
      labels  = c("0.00", "0.15", "0.85", "1.00"),
      guide   = guide_colorbar(
        barheight = unit(70, "pt"),
        barwidth  = unit(16, "pt"),
        frame.colour = "black",
        frame.linewidth = 0.5,
        title.position = "top",
        title.hjust = 0.5)
    ) +
    coord_cartesian(
      ylim = c(1, length(mask_levels) + 0.75),
      clip = "off"
    ) +
    labs(title = glue::glue("{plot_term_label}"), x = NULL, y = NULL) +
    theme(
      text = element_text(size = 10),
      axis.text  = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      axis.ticks = element_line(color = "black"),
      axis.ticks.length.x = unit(4, "pt"),
      axis.line = element_line(color = "black", linewidth = 0.5),
      axis.text.y = element_text(vjust = -0.10, margin = margin(r = 3)),
      panel.background = element_blank(),
      panel.grid.major.y = element_line(colour = "grey85", linewidth = 1),
      panel.grid.major.x = element_blank(),
      panel.grid.minor.x = element_blank(),
      legend.position = if (collect_legend) "right" else c(0.85, 0.25),
      legend.background = element_rect(colour = "black", linewidth = 0.5, fill = "white"),
      legend.text  = element_text(size = 7),
      legend.title = element_text(size = 10, margin = margin(b = 3)),
      legend.margin = margin(t = 6, r = 3, b = 8, l = 3),
      plot.title.position = "plot",
      plot.title = element_text(hjust = 0.5, size = 10, margin = margin(b = 8)),
      plot.margin = margin(pad["top"], pad["right"], pad["bottom"], pad["left"])
    )
  
  p
}

# 3) Build the four panels with quadrant-specific padding (and no individual legends)
pe_panels <- list(
  pe_main = build_term_plot(
    "pe_main",
    mask_levels = mask_levels_full,
    add_footnotes = FALSE,
    pad = c(top = 10, right = 25, bottom = 10, left = 10)
  ) + theme(legend.position = "none"),
  
  pe_delay = build_term_plot(
    "pe_delay",
    mask_levels = mask_levels_full,
    add_footnotes = FALSE,
    pad = c(top = 10, right = 35, bottom = 10, left = 0)
  ) + theme(legend.position = "none"),
  
  pe_window = build_term_plot(
    "pe_window",
    mask_levels = mask_levels_full,
    add_footnotes = FALSE,
    pad = c(top = 0, right = 25, bottom = 12, left = 10)
  ) + theme(legend.position = "none"),
  
  pe_delay_window = build_term_plot(
    "pe_delay_window",
    mask_levels = mask_levels_full,
    add_footnotes = TRUE,
    pad = c(top = 0, right = 35, bottom = 12, left = 0)
  ) # keep legend here (will be collected)
)

# 4) Post-hoc helpers (match your subset figure style)
theme_no_y <- theme(
  axis.title.y = element_blank(),
  axis.text.y  = element_blank(),
  axis.ticks.y = element_blank(),
  axis.line.y  = element_blank()
)
shift_title_hjust <- theme(
  plot.title = element_text(hjust = 0.60)
)

# 5) Combine into 2×2, add a narrow right column for the shared legend, and collect guides
combined_pe_plot <-
  ((pe_panels[["pe_main"]] + shift_title_hjust) + (pe_panels[["pe_delay"]] + theme_no_y)) /
  ((pe_panels[["pe_window"]] + shift_title_hjust) + (pe_panels[["pe_delay_window"]] + theme_no_y))

final_pe_plot <-
  (combined_pe_plot | guide_area()) +
  plot_layout(widths = c(1, 0.08), guides = "collect") &
  theme(
    legend.position = "right",
    legend.justification = "center",
    legend.direction = "vertical",
    legend.box.margin = margin(0, 0, 0, 0)
  )

# 6) Display
final_pe_plot

# 7) Export (match your subset figure dimensions / dpi)
ggsave(
  filename = "[insert filename here].png", # adjust ".png" or ".svg"
  plot     = final_pe_plot,
  device   = ragg::agg_tiff, # `ragg::agg_tiff` (png) OR `svglite::svglite` (svg)
  width    = 17.6,
  height   = 12.7,
  units    = "cm",
  dpi      = 600 # set this for image formats (e.g., .png), ignore for vector formats (e.g., .svg)
)
