# Load Packages
library(tidyverse)
library(brms) # Load brms for Bayesian modeling
library(parallel) # Load parallel for detecting cores
library(bayesplot)
library(posterior) # To extract posterior draws for plotting
library(performance) # To check multicollinearity

# Optimize Bayesian modeling process!
library(cmdstanr)
options(brms.backend = "cmdstanr")

# Detect the number of available cores
max_cores <- parallel::detectCores()

# # Use a specific number of cores (e.g., 4 cores for 4 chains)
# options(mc.cores = 4)

# OR use the maximum number of cores available
options(mc.cores = parallel::detectCores())

#### Load master bayesian FC dataset ####
master_data <- read_rds("isps_fc_master_dataset.rds")
master_data$roi_pair <- as.factor(master_data$roi_pair) # Make sure that "roi_pair" is coded as a factor

# Check standard deviation of `fc_mc` predictor
sd(master_data$fc_mc, na.rm = TRUE)

# Calculate the SD of outcome variable
outcome_sd <- sd(master_data$MPN_isps, na.rm = TRUE) # Adjust accordingly!; MTN ~0.283; PMN ~0.345; MPN ~0.328

#### Define the Bayesian model with separate and nested random effects ####
bayesian_model <- brm(
  formula = bf(
    MPN_isps ~ 1 + # Replace with "1 + fc_mc + fc_mc:window +" to include population-level effects
      
      # ROI-decomposed random intercepts (ξ₀ᵢ + ξ₀ⱼ) and FC slopes (ξ₁ᵢ + ξ₁ⱼ)
      (1 + fc_mc + fc_mc:window | mm(net1_label, net2_label)) + # Matrix-based ROI pair formulation; consider adding "weights = cbind(w, w), scale = FALSE" in future
      
      # # Residual ROI-pair-specific intercepts (η₀ᵢⱼ) and slopes (η₁ᵢⱼ)
      # (1 + fc_mc + fc_mc:window | roi_pair) +
      
      # Subject- and event-level variation
      (1 | subject) + # Random intercepts for each subject
      (1 | event_label) # Separate random intercepts for each event label
  ),
  family = student(), # Student-t: robust residuals with controllable tail heaviness (ν)
  data = master_data,
  prior = c(
    # 1) Weakly informative prior on the overall intercept.
    #    Recommendation suggests "improper flat" or "weakly informative".
    #    Here we use a N(0,1) as a generic, relatively broad prior (per Stan devs).
    set_prior("normal(0, 1)", class = "Intercept"),
    
    # 2) Weakly informative priors on population-level (fixed) slopes.
    #    Similarly, we use N(0,1) for each coefficient, assuming predictors
    #    are mean-centered and scaled to a reasonable range.
    #set_prior("normal(0, 1)", class = "b"),
    
    # 3) For each group's random-effect standard deviations, we follow the
    #    "half-t" or "half-normal" style recommended by Stan devs. brms uses
    #    the *absolute value* of a Student-t or Gaussian to enforce positivity.
    #    e.g., student_t(3, 0, 2.5) or student_t(3, 0 , 1) is a common 
    #    weakly informative prior for the SD of random effects.
    set_prior("student_t(3, 0, 1)", class = "sd", group = "mmnet1_labelnet2_label"),
    #set_prior("student_t(3, 0, 1)", class = "sd", group = "roi_pair"),
    set_prior("student_t(3, 0, 1)", class = "sd", group = "subject"),
    set_prior("student_t(3, 0, 1)", class = "sd", group = "event_label"),
    
    # 4) LKJ prior on the correlation matrix of random slopes and intercepts.
    #    shape=1 means uniform over all possible correlation matrices. 
    #    shape=2 (or higher) introduces stronger regularization toward zero correlation.
    set_prior("lkj(1)", class = "cor", group = "mmnet1_labelnet2_label"),
    #set_prior("lkj(1)", class = "cor", group = "roi_pair"),
    #set_prior("lkj(1)", class = "cor", group = "subject"),
    #set_prior("lkj(1)", class = "cor", group = "event_label")
    
    # 5) In a Gaussian model, we would also set a Prior on the residual SD 'sigma'.
    #    We use a half-Cauchy by specifying cauchy(0, scale). The scale parameter 
    #    can be chosen based on the empirical SD of the outcome (z_ijk). 
    #    For instance, set scale = sd(master_data$[X]_isps) 
    #    or a suitably conservative constant.
    set_prior(paste0("cauchy(0, ", outcome_sd, ")"), class = "sigma"),
    
    # 6) Priors are on log(ν). The following implies ν ~ LogNormal(meanlog=log(20), sdlog=0.7)
    #    which softly favors near-Gaussian (ν ≈ 20) but allows heavier tails.
    set_prior("normal(log(20), 0.7)", class = "nu")
    ),
  chains = 4,
  iter = 4000,
  warmup = 2000,
  backend = "cmdstanr",
  threads = threading(threads = 4), #Enables within-chain parallelization
  refresh = 100, # Provides verbose output every 100 iterations
  #control = list(adapt_delta = 0.99, max_treedepth = 15), # Manually tune HMC step size and trajectory depth when default settings encounter issues (e.g., to avoid divergences)
  seed = 123
)

# Double-check priors used
prior_summary(bayesian_model)

# Save the model
write_rds(bayesian_model, file = "BML_fc_pisc_[insert subnetwork]_model.rds") # MTN, PMN, or MPN

###########################
#### MODEL DIAGNOSTICS ####
###########################

# Load relevant data & model
bayesian_model <- read_rds("BML_fc_pisc_[insert subnetwork]_model.rds") # MTN, PMN, or MPN

#### Check for 'divergent transitions' ####
summary(bayesian_model) #[ideally, you want zero divergent transitions]
#### Check Rhat values for all parameters as a measure of convergence ####
summary(bayesian_model) #Value close to 1.00 (typically, Rhat < 1.01) indicates good mixing and convergence across chains

# NOTE: Also look at ESS values [i.e., 'n_eff' column] in the model summary^;
# This reflects the number of independent-like draws from the posterior distribution. 
# Higher ESS generally means more stable and reliable estimates.
# Low ESS (e.g., much smaller than the total number of iterations post-warmup) can indicate problems such as autocorrelation or convergence issues.

#### Visualize posterior predictive checks ####
pp_check(bayesian_model, ndraws = 500) # Visualize 500 posterior predictive draws
# Compares the simulated data (from both priors alone and from the posterior) to the observed data
# Essentially, looking to see if the simulated data is reasonable without being overly restrictive or too vague. 
# The key is whether the model can recreate data similar to what you’ve observed...

#### Extract the NUTS parameters ####
nuts_params_df <- nuts_params(bayesian_model)

# Count how many transitions hit the max treedepth
max_treedepth_hits <- subset(nuts_params_df, Parameter == "treedepth__" & Value == 10) # Adjust `Value` to be the max treedepth setting used in constructing the BML model
# View the number of problematic transitions
nrow(max_treedepth_hits) # Ideally should be 0, but low % of total is fine
summary(max_treedepth_hits$Iteration)

# Count how many transitions ended with a divergence
divergences <- subset(nuts_params_df, Parameter == "divergent__" & Value == 1)
# View the number of problematic transitions
nrow(divergences) # MUST be 0, otherwise adjust HMC step size
summary(divergences$Iteration)
