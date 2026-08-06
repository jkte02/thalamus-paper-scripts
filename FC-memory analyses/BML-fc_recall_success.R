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
master_data <- read_rds("fc_master_dataset.rds")
master_data$roi_pair <- as.factor(master_data$roi_pair) # Make sure that "roi_pair" is coded as a factor

# Check standard deviation of `fc_mc` predictor
sd(master_data$fc_mc, na.rm = TRUE)

#### Define the Bayesian model with separate and nested random effects ####
bayesian_model <- brm(
  formula = bf(
    event_recalled ~ 1 + delay + # Replace with "1 + fc_mc * delay + fc_mc:window + fc_mc:delay:window +" to include population-level effects
      
      # ROI-decomposed random intercepts (ξ₀ᵢ + ξ₀ⱼ) and FC slopes (ξ₁ᵢ + ξ₁ⱼ)
      (1 + fc_mc + fc_mc:delay + fc_mc:window + fc_mc:delay:window | mm(net1_label, net2_label)) + # Matrix-based ROI pair formulation; consider adding "weights = cbind(w, w), scale = FALSE" in future
      
      # # Residual ROI-pair-specific intercepts (η₀ᵢⱼ) and slopes (η₁ᵢⱼ)
      # (1 + fc_mc + fc_mc:delay + fc_mc:window + fc_mc:delay:window | roi_pair) +
      
      # Subject- and event-level variation
      (1 + delay | subject) + # Random intercepts and slopes for delay per subject
      (1 | event_label) # Separate random intercepts for each event label
  ),
  family = bernoulli("logit"), 
  data = master_data,
  prior = c(
    # 1) Weakly informative prior on the overall intercept (log-odds scale).
    #    Recommendation suggests "improper flat" or "weakly informative".
    #    Modern guidance recommends using a Student-t distribution with df 
    #    between 3 and 7 for robust but not overly heavy tails.
    #    Here we use df=5, mean=0, scale=2.5. The scale of 2.5 is a common "weakly
    #    informative" choice for coefficients on the log-odds scale, especially if
    #    predictors are centered and scaled (Gelman et al., 2008)
    set_prior("student_t(5, 0, 2.5)", class = "Intercept"), 
    
    # 2) Weakly informative priors on population-level (fixed) slopes.
    #    Same idea: For logistic regression, the same Student-t(5,0,2.5) works well, providing
    #    moderate regularization. Using df=5 avoids the extremely heavy tails of a 
    #    Cauchy (df=1) but still remains more robust than a Normal. You can pick
    #    any df between 3 and 7, depending on how heavy-tailed you need the prior
    #    to be. The scale=2.5 here corresponds to Gelman et al.'s original advice
    #    for standard logistic regressions (with predictors scaled to about 0.5 SD).
    set_prior("student_t(5, 0, 2.5)", class = "b"),
    
    # 3) For each group's random-effect standard deviations, we follow the
    #    "half-t" or "half-normal" style recommended by Stan devs. brms uses
    #    the *absolute value* of a Student-t or Gaussian to enforce positivity.
    #    e.g., student_t(3, 0, 2.5) or student_t(3, 0, 1) is a common 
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
    set_prior("lkj(1)", class = "cor", group = "subject")
    #set_prior("lkj(1)", class = "cor", group = "event_label")
    
    # 5) In a Gaussian model, we would also set a prior on sigma (residual SD)
    #    such as half-Cauchy or half-Student-t, but for a Bernoulli(logit) model
    #    there is no separate sigma parameter--so no need here.
    ),
  chains = 4,
  iter = 4000,
  warmup = 2000,
  backend = "cmdstanr",
  threads = threading(threads = 4), # Enables within-chain parallelization
  refresh = 100, # Provides verbose output every 100 iterations
  #control = list(adapt_delta = 0.99, max_treedepth = 15), # Manually tune HMC step size and trajectory depth when default settings encounter issues (e.g., to avoid divergences)
  seed = 123
)

# Double-check priors used
prior_summary(bayesian_model)

# Save the model
write_rds(bayesian_model, file = "BML_fc_recall_success_model.rds")

###########################
#### MODEL DIAGNOSTICS ####
###########################

# Load relevant model
bayesian_model <- read_rds("BML_fc_recall_success_model.rds")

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
