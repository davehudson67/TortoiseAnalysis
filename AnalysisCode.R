# ==============================================================================
# LIBRARIES & DATA PREPARATION
# ==============================================================================
library(tidyverse)
library(nimble)
library(coda)
library(ggforce)
library(patchwork)
library(scales)

# Load raw data
torts <- readRDS("torts.rds")
M <- readRDS("M.rds")

# Filter for Wet season
M <- M %>% filter(Season == "Wet", .preserve = TRUE)
torts <- torts %>% filter(season == "Wet", .preserve = TRUE)

# Clean and format dataframes
torts <- mutate(torts, across(where(is.factor), as.character)) %>%
  as_tibble() %>%
  rename(Season = season) %>%
  dplyr::select(!c(occasion, Occasion))

M <- mutate(M, across(where(is.factor), as.character)) %>%
  as_tibble() %>%
  separate(Occasion, into = c("Year", "Season"), sep = "_") %>%
  mutate(Year = as.numeric(Year)) %>%
  rename(SectionCode = site) %>%
  dplyr::select(!c(M))

# Adjust VegType values to match reference
torts <- torts %>%
  mutate(VegType = case_when(
    VegType == "CRB" ~ "EXP",
    VegType == "CSB" ~ "SND",
    VegType == "MSC" ~ "SMX",
    TRUE ~ VegType 
  ))

# Generate unique occasion IDs and join to torts
M <- mutate(M, occasion = 1:n())
torts <- left_join(torts, dplyr::select(M, !c(count, Transect)), 
                   by = c("SectionCode", "VegType", "Season", "Year"))

# Create numerical indices for NIMBLE
M <- mutate(M, 
            site = as.numeric(factor(SectionCode)),
            season = as.numeric(factor(Season)) - 1,
            vegtype = as.numeric(factor(VegType)))

# ==============================================================================
# NIMBLE MODEL DEFINITION (HYBRID HDS)
# ==============================================================================
code <- nimbleCode({
  # 1. Observation Model (Distance Likelihood)
  C <- 10000
  for(i in 1:nind) {
    # Conditional likelihood of distances given detection
    rate_ind[i] <- -((-d_ind[i]^2 / (2 * sigma[occasion_ind[i]]^2)) - 
                       log(pbar[occasion_ind[i]]) - log(B)) + C
    y_ind[i] ~ dpois(rate_ind[i])
  }
  
  # 2. State Model (Abundance Likelihood)
  for(s in 1:nocc) {
    n[s] ~ dbin(pbar[s], N[s])
    N[s] ~ dbin(psi[s], M_super)
    
    # Integrated detection probability (Half-Normal)
    pbar[s] <- sqrt_2_pi * sigma[s] * (pnorm(B, 0, sigma[s]) - 0.5) / B
    
    log(sigma[s]) <- beta[vegtype_occ[s]]
    logit(psi[s]) <- gamma_occ[s]
  }
  
  # 3. Priors & Hierarchy
  for(v in 1:nvegtype) { beta[v] ~ dnorm(0, sd = 10) }
  
  sigma_gamma ~ dexp(1)
  
  for(i in 1:nsites) {
    gamma_mn[i] ~ dnorm(0, sd = 10)
    for(j in 1:nocc_sites[i]) {
      gamma_occ[cocc_sites[i] + j] ~ dnorm(gamma_mn[i], sd = sigma_gamma)
    }
  }
})

# Constants and Data
consts <- list(
  B = 50, 
  nind = nrow(torts), 
  occasion_ind = torts$occasion, 
  nocc = nrow(M),
  vegtype_occ = M$vegtype,
  nvegtype = max(M$vegtype),
  nsites = max(M$site),
  nocc_sites = group_by(M, site) %>% count() %>% pluck("n"),
  cocc_sites = group_by(M, site) %>% count() %>% ungroup() %>% 
    mutate(n = cumsum(n)) %>% pluck("n") %>% {c(0, .[-length(.)])},
  sqrt_2_pi = sqrt(2 * pi),
  M_super = 200
)

data <- list(
  y_ind = rep(0, nrow(torts)), 
  d_ind = torts$DistFromTransect, 
  n = M$count
)

# Define model
model <- nimbleModel(code = code, constants = consts, data = data)

# Initial Values Function
get_inits <- function(data, consts, model) {
  valid <- 0
  while(valid == 0) {
    inits_list <- list(
      beta = rnorm(consts$nvegtype, 0, sd = 0.5),
      gamma_mn = rnorm(consts$nsites, 0, sd = 0.5),
      sigma_gamma = rexp(1),
      gamma_occ = rnorm(consts$nocc, 0, 0.5),
      N = round(runif(length(data$n), data$n, consts$M_super))
    )
    model$setInits(inits_list)
    valid <- ifelse(is.finite(model$calculate()), 1, 0)
  }
  return(inits_list)
}

inits_all <- list(get_inits(data, consts, model), 
                  get_inits(data, consts, model), 
                  get_inits(data, consts, model))

# ==============================================================================
# MCMC EXECUTION
# ==============================================================================
out1 <- nimbleMCMC(code = code, data = data, constants = consts, 
                   inits_all, 
                   monitors = c("sigma", "psi", "N", "pbar", "beta", "gamma_occ", "gamma_mn", "sigma_gamma"),
                   nburnin = 75000, niter = 250000, nchains = 2, thin = 20, 
                   samplesAsCodaMCMC = TRUE)

#saveRDS(out1, "Hybrid_Model_Final_Run.rds")
#out1 <- readRDS("Hybrid_Model_Final_Run.rds")

# ==============================================================================
# POPULATION EXTRAPOLATION
# ==============================================================================
n_samples <- as.matrix(out1) %>%
  as_tibble() %>%
  dplyr::select(starts_with("N[")) %>%
  mutate(iteration = row_number()) %>%
  pivot_longer(-iteration, names_to = "occasion", values_to = "N_val") %>%
  mutate(occasion = as.numeric(str_extract(occasion, "\\d+")))

# Habitat proportions (Alphabetical: CHP, EXP, GRA, MAN, OMX, PEM, SMX, SND)
veg_lookup <- tibble(
  VegType = levels(factor(M$VegType)),
  Prop = c(0.033, 0.131, 0.031, 0.113, 0.165, 0.232, 0.274, 0.020)
)

# Join with Metadata and Calculate
total_atoll_area <- 150.75
section_area_km2 <- 0.005

island_estimates <- n_samples %>%
  left_join(M, by = "occasion") %>%
  group_by(iteration, Year, VegType) %>%
  summarise(avg_N = mean(N_val), .groups = "drop") %>%
  left_join(veg_lookup, by = "VegType") %>% 
  mutate(
    density_km2 = avg_N / section_area_km2,
    veg_total = density_km2 * (total_atoll_area * Prop)
  ) %>%
  group_by(iteration, Year) %>%
  summarise(total_pop = sum(veg_total), .groups = "drop")

# Check the results
island_summary <- island_estimates %>%
  group_by(Year) %>%
  summarise(
    median_pop = median(total_pop),
    LCI = quantile(total_pop, 0.025),
    UCI = quantile(total_pop, 0.975)
  )

# ==============================================================================
# VISUALIZATIONS
# ==============================================================================

# --- FIG 2: Population Violin  ---
stable_mu <- island_estimates %>% filter(Year != 2022) %>% 
  summarise(mu = mean(total_pop), sd = sd(total_pop))

p_fig2 <- ggplot(island_estimates, aes(x = factor(Year), y = total_pop, fill = factor(Year == 2022))) +
  annotate("rect", xmin = -Inf, xmax = Inf, ymin = stable_mu$mu - stable_mu$sd, 
           ymax = stable_mu$mu + stable_mu$sd, fill = "darkred", alpha = 0.1) +
  geom_violin(alpha = 0.6, color = NA, trim = FALSE) +
  stat_summary(fun.min = function(x) quantile(x, 0.025), 
               fun.max = function(x) quantile(x, 0.975),
               geom = "errorbar", width = 0.15, size = 0.7) +
  stat_summary(fun = median, geom = "point", size = 2.5) +
  geom_hline(yintercept = stable_mu$mu, linetype = "dashed", color = "darkred") +
  scale_fill_manual(values = c("FALSE" = "steelblue", "TRUE" = "grey70"), guide = "none") +
  labs(x = "Survey Year (Wet Season)", y = "Population Estimate") + 
  theme_bw() +
  theme(text = element_text(size = 15))

# --- FIG 4: Beta (Detection) Violins ---
beta_samples <- as.matrix(out1) %>% as_tibble() %>% select(starts_with("beta"))
colnames(beta_samples) <- levels(factor(M$VegType))

p_fig3 <- beta_samples %>%
  pivot_longer(everything(), names_to = "VegType", values_to = "val") %>%
  ggplot(aes(x = VegType, y = val, fill = VegType)) +
  geom_violin(alpha = 0.7) + stat_summary(fun = median, geom = "point") +
  labs(x = "Habitat", y = expression(beta)) + 
  theme_bw() + theme(legend.position = "none")

# --- FIG 3: Habitat Abundance (State Process) ---
p_fig4 <- n_samples %>%
  left_join(M %>% select(occasion, VegType), by = "occasion") %>%
  group_by(iteration, VegType) %>%
  summarise(mean_N = mean(N_val), .groups = "drop") %>%
  ggplot(aes(x = VegType, y = mean_N, fill = VegType)) +
  geom_violin(alpha = 0.7, trim = FALSE) +
  stat_summary(fun.min = ~quantile(., 0.025), fun.max = ~quantile(., 0.975), 
               geom = "errorbar", width = 0.2) +
  stat_summary(fun = median, geom = "point") +
  labs(x = "Habitat", y = "Individuals per 50m section") + 
  theme_bw() + theme(legend.position = "none")

# --- SM: Distance Fit (10m Bins) ---
sigma_mu <- beta_samples %>% pivot_longer(everything()) %>% 
  group_by(name) %>% summarise(s = mean(exp(value)))

curve_data <- sigma_mu %>% group_by(name) %>% 
  reframe(dist = seq(0, 50, 1), prob = exp(-dist^2 / (2 * s^2)))

p_sm_fit <- ggplot() +
  geom_histogram(data = torts, aes(x = DistFromTransect, y = after_stat(density) * (1/max(after_stat(density)))), 
                 binwidth = 10, fill = "grey80", boundary = 0) +
  geom_line(data = curve_data, aes(x = dist, y = prob, color = name), size = 1) +
  facet_wrap(~name) + labs(x = "Distance (m)", y = "Detection Prob") + 
  theme_bw() + theme(legend.position = "none")

# --- SM: Global SD (sigma_gamma) ---
p_sm_sig_gam <- as.matrix(out1) %>% as_tibble() %>%
  ggplot(aes(x = sigma_gamma)) + geom_density(fill = "steelblue", alpha = 0.5) +
  labs(x = "Global SD (sigma_gamma)", title = "Site-level Variability Signal") + theme_bw()

# Display
(p_fig2 | p_fig3) / (p_fig4 | p_sm_sig_gam)
print(p_sm_fit)
