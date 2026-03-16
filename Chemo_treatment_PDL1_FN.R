# Partitioned survival model for immune checkpoint inhibitor treatment arm, using the dataset for NSCLC-specific LORIS

#STEP 1 - DATA PREPARATION

#install.packages(c("flexsurv", "haven", "pracma", "survminer"))

library(flexsurv)
library(haven)
library(dplyr)
library(readr)
library(ggplot2)
library(pracma)
library(survival)
library(survminer)

# Set up model inputs

data_file <- "C:\\Users\\GabriellaCulina-Jone\\OneDrive - London School of Hygiene and Tropical Medicine\\Desktop\\PhD\\LORIS\\LORIS results\\PDL1_FN.dta"  # <-- change to your CSV path

horizon_years <- 30              # lifetime horizon - based on Markov model, 30 years should be enough
cost_PFS <- 614                  # yearly cost for PFS health state (£)
cost_PD  <- 17380.79             # yearly cost for PD health state (£)
util_PFS <- 0.65
util_PD  <- 0.43


# Import and prepare data
dat <- read_dta(data_file)

# convert months -> years
dat <- dat %>%
  mutate(
    PFS_Years = PFS_Months / 12,
    OS_Years  = OS_Months  / 12,
    PFS_Event = as.numeric(PFS_Event),
    OS_Event  = as.numeric(OS_Event)
  )

# check for missing data 
if(any(is.na(dat$PFS_Years)) | any(is.na(dat$OS_Years))) {
  warning("You have missing data - check your dataset for missing data in PFS_Months and OS_Months!")
}


#STEP 2 - LANDMARK ANALYSIS

#Define the landmark
landmark <- 2/12

#Define OS landmark groups
dat$OS_Group <- NA

dat$OS_Group[dat$OS_Years >= landmark & dat$Responder == 1] <- "Responder"
dat$OS_Group[dat$OS_Years >= landmark & dat$Responder == 0] <- "Non-responder"
dat$OS_Group[dat$OS_Years < landmark & dat$OS_Event == 1] <- "Death before assessment"

# Survival times (from landmark if alive, else from baseline for early deaths)
dat$OS_Landtime <- ifelse(dat$OS_Group == "Death before assessment", dat$OS_Years, dat$OS_Years - landmark)
print(dat$OS_Landtime)

# Fit KM
fit_OS_land <- survfit(Surv(OS_Landtime, OS_Event) ~ OS_Group, data = dat)
print(fit_OS_land)

# ----- PFS landmark groups -----
dat$PFS_Group <- NA

dat$PFS_Group[dat$PFS_Years >= landmark & dat$Responder == 1] <- "Responder"
dat$PFS_Group[dat$PFS_Years >= landmark & dat$Responder == 0] <- "Non-responder"
dat$PFS_Group[dat$PFS_Years < landmark & dat$PFS_Event == 1] <- "Death before assessment"

dat$PFS_Landtime <- ifelse(dat$PFS_Group == "Death before assessment", dat$PFS_Years, dat$PFS_Years - landmark)

fit_PFS_land <- survfit(Surv(PFS_Landtime, PFS_Event) ~ PFS_Group, data = dat)

# ----- Plots side by side -----
#plot_OS <- ggsurvplot(
#  fit_OS_land,
#  data = dat,
#  risk.table = TRUE,
#  pval = TRUE,
#  conf.int = TRUE,
#  legend.title = "Group",
#  legend.labs = c("Early death", "Non-responder", "Responder"),
#  xlab = "Time since landmark (years)",
#  ylab = "Overall survival probability",
#  palette = c("black", "#E64B35FF", "#4DBBD5FF")
#)

#plot_PFS <- ggsurvplot(
#  fit_PFS_land,
#  data = dat,
#  risk.table = TRUE,
#  pval = TRUE,
#  conf.int = TRUE,
#  legend.title = "Group",
#  legend.labs = c("Early death", "Non-responder", "Responder"),
#  xlab = "Time since landmark (years)",
#  ylab = "Progression-free survival probability",
#  palette = c("black", "#E64B35FF", "#4DBBD5FF")
#)

# Arrange plots side by side
#library(gridExtra)
#grid.arrange(plot_OS$plot, plot_PFS$plot, ncol = 2)

# STEP 3 - CHECK MOST APPROPRIATE DISTRIBUTION
#Candidate distribution comparison (AIC & BIC)


dists <- c("exponential", "weibull", "weibullPH", "gompertz", "lognormal", "loglogistic", "gengamma")

fit_models <- function(time_col, event_col, data, dists) {
  fits <- list()
  for (d in dists) {
    cat("\nTrying distribution:", d, "\n")
    mod <- try(flexsurvreg(Surv(data[[time_col]], data[[event_col]]) ~ 1, data = data, dist = d),
               silent = TRUE)
    if (!inherits(mod, "try-error")) {
      fits[[d]] <- mod
      cat("  -> success\n")
    } else {
      cat("  -> fit failed for", d, "\n")
    }
  }
  return(fits)
}

fits_OS  <- fit_models("OS_Years",  "OS_Event",  dat, dists)
fits_PFS <- fit_models("PFS_Years", "PFS_Event", dat, dists)

extract_fit_stats <- function(fits) {
  df <- data.frame(
    dist = names(fits),
    AIC  = sapply(fits, function(x) if(inherits(x, "flexsurvreg")) AIC(x) else NA),
    BIC  = sapply(fits, function(x) if(inherits(x, "flexsurvreg")) BIC(x) else NA),
    stringsAsFactors = FALSE
  )
  df <- df[order(df$AIC), ]
  return(df)
}

cat("\n--- OS fit stats (lower AIC better) ---\n")
aicbic_OS <- extract_fit_stats(fits_OS)
print(aicbic_OS)

cat("\n--- PFS fit stats (lower AIC better) ---\n")
aicbic_PFS <- extract_fit_stats(fits_PFS)
print(aicbic_PFS)


# STEP 4 - CHOOSE DISTRIBUTION FOR PARTSA


if (nrow(aicbic_OS) >= 1) {
  chosen_os_dist <- aicbic_OS$dist[1]
} else {
  stop("No OS fits available to choose from.")
}
if (nrow(aicbic_PFS) >= 1) {
  chosen_pfs_dist <- aicbic_PFS$dist[1]
} else {
  stop("No PFS fits available to choose from.")
}

cat(sprintf("\nAutomatically chosen distributions (by lowest AIC): OS = %s ; PFS = %s\n",
            chosen_os_dist, chosen_pfs_dist))


# Assign the chosen fits
fit_os  <- fits_OS[[chosen_os_dist]]
fit_pfs <- fits_PFS[[chosen_pfs_dist]]


# STEP 5 - PREPARE TIME GRID AND SURVIVAL PROBABILITIES


horizon <- horizon_years
time_grid <- seq(0, horizon, by = 0.1)  # fine grid for integration

# Helper to safely extract survival vector (handles "est" or "surv" column names)
extract_surv_vector <- function(fit_obj, times) {
  summ <- summary(fit_obj, t = times, type = "survival")
  surv_vec <- sapply(summ, function(x) {
    if ("est" %in% names(x)) return(x$est)
    if ("surv" %in% names(x)) return(x$surv)
    stop("No survival column found in summary output")
  })
  return(as.numeric(surv_vec))
}

S_os  <- extract_surv_vector(fit_os, time_grid)
S_pfs <- extract_surv_vector(fit_pfs, time_grid)


# STEP 6 - PARTITION SURVIVAL PROPORTIONS

PFS_prob  <- S_pfs
PD_prob   <- pmax(0, S_os - S_pfs)
Dead_prob <- pmax(0, 1 - S_os)

# Print a short sanity check (first 5 values)
cat("\nSanity check (first 5 time points):\n")
print(data.frame(time = time_grid[1:5], S_os = S_os[1:5], S_pfs = S_pfs[1:5],
                 PFS = PFS_prob[1:5], PD = PD_prob[1:5], Dead = Dead_prob[1:5]))


# small base-R trapezoid function (no external package needed)

trapz <- function(x, y) {
  if(length(x) != length(y)) stop("x and y must have same length in trapz")
  idx <- 2:length(x)
  sum((x[idx] - x[idx - 1]) * (y[idx] + y[idx - 1]) / 2)
}

# Time spent in each state (undiscounted)
time_in_PFS  <- trapz(time_grid, PFS_prob)
time_in_PD   <- trapz(time_grid, PD_prob)
time_in_dead <- trapz(time_grid, Dead_prob)

# Print times
cat(sprintf("\nUndiscounted time in PFS: %.3f years\n", time_in_PFS))
cat(sprintf("Undiscounted time in PD:  %.3f years\n", time_in_PD))
cat(sprintf("Undiscounted time dead:   %.3f years\n", time_in_dead))


# STEP 7 - COSTS AND QALYS (UNDISCOUNTED AND DISCOUNTED)

# Undiscounted totals
total_costs <- time_in_PFS * cost_PFS + time_in_PD * cost_PD
total_qalys <- time_in_PFS * util_PFS + time_in_PD * util_PD

# Discounting (continuous via time grid)
disc_rate <- 0.035
disc_factor <- 1 / ((1 + disc_rate) ^ time_grid)  # vector same length as time_grid

time_in_PFS_disc <- trapz(time_grid, PFS_prob * disc_factor)
time_in_PD_disc  <- trapz(time_grid, PD_prob * disc_factor)

total_costs_disc <- time_in_PFS_disc * cost_PFS + time_in_PD_disc * cost_PD
total_qalys_disc <- time_in_PFS_disc * util_PFS + time_in_PD_disc * util_PD


# STEP 8 - BETTER PRESENTATION OF OUTPUTS

cat("\n--- RESULTS ---\n")
cat(sprintf("Chosen OS dist: %s\n", chosen_os_dist))
cat(sprintf("Chosen PFS dist: %s\n\n", chosen_pfs_dist))

cat(sprintf("Undiscounted Lifetime Costs: £%.0f\n", total_costs))
cat(sprintf("Undiscounted Lifetime QALYs: %.4f\n", total_qalys))

cat(sprintf("\nDiscounted (%.2f%%) Lifetime Costs: £%.0f\n", disc_rate * 100, total_costs_disc))
cat(sprintf("Discounted (%.2f%%) Lifetime QALYs: %.4f\n", disc_rate * 100, total_qalys_disc))