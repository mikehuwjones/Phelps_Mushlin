# phelps_mushlin_workflow.R
# Implements Phelps & Mushlin (1988) two-hurdle evaluation:
#  - Hurdle I: EVPI (perfect information) screening
#  - Hurdle II: EVCI using observed ROC and optimal operating points
#
# Usage:
#  - Provide subgroup input as a data.frame (see example below)
#  - Provide an ROC data.frame with columns: fpr (q = false positive rate), tpr (p = sensitivity)
#
# Required libraries: ggplot2 (for plotting). If not installed, uncomment the install lines.

# if (!requireNamespace("ggplot2", quietly = TRUE)) install.packages("ggplot2")
library(ggplot2)

##### Helper functions #####

# Expected utility of always treating given subgroup parameters
EU_always_treat <- function(f, U_S_T, U_H_T) {
  f * U_S_T + (1 - f) * U_H_T
}

# Expected utility of never treating (no treatment) given subgroup params
EU_always_notreat <- function(f, U_S_N, U_H_N) {
  f * U_S_N + (1 - f) * U_H_N
}

# Expected utility when using a (possibly imperfect) test with sensitivity p and false-positive q
EU_with_test <- function(f, p, q, U_S_T, U_S_N, U_H_T, U_H_N) {
  # outcomes:
  # sick & test positive -> treated: f * p * U_S_T
  # sick & test negative -> not treated: f * (1-p) * U_S_N
  # healthy & test positive -> treated: (1-f) * q * U_H_T
  # healthy & test negative -> not treated: (1-f) * (1-q) * U_H_N
  f * p * U_S_T + f * (1 - p) * U_S_N + (1 - f) * q * U_H_T + (1 - f) * (1 - q) * U_H_N
}

# EVPI per person (perfect information)
# = expected utility with perfect info - best fixed policy utility (treat-all or treat-none)
EVPI_per_person <- function(f, U_S_T, U_S_N, U_H_T, U_H_N) {
  EU_perfinfo <- f * max(U_S_T, U_S_N) + (1 - f) * max(U_H_T, U_H_N)
  EU_best_fixed <- max(EU_always_treat(f, U_S_T, U_H_T),
                       EU_always_notreat(f, U_S_N, U_H_N))
  EVPI <- EU_perfinfo - EU_best_fixed
  return(EVPI)
}

# EVCI per person for an imperfect test (before subtracting rescaled test cost)
# EVCI = expected utility with test - expected utility under best fixed policy (without test)
EVCI_per_person_raw <- function(f, p, q, U_S_T, U_S_N, U_H_T, U_H_N) {
  EU_test <- EU_with_test(f, p, q, U_S_T, U_S_N, U_H_T, U_H_N)
  EU_best_fixed <- max(EU_always_treat(f, U_S_T, U_H_T),
                       EU_always_notreat(f, U_S_N, U_H_N))
  return(EU_test - EU_best_fixed)
}

# Net EVCI per person after subtracting rescaled per-test cost (cost converted to utility units)
# rescaled_test_cost = g * C_t + U_r  (U_r is any direct utility harm from testing)
EVCI_per_person_net <- function(f, p, q, U_S_T, U_S_N, U_H_T, U_H_N, rescaled_test_cost) {
  raw <- EVCI_per_person_raw(f, p, q, U_S_T, U_S_N, U_H_T, U_H_N)
  return(raw - rescaled_test_cost)
}

# Numerical derivative dp/dq for an empirical ROC (ordered by increasing q)
roc_dp_dq <- function(roc_df) {
  # expects roc_df with columns q (fpr) and p (tpr), sorted by q ascending
  q <- roc_df$q
  p <- roc_df$p
  n <- length(q)
  deriv <- rep(NA_real_, n)
  # central differences for interior points, forward/backward for edges
  if (n >= 2) {
    for (i in seq_len(n)) {
      if (i == 1) {
        deriv[i] <- (p[i+1] - p[i]) / (q[i+1] - q[i])
      } else if (i == n) {
        deriv[i] <- (p[i] - p[i-1]) / (q[i] - q[i-1])
      } else {
        deriv[i] <- (p[i+1] - p[i-1]) / (q[i+1] - q[i-1])
      }
    }
  }
  return(deriv)
}

# Find the ROC point whose dp/dq is closest to the target slope (slope_target).
# Returns index and the roc point (q,p) and the derivative at that point.
roc_find_optimal_point <- function(roc_df, slope_target) {
  # Ensure sorted by q ascending
  roc_df <- roc_df[order(roc_df$q), ]
  deriv <- roc_dp_dq(roc_df)
  # we are matching dp/dq to slope_target
  # if deriv contains NA (single-point ROC), pick max p
  if (all(is.na(deriv))) {
    best_idx <- which.max(roc_df$p)
  } else {
    # choose index minimizing absolute difference
    diffs <- abs(deriv - slope_target)
    diffs[is.na(diffs)] <- Inf
    best_idx <- which.min(diffs)
  }
  return(list(index = best_idx,
              q = roc_df$q[best_idx],
              p = roc_df$p[best_idx],
              dpdq = deriv[best_idx],
              roc = roc_df))
}

##### Main workflow function #####

phelps_mushlin_workflow <- function(subgroups_df,
                                    roc_df,
                                    g = 1.0,          # marginal health gain per unit currency (convert money -> utility)
                                    test_cost_per_use = 0.0,    # monetary cost per test (C_t)
                                    test_direct_utility_harm = 0.0, # U_r
                                    fixed_device_cost = 0.0     # one-time or annualized fixed device cost (in monetary units)
) {
  # Inputs:
  #  subgroups_df should include columns:
  #   id (optional), n (size), f (disease prior), U_S_T, U_S_N, U_H_T, U_H_N, C_S_T (optional), C_S_N (optional), C_H_T, C_H_N
  #   (costs included only if you want to inspect cost-transformed utilities, but the code below mainly uses utilities)
  #
  #  roc_df: data.frame with columns q (false positive rate = 1 - specificity) and p (sensitivity = tpr).
  #         Must be reasonably dense to allow slope matching.
  #
  #  g: scalar to convert monetary test costs into utility units via (g * test_cost_per_use)
  #  test_direct_utility_harm: U_r (utility loss from testing itself)
  #
  # Output: list containing subgroup-level EVPI, chosen ROC points, EVCI, and summaries.
  
  # Rescaled per-test cost in utility units:
  rescaled_test_cost <- g * test_cost_per_use + test_direct_utility_harm
  
  # Prepare output containers
  K <- nrow(subgroups_df)
  out <- subgroups_df
  out$EVPI_per_person <- NA_real_
  out$EVPI_total <- NA_real_
  out$eligible_for_testing <- FALSE
  out$target_slope <- NA_real_
  out$roc_idx <- NA_integer_
  out$roc_q <- NA_real_
  out$roc_p <- NA_real_
  out$roc_dpdq <- NA_real_
  out$EVCI_per_person_raw <- NA_real_
  out$EVCI_per_person_net <- NA_real_
  out$EVCI_total_net <- NA_real_
  
  # Compute EVPI per group
  for (i in seq_len(K)) {
    row <- subgroups_df[i, ]
    f <- row$f
    # utilities
    U_S_T <- row$U_S_T; U_S_N <- row$U_S_N; U_H_T <- row$U_H_T; U_H_N <- row$U_H_N
    evpi_pp <- EVPI_per_person(f, U_S_T, U_S_N, U_H_T, U_H_N)
    out$EVPI_per_person[i] <- evpi_pp
    out$EVPI_total[i] <- evpi_pp * row$n
    # eligibility heuristic: EVPI > 0 and the subgroup prior is in a region where test could change action
    out$eligible_for_testing[i] <- (evpi_pp > 0)
  }
  
  # Population EVPI (sum across those where EVPI>0)
  PEVPI <- sum(out$EVPI_total, na.rm = TRUE)
  
  # Compare PEVPI to total rescaled device cost:
  # Convert fixed device cost to utility units via g
  total_fixed_rescaled <- g * fixed_device_cost
  # For per-use costs we will compare against EVCI later. Here Hurdle I uses EVPI vs fixed device cost (and maybe expected per-use costs if you want)
  Hurdle_I_pass <- (PEVPI >= total_fixed_rescaled)
  
  # HURDLE II: For each subgroup that is eligible, find optimal ROC point via slope condition and compute EVCI
  for (i in seq_len(K)) {
    if (!out$eligible_for_testing[i]) next
    row <- subgroups_df[i, ]
    f <- row$f
    # compute slope target: dp/dq = - ((1-f)*(ΔU_H - g ΔC_H)) / ( f*(ΔU_S - g ΔC_S) )
    # If the user hasn't provided costs C_S_T etc, we'll compute slope using utilities only (ΔU)
    # Allow optional costs if provided (C_S_T etc) - but normally we map costs into utility using g beforehand, so we accept that U's incorporate cost tradeoffs if user wants.
    # Here we follow the form from Phelps & Mushlin but in a practical implementation we use:
    deltaU_S <- row$U_S_T - row$U_S_N
    deltaU_H <- row$U_H_N - row$U_H_T
    # If costs provided and you want to include them, compute deltaC and subtract g * deltaC from deltaU terms.
    # Check for presence of cost columns:
    if (all(c("C_S_T","C_S_N","C_H_T","C_H_N") %in% names(row))) {
      deltaC_S <- row$C_S_T - row$C_S_N
      deltaC_H <- row$C_H_T - row$C_H_N
      adj_deltaU_S <- deltaU_S - g * deltaC_S
      adj_deltaU_H <- deltaU_H - g * deltaC_H
    } else {
      adj_deltaU_S <- deltaU_S
      adj_deltaU_H <- deltaU_H
    }
    # slope_target:
    # guard against division by zero: if denominator near zero, set slope_target to +-Inf accordingly
    denom <- f * adj_deltaU_S
    numer <- (1 - f) * adj_deltaU_H
    if (abs(denom) < 1e-12) {
      slope_target <- ifelse(numer > 0, -Inf, Inf)
    } else {
      slope_target <- - numer / denom
    }
    out$target_slope[i] <- slope_target
    
    # find best ROC point
    roc_choice <- roc_find_optimal_point(data.frame(q = roc_df$q, p = roc_df$p), slope_target)
    out$roc_idx[i] <- roc_choice$index
    out$roc_q[i] <- roc_choice$q
    out$roc_p[i] <- roc_choice$p
    out$roc_dpdq[i] <- roc_choice$dpdq
    
    # compute EVCI raw and net per person
    evci_raw_pp <- EVCI_per_person_raw(f, roc_choice$p, roc_choice$q,
                                       row$U_S_T, row$U_S_N, row$U_H_T, row$U_H_N)
    evci_net_pp <- evci_raw_pp - rescaled_test_cost
    out$EVCI_per_person_raw[i] <- evci_raw_pp
    out$EVCI_per_person_net[i] <- evci_net_pp
    out$EVCI_total_net[i] <- evci_net_pp * row$n
  }
  
  PEVCI_net <- sum(out$EVCI_total_net, na.rm = TRUE)
  # Compare PEVCI_net against total fixed device cost (rescaled) + maybe other program costs:
  Hurdle_II_pass <- (PEVCI_net >= total_fixed_rescaled)
  
  # Build summary
  summary <- list(
    subgroup_table = out,
    PEVPI = PEVPI,
    total_fixed_rescaled = total_fixed_rescaled,
    Hurdle_I_pass = Hurdle_I_pass,
    PEVCI_net = PEVCI_net,
    Hurdle_II_pass = Hurdle_II_pass,
    rescaled_test_cost = rescaled_test_cost
  )
  return(summary)
}

##### Example usage #####
# Example subgroups: two subgroups A and B
# Utilities are on the same scale (e.g., QALY units or some utility scale)
subgroups <- data.frame(
  id = c("A","B","C"),
  n = c(15000, 10000,5000),
  f = c(0.05, 0.25, 0.60),       # priors
  U_S_T = c(0.7, 0.75, 0.8),     # sick & treated
  U_S_N = c(0.2, 0.3, 0.4),      # sick & not treated
  U_H_T = c(0.9, 0.9, 0.9),     # healthy & treated (treatment harms)
  U_H_N = c(1.0, 1.0, 1.0),     # from your files
  C_S_T = c(364429,364429,364429),     
  C_S_N = c(73297,73297,73297),
  C_H_T = c(49304,49304,49304),
  C_H_N = c(7970,7970,7970)
)

# Example empirical ROC: q = false positive rate from 0..1, p = sensitivity
# (In practice supply a dense ROC from your accuracy study)
roc_example <- data.frame(
  q = seq(0, 1, length.out = 201)
)
# Example parametric ROC curve: p = ROC curve shape (for demo, use sqrt)
roc_example$p <- (1 - exp(-3*roc_example$q)) # toy ROC (not realistic) -- replace with measured ROC

# Run workflow with example parameters:
# Suppose g = 0.00002 (if test cost in £ and we want utility units), but here we'll keep g=1 for simplicity
res <- phelps_mushlin_workflow(subgroups_df = subgroups,
                               roc_df = roc_example,
                               g = 1.0,
                               test_cost_per_use = 0.01,  # per-test monetary cost
                               test_direct_utility_harm = 0.0,
                               fixed_device_cost = 800.0)

# Print summary tables
print("Population-level results:")
print(sprintf("PEVPI (sum of EVPI across eligible groups): %g", res$PEVPI))
print(sprintf("Total fixed device cost (rescaled): %g", res$total_fixed_rescaled))
print(sprintf("Hurdle I pass? %s", ifelse(res$Hurdle_I_pass, "YES", "NO")))
print(sprintf("PEVCI (net, population): %g", res$PEVCI_net))
print(sprintf("Hurdle II pass? %s", ifelse(res$Hurdle_II_pass, "YES", "NO")))

print("Per-subgroup table:")
print(res$subgroup_table)

# Optional: ROC plot with chosen points
roc_df <- data.frame(q = roc_example$q, p = roc_example$p)
# collect chosen points
chosen_pts <- na.omit(data.frame(id = res$subgroup_table$id,
                                 q = res$subgroup_table$roc_q,
                                 p = res$subgroup_table$roc_p))
ggplot(roc_df, aes(x = q, y = p)) +
  geom_line() +
  geom_point(data = chosen_pts, aes(x = q, y = p), size = 3) +
  geom_text(data = chosen_pts, aes(x = q, y = p, label = id), nudge_y = -0.03) +
  labs(x = "False positive rate (q = 1 - specificity)",
       y = "Sensitivity (p = TPR)",
       title = "ROC curve and chosen operating points (slope condition)") +
  theme_minimal()
