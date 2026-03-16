#INTRODUCTION
#Here, I'll go through the equations in the introduction and see what that tells us.

# Here I've defined lamda, g and the cost of the test
lambda <- 50000 # £ per QALY 
g <- 1 / lambda # QALYs per £
C_test <- 121 # in £ 
Se <- 0.5688 # sensitivity of test
Sp <- 0.6970 # specificity of test
f <- 0.709

#Costs for the first 8 weeks before testing 
C_pre_ICI <- 13601.54
C_pre_Chem <- 2692.13

# PartSA outputs include QALYs (U_) and Costs (C_) by TRUE STATE x ACTION
# S = "Sick/Responder"; H = "Healthy/Non-responder"
U_ST <- 6.6665; C_ST <- 364429 + C_pre_ICI   # Responder + Treat (ICI) True Positive
U_SN <- 4.7616; C_SN <- 73297 + C_pre_ICI  # Responder + No treat (Chemo) False Positive
U_HT <- 0.3244; C_HT <- 49304 + C_pre_Chem  # Non-responder + Treat (ICI) False Negative
U_HN <- 0.2632; C_HN <- 7970 + C_pre_Chem  # Non-responder + No treat (Chemo) True Negative


#Derived differentials 

# ΔU_S = gain from treating responders
# ΔU_H = gain from NOT treating non-responders
dU_S <- U_ST - U_SN
dC_S <- C_ST - C_SN
dU_H <- U_HN - U_HT
dC_H <- C_HN - C_HT

#Equation 1A - Expected incremental utility of treating everyone versus treating no one.

Eq1A <- (f*dU_S) - ((1-f)*dU_H)


#Equation 1B - Expected incremental cost of treating everyone versus treating no one.

Eq1B <- (f*dC_S) - ((1-f)*dC_H)

#Equation 1D - identifies if fallback is TREAT ALL or TREAT NONE

Eq1D <- ((f*dU_S)-((1-f)*dU_H))/((f*dC_S)-((1-f)*dC_H))

Eq1D < g
#Therefore, TREAT ALL is the fallback, whihc is consistent with what we see in hurdle I and hurdle II later on.

#Equation 2 - decision rule when to treat without testing. 

f*(dU_S-g*dC_S) > ((1-f)*(dU_H-g*dC_H))

#False :. Don't treat without testing

#Equation 3 - Identify critical threshold of prior probability of response, at which there is no difference between TREAT ALL and TREAT NONE.
# If f > f_c then TREAT ALL
# If f < f_c then TREAT NONE

f_c <- (dU_H - g*dC_H)/((dU_H - g*dC_H)+(dU_S - g*dC_S))

f > f_c

f < f_c

#Equation 4 - When the fallback is TREAT ALL, use the test when the following is correct:

(-(1-Se)*f*(dU_S-g*dC_S)) + ((1-Sp)*(1-f)*(dU_H - g*dC_H)) > g*C_test

#Result is TRUE therefore, you do use the test at the current f of 0.709


#HURDLE I

#EVPI functions (This uses equations 9 & 10)
EVPI_NT <- function(f) f * (dU_S - g * dC_S) # No-Treat fallback
EVPI_T <- function(f) (1 - f) * (dU_H - g * dC_H) # Treat fallback
EVPI <- function(f) pmax(EVPI_NT(f), EVPI_T(f)) # Upper envelope

#Plot (like in Figure 4) the EVPI
f_grid <- seq(0, 1, by = 0.001)
evpi_fg <- EVPI(f_grid)
line_y <- g * C_test

op <- par(no.readonly = TRUE); on.exit(par(op))
par(mar = c(4.2, 4.6, 1.2, 1.2))
plot(f_grid, evpi_fg, type = "l", lwd = 3, col = "black",
     xlab = "Prior probability of responder (f)",
     ylab = "EVPI (QALYs per patient)",
     ylim = c(0, max(evpi_fg, line_y) * 1.1))
lines(f_grid, EVPI_NT(f_grid), lty = 3, col = "blue")
lines(f_grid, EVPI_T(f_grid), lty = 3, col = "red")
abline(h = line_y, lty = 2, col = "grey40")
legend("topright",
       legend = c("EVPI (upper envelope)", "EVPI_NT", "EVPI_T", "g × C_test"),
       lty = c(1,3,3,2), lwd = c(3,1,1,1),
       col = c("black","blue","red","grey40"), bty = "n")

#Hurdle I result
max_EVPI <- max(evpi_fg)
passes_H1  <- max_EVPI > line_y
break_even_px <- max_EVPI / g

cat("\n--- Hurdle I ---\n")
cat(sprintf("ΔU_S - gΔC_S = %.5f\n", dU_S - g*dC_S))
cat(sprintf("ΔU_H - gΔC_H = %.5f\n", dU_H - g*dC_H))
cat(sprintf("Max EVPI = %.5f QALYs; g×C_test = %.5f QALYs\n", max_EVPI, line_y))
cat(sprintf("Pass Hurdle I? %s\n", ifelse(passes_H1, "YES", "NO")))
cat(sprintf("Break-even test price = £%s\n", format(round(break_even_px,0), big.mark=",")))


#HURDLE II

#Test performance metrics
Se <- 0.5688 # sensitivity of test
Sp <- 0.6970 # specificity of test
f <- 0.709


# Set EVCI function (This uses equation 12)
EVCI <- function(f) {
  f*(1 - Se)*(dU_S - g*dC_S) + (1 - f)*(1 - Sp)*(dU_H - g*dC_H)
}

#Calculate across same f range used in Hurdle I 
evci_fg <- EVCI(f_grid)
EVCI_QALY <- EVCI(f)

#F1 and F2 boundaries

# EVCI when fallback strategy is NOT-TREAT (NT)
EVCI_NT <- function(f) {
  f * Se * (dU_S - g*dC_S) -
    (1 - f) * (1 - Sp) * (dU_H - g*dC_H)
}

# EVCI when fallback is TREAT (already defined as EVCI)
EVCI_T <- function(f) {
  f*(1 - Se)*(dU_S - g*dC_S) +
    (1 - f)*(1 - Sp)*(dU_H - g*dC_H)
}

FNT <- function(f) EVCI_NT(f) - g*C_test  # NT fallback crossing
FT <- function(f) EVCI_T(f)  - g*C_test  # T  fallback crossing

# Root finding in [0,1]
f1 <- tryCatch(uniroot(FNT, c(0,1))$root, error=function(e) NA)
f2 <- tryCatch(uniroot(FT, c(0,1))$root, error=function(e) NA)

cat("\n--- f1 and f2 boundaries ---\n")
cat(sprintf("f1 (switch NT → TEST): %.4f\n", f1))
cat(sprintf("f2 (switch TEST → TREAT): %.4f\n", f2))

# REMEMBER!
#   f < f1 → Do nothing
#   f1 < f < f2 → Test
#   f > f2 → Treat without test


#Draw out plot (like in Figure 4) but now with the EVCI
op <- par(no.readonly = TRUE); on.exit(par(op))
par(mar = c(4.2, 4.6, 1.2, 1.2))
plot(f_grid, evpi_fg, type = "l", lwd = 3, col = "black",
     xlab = "Prior probability of responder (f)",
     ylab = "Expected value (QALYs per patient)",
     ylim = c(0, max(evpi_fg, evci_fg, g*C_test) * 1.1))
lines(f_grid, evci_fg, col = "red", lwd = 3, lty = 2)
abline(h = g*C_test, lty = 3, col = "grey40")

legend("topright", bty = "n",
       legend = c("EVPI (perfect information)",
                  "EVCI (clinical test, imperfect)",
                  "g × C_test"),
       col = c("black","red","grey40"),
       lty = c(1,2,3), lwd = c(3,3,1))

abline(v = f1, col="blue", lty=2)
abline(v = f2, col="red",  lty=2)

text(f1, max(evci_fg)*0.9, "f1", col="blue", pos=4)
text(f2, max(evci_fg)*0.9, "f2", col="red", pos=4)


#Hurdle II results

passes_H2 <- EVCI_QALY > (g * C_test)
cat("\n--- Hurdle II (which uses EVCI) ---\n")
cat(sprintf("At f = %.2f:\n", f))
cat(sprintf("EVCI = %.6f QALYs | g × C_test = %.6f QALYs\n",
            EVCI_QALY, g*C_test))
cat(sprintf("Pass Hurdle II? %s\n", ifelse(passes_H2, "YES", "NO")))

#Negative gradient so the treat option is always the fallback.

#F1 and F2 boundaries

# EVCI when fallback strategy is NOT-TREAT (NT)
EVCI_NT <- function(f) {
  f * Se * (dU_S - g*dC_S) -
    (1 - f) * (1 - Sp) * (dU_H - g*dC_H)
}

# EVCI when fallback is TREAT (already defined as EVCI)
EVCI_T <- function(f) {
  f*(1 - Se)*(dU_S - g*dC_S) +
    (1 - f)*(1 - Sp)*(dU_H - g*dC_H)
}

FNT <- function(f) EVCI_NT(f) - g*C_test  # NT fallback crossing
FT <- function(f) EVCI_T(f)  - g*C_test  # T  fallback crossing

# Root finding in [0,1]
f1 <- tryCatch(uniroot(FNT, c(0,1))$root, error=function(e) NA)
f2 <- tryCatch(uniroot(FT, c(0,1))$root, error=function(e) NA)

cat("\n--- f1 and f2 boundaries ---\n")
cat(sprintf("f1 (switch NT → TEST): %.4f\n", f1))
cat(sprintf("f2 (switch TEST → TREAT): %.4f\n", f2))

# REMEMBER!
#   f < f1 → Do nothing
#   f1 < f < f2 → Test
#   f > f2 → Treat without test


# IDENTIFYING THE CHALLENGE REGION

A <- dU_S - g*dC_S  # benefit of treating responders
B <- dU_H - g*dC_H  # benefit of not treating non-responders

# ROC from patient-level data 
library(haven)
library(pROC)

dat <- read_dta ("C:\\Users\\GabriellaCulina-Jone\\OneDrive - London School of Hygiene and Tropical Medicine\\Desktop\\PhD\\LORIS\\LORIS results\\PDL1_LORIS_study.dta")


# true_state: 1 = responder (S), 0 = non-responder (H)
# score: continuous test output / model prediction
roc_obj <- roc(response  = dat$Responder,
               predictor = dat$PDL1,
               direction = "<")  # or ">" since higher score => responder

Sp_points <- roc_obj$specificities
Se_points <- roc_obj$sensitivities

# Generate Se and Sp at threshold = 0.5 for the purple dot to rest on the curve (ASK ANDY ABOUT THIS)
op_point <- coords(roc_obj,
                   x = 0.5,
                   input = "threshold",
                   ret   = c("sensitivity", "specificity"))

Se_dot <- as.numeric(op_point["sensitivity"])
Sp_dot <- as.numeric(op_point["specificity"])

cat("From ROC at threshold 0.5:\n")
cat(sprintf("  Se = %.4f | Sp = %.4f\n", Se_dot, Sp_dot))

# Set the challenge boundary 
Sp_grid <- seq(0, 1, length.out = 500)
Se_boundary <- 1 - ((g*C_test - (1 - f)*(1 - Sp_grid)*B) / (f*A))
Se_boundary[Se_boundary < 0] <- NA
Se_boundary[Se_boundary > 1] <- NA

# Plot the challenge region on the ROC curve 
plot(1 - Sp_points, Se_points, type = "l", lwd = 3, col = "black",
     xlab = "1 - Specificity", ylab = "Sensitivity",
     xlim = c(0, 1), ylim = c(0, 1))
title("ROC Curve with Challenge Region")

# Shade the challenge region 
polygon(c(1 - Sp_grid, 0, 1),
        c(pmin(Se_boundary, 1, na.rm = TRUE), 1, 1),
        col = adjustcolor("red", alpha.f = 0.15), border = NA)

# Replot ROC curve and boundary on top 
lines(1 - Sp_points, Se_points, lwd = 3, col = "black") # ROC curve
lines(1 - Sp_grid, Se_boundary, lwd = 2, col = "red",lty = 2) # challenge boundary

axis(1, at = seq(0,1, by = 0.02), cex.axis = 0.06)
axis(2, at = seq(0,1, by = 0.02), cex.axis = 0.06)
box()
abline(h = seq(0,1, by = 0.05),
       v = seq(0,1, by = 0.05),
       col = "grey", lwd = 0.5)

#Purple dot using Se and Sp at threshold 0.5 from the ROC 
points(1 - Sp_dot, Se_dot, pch = 16, col = "purple", cex = 1.4)

#Identify the intersect, which is the minimum performance the EVCI = opportunity costs (ie the test to be considered cost-effective)
#Reading off the graph, the point of intersection is (0.52,0.68)
#Therefore, specificity and sensitivity is 0.48 and 0.68 respectively.
#Specificity ( high specificity => few false positives)
#Sensitivity ( low sensitivity => many false negatives)