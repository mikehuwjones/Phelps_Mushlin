#HURDLE1

# Here I've defined lamda, g and the cost of the test
lambda <- 50000 # £ per QALY (e.g., 50,000)
g <- 1 / lambda # QALYs per £
C_test <- 121 # £ per test

# PartSA outputs include QALYs (U_) and Costs (C_) by TRUE STATE x ACTION
# S = "Sick/Responder"; H = "Healthy/Non-responder"
U_ST <- 6.6665; C_ST <- 364429  # Responder + Treat (ICI) True Positive
U_SN <- 4.7616; C_SN <- 73297  # Responder + No treat (Chemo) False Positive
U_HT <- 0.3244; C_HT <- 49304  # Non-responder + Treat (ICI) False Negative
U_HN <- 0.2632; C_HN <- 7970  # Non-responder + No treat (Chemo) True Negative

#Derived differentials 

# ΔU_S = gain from treating responders
# ΔU_H = gain from NOT treating non-responders
dU_S <- U_ST - U_SN
dC_S <- C_ST - C_SN
dU_H <- U_HN - U_HT
dC_H <- C_HN - C_HT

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

## ---- Hurdle I verdict ----------------------
max_EVPI <- max(evpi_fg)
passes_H1  <- max_EVPI > line_y
break_even_px <- max_EVPI / g

cat("\n--- Hurdle I ---\n")
cat(sprintf("ΔU_S - gΔC_S = %.5f\n", dU_S - g*dC_S))
cat(sprintf("ΔU_H - gΔC_H = %.5f\n", dU_H - g*dC_H))
cat(sprintf("Max EVPI = %.5f QALYs; g×C_test = %.5f QALYs\n", max_EVPI, line_y))
cat(sprintf("Pass Hurdle I? %s\n", ifelse(passes_H1, "YES", "NO")))
cat(sprintf("Break-even test price = £%s\n", format(round(break_even_px,0), big.mark=",")))

#Hurdle II

#Test performance metrics
Se <- 0.5688 # sensitivity of test
Sp <- 0.6970 # specificity of test
f <- 0.44

# Set EVCI function (This uses equation 12)
EVCI <- function(f) {
  f*(1 - Se)*(dU_S - g*dC_S) + (1 - f)*(1 - Sp)*(dU_H - g*dC_H)
}

#Calculate across same f range used in Hurdle I 
evci_fg <- EVCI(f_grid)
EVCI_QALY <- EVCI(f)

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

#Hurdle II verdict

cat("\n--- Hurdle II (which uses EVCI) ---\n")
cat(sprintf("At f = %.2f:\n", f))
cat(sprintf("EVCI = %.6f QALYs | g × C_test = %.6f QALYs\n",
            EVCI_QALY, g*C_test))
cat(sprintf("Pass Hurdle II? %s\n", ifelse(passes_H2, "YES", "NO")))

#Negative gradient so the treat option is always the fallback.

#IDENTIFYING THE CHALLENGE REGION

A <- dU_S - g*dC_S  # benefit of treating responders
B <- dU_H - g*dC_H  # benefit of not treating non-responders

Sp_points <- seq(0, 1, length.out = 100)
Se_points <- pmin(1, 0.1 + 0.9*(1 - exp(-5*(1 - Sp_points)))) # sigmoidal ROC shape

# Set the challenge boundary
Sp_grid <- seq(0, 1, length.out = 500)
Se_boundary <- 1 - ((g*C_test - (1 - f)*(1 - Sp_grid)*B) / (f*A))
Se_boundary[Se_boundary < 0] <- NA
Se_boundary[Se_boundary > 1] <- NA

#Plot the challenge region on the ROC curve
plot(1 - Sp_points, Se_points, type = "l", lwd = 3, col = "black",
     xlab = "1 - Specificity", ylab = "Sensitivity",
     xlim = c(0, 1), ylim = c(0, 1))
title("ROC Curve with Challenge Region (Phelps & Mushlin 1988)")


#Shade the challenge region 
polygon(c(1 - Sp_grid, 0, 1),
        c(pmin(Se_boundary, 1, na.rm = TRUE), 1, 1),
        col = adjustcolor("red", alpha.f = 0.15), border = NA)

# Replot ROC curve and boundary on top
lines(1 - Sp_points, Se_points, lwd = 3, col = "black") # ROC curve
lines(1 - Sp_grid, Se_boundary, lwd = 2, col = "red", lty = 2) # challenge boundary

#Identify the intersect, which is the minimum performance the EVCI = opportunity costs (ie the test to be considered cost-effective)


