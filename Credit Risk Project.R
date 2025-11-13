
library(readxl)
library(ggplot2)
A_index_30years <- read_excel("A index-30years copy.xlsx")
names(A_index_30years) <- trimws(names(A_index_30years))
rates <- na.omit(A_index_30years$monthly)
mean_a_index <- mean(rates)
dt <- 1/12
n_obs <- length(rates)
time_axis <- seq(0, 30, length.out = length(rates))


#### Part 1_Payements and calibration ####

#function to check model validity (here for smooth code running) 

simulate_vasicek_path <- function(n, r0, kappa, theta, sigma, dt) {
  r <- numeric(n)
  r[1] <- r0
  for (t in 2:n) {
    z <- rnorm(1)
    r[t] <- r[t - 1] + kappa * (theta - r[t - 1]) * dt + sigma * sqrt(dt) * z
  }
  return(r)
}


#Calibrate Vasicek Model

calibrate_vasicek <- function(rates, dt) {
  r_t <- head(rates, -1)
  r_tp1 <- tail(rates, -1)
  model <- lm(r_tp1 ~ r_t)
  alpha <- coef(model)[1]
  phi <- coef(model)[2]
  kappa <- -log(phi) / dt
  theta <- alpha / (1 - phi)
  resid <- r_tp1 - (alpha + phi * r_t)
  sigma_hat <- sd(resid)
  sigma <- sigma_hat * sqrt(2 * kappa / (1 - phi^2))
  r0 <- tail(rates, 1)
  list(kappa = kappa, theta = theta, sigma = sigma, r0 = r0)
}

vasicek_params <- calibrate_vasicek(rates, dt)
kappa <- vasicek_params$kappa
theta <- vasicek_params$theta
sigma <- vasicek_params$sigma
r0 <- vasicek_params$r0
r_start <- r0

cat("=== Calibrated Vasicek Parameters ===\n")
cat(sprintf("kappa: %.6f | theta: %.6f | sigma: %.6f | r0: %.6f\n", kappa, theta, sigma, r0))

#Plot historical A index with mean and teta

plot(time_axis, rates, type = "l", col = "black", lwd = 2,
     xlab = "Time", ylab = "A-Index (Monthly Rate)",
     main = "Historical A-Index with Mean and Vasicek θ")
# Add historical mean line
lines(time_axis, rep(mean_a_index, n_obs), col = "blue", lty = 2, lwd = 2)
# Add legend
legend("topright",
       legend = c("Historical A-Index", "Historical Mean"),
       col = c("black", "blue"), lty = c(1, 2, 2), lwd = 2)

#simulate and plot vasicek path

simulate_multiple_paths <- function(n_paths, n_steps, r0, kappa, theta, sigma, dt) {
  paths <- matrix(NA, nrow = n_steps, ncol = n_paths)
  for (i in 1:n_paths) {
    paths[, i] <- simulate_vasicek_path(n_steps, r0, kappa, theta, sigma, dt)
  }
  return(paths)
}

plot_simulated_paths <- function(simulated_paths, n_show = 100, dt = 1/12) {
  time_years <- seq(0, nrow(simulated_paths) - 1) * dt
  matplot(time_years, simulated_paths[, 1:n_show] * 100,
          type = "l", lty = 1, lwd = 1.5, col = rainbow(n_show),
          xlab = "Time (Years)", ylab = "Monthly Rate (%)",
          main = paste("Simulated Vasicek interest rates paths"))
  abline(h = theta * 100, col = "black", lty = 2)
  legend("topright", legend = c(paste("Path 1–", n_show), "θ (Long-term mean)"),
         col = c(rainbow(n_show), "black"), lty = c(rep(1, n_show), 2), cex = 0.7)
}

n_steps <- 240  # 20 years × 12 months
n_paths<- 100
simulated_paths <- simulate_multiple_paths(n_paths, n_steps, r_start, kappa, theta, sigma, dt)

# plotting x fisrts path
plot_simulated_paths(simulated_paths, n_show = 30, dt = dt)


#simulate vasicek path vs A index to check model validity (with the function at the beginning of the code)
r_start<-rates[1]
simulated_path <- simulate_vasicek_path(n_obs, r_start, kappa, theta, sigma, dt)

# Plot simulation vs real A-index
plot(time_axis, rates, type = "l", lwd = 2, col = "black",
     xlab = "Time (Years)", ylab = "Monthly Rate",
     main = "Vasicek Simulation vs Historical A-Index")
lines(time_axis, simulated_path, col = "red", lwd = 2)
lines(time_axis, rep(theta, n_obs), col = "blue", lty = 2, lwd = 2)
lines(time_axis, rep(mean_a_index, n_obs), col = "darkgreen", lty = 3, lwd = 2)

legend("topright",
       legend = c("Historical A-index", "Simulated Vasicek", "Long-term Mean θ", "Historical Mean"),
       col = c("black", "red", "blue", "darkgreen"), lty = c(1, 1, 2, 3), lwd = 2)



#### Part 2_Risk Premia ####
#no credit risk

#find rf and rv assuming no credit risk 

#annualise to compute ZCB formulas 

#kappa is already estimated per year using the log transform divided by dt
theta_annualised <- vasicek_params$theta * 12        
sigma_annualised <- vasicek_params$sigma * sqrt(12)   
r0_annualized <- vasicek_params$r0 * 12               

#Vasicek ZCB Pricing Functions

B_vas <- function(t, kappa) (1 - exp(-kappa * t)) / kappa
A_vas <- function(t, kappa, theta_annualised, sigma_annualised) {
  B <- B_vas(t, kappa)
  term1 <- (theta_annualised - (sigma_annualised^2) / (2 * kappa^2)) * (B - t)
  term2 <- (sigma_annualised^2 / (4 * kappa)) * B^2
  exp(term1 - term2)
}
ZCB_price <- function(t, r0_annualized, kappa, theta_annualised, sigma_annualised) {
  A <- A_vas(t, kappa, theta_annualised, sigma_annualised)
  B <- B_vas(t, kappa)
  A * exp(-B * r0_annualized)
}

#Compute RF using Vasicek ZCB

n_months <- 240
loan <- 500000

monthly_payment <- function(R) loan * R / (1 - (1 + R)^(-n_months))
PV_fixed <- function(R) {
  p <- monthly_payment(R)
  sum(sapply(1:n_months, function(t) {
    p * ZCB_price(t * dt, r0_annualized, kappa, theta_annualised, sigma_annualised)
  }))
}

find_RF <- function() {
  uniroot(function(R) PV_fixed(R) - loan, interval = c(0.0005, 0.10))$root
}
RF_monthly <- find_RF()
RF <- RF_monthly * 12

#Compute RV with 1/1/1 Cap Rule

simulate_paths <- function(n_paths, n_months, r0_annualized, kappa, theta_annualised, sigma_annualised, dt) {
  paths <- matrix(0, nrow = n_months, ncol = n_paths)
  paths[1, ] <- r0_annualized
  for (t in 2:n_months) {
    z <- rnorm(n_paths)
    paths[t, ] <- paths[t - 1, ] + kappa * (theta_annualised - paths[t - 1, ]) * dt + sigma_annualised * sqrt(dt) * z
  }
  return(paths)
}

compute_RV <- function(n_paths = 10000) {
  paths <- simulate_paths(n_paths, n_months, r0_annualized, kappa, theta_annualised, sigma_annualised, dt)
  
  npv_variable <- function(RV_annual) {
    total_pv <- 0
    for (i in 1:n_paths) {
      r_path <- paths[, i]
      balance <- loan
      pv <- 0
      prev_rate <- RV_annual
      
      for (year in 1:20) {
        idxs <- ((year - 1) * 12 + 1):(year * 12)
        rate_year <- r_path[idxs[1]]
        
        cap <- if (year == 1) {
          applied_rate_annual <- RV_annual
        } else if (year == 2) {
          applied_rate_annual <- min(max(rate_year, 0), min(RV_annual + 0.01, 2 * RV_annual))
        } else if (year == 3) {
          applied_rate_annual <- min(max(rate_year, 0), min(RV_annual + 0.02, 2 * RV_annual))
        } else {
          applied_rate_annual <- min(max(rate_year, 0), 2 * RV_annual)
        }
        applied_rate_monthly <- applied_rate_annual / 12
        
        n_remain <- 240 - (year - 1) * 12
        if (applied_rate_monthly < 1e-6) {
          p <- balance / n_remain
        } else {
          p <- balance * applied_rate_monthly / (1 - (1 + applied_rate_monthly)^(-n_remain))
        }
        
        for (j in 0:11) {
          t <- idxs[1] + j
          df <- exp(-sum(r_path[1:t]) * dt)
          pv <- pv + p * df
          balance <- balance * (1 + applied_rate_monthly) - p
        }
        
        prev_rate <- applied_rate_annual
      }
      total_pv <- total_pv + pv
    }
    return(total_pv / n_paths - loan)
  }
  
  RV_seq <- seq(0.005, 0.10, by = 0.002)
  npv_vals <- sapply(RV_seq, function(R) {
    val <- try(npv_variable(R), silent = TRUE)
    if (inherits(val, "try-error") || is.na(val)) NA else val
  })
  
  valid_idx <- which(!is.na(npv_vals) & sign(npv_vals) != sign(npv_vals[1]))
  if (length(valid_idx) == 0) stop("No valid root interval found for RV.")
  
  lower <- RV_seq[valid_idx[1] - 1]
  upper <- RV_seq[valid_idx[1]]
  root <- uniroot(npv_variable, interval = c(lower, upper), tol = 1e-6)$root
  
  return(root)
}

RV <- compute_RV(n_paths = 1000)

#Final Outputs

I0 <- tail(rates, 1) * 12   

cat(sprintf("Current A-index (I0): %.4f%%\n", I0 * 100))
cat(sprintf("Fair annual fixed rate (RF): %.4f%%\n", RF * 100))
cat(sprintf("Fair annual Variable Rate (RV): %.4f%%\n", RV * 100))


#Visualize 1 Simulated Path vs Applied Rate (with 1/1/1 cap/floor)

# Simulate one new Vasicek path (monthly, starting at last A-index rate)
single_path_monthly <- simulate_vasicek_path(n_months, r0, kappa, theta, sigma, dt)

#Convert to ANNUALIZED rates for cap/floor application
single_path_annual <- single_path_monthly * 12

#Compute applied rate under 1/1/1 rule (updated yearly)
applied_annual <- numeric(n_months)
for (year in 1:20) {
  idxs <- ((year - 1) * 12 + 1):(year * 12)
  idxs <- idxs[idxs <= n_months]  # safety for last year
  
  raw <- single_path_annual[idxs[1]]  # rate at start of year
  cap <- switch(
    as.character(year),
    "1" = RV,
    "2" = min(RV + 0.01, 2 * RV),
    "3" = min(RV + 0.02, 2 * RV),
    2 * RV
  )
  applied <- max(0, min(raw, cap))
  applied_annual[idxs] <- applied
}

#Convert all to MONTHLY for plotting
simulated_monthly <- single_path_annual / 12
applied_monthly <- applied_annual / 12

#Create cap and floor lines (also monthly)
cap_line <- numeric(n_months)
cap_line[1:12]     <- RV / 12
cap_line[13:24]    <- min(RV + 0.01, 2 * RV) / 12
cap_line[25:36]    <- min(RV + 0.02, 2 * RV) / 12
cap_line[37:n_months] <- (2 * RV) / 12
floor_line <- rep(0, n_months)

#Plot
plot(simulated_monthly, type = "l", lwd = 2, col = "gray40",
     xlab = "Month", ylab = "Monthly Rate",
     main = "Cap and floor visualization with one path")
lines(applied_monthly, col = "darkgreen", lwd = 2)
lines(cap_line, col = "red", lty = 2, lwd = 2)
lines(floor_line, col = "blue", lty = 2, lwd = 2)

legend("topright",
       legend = c("Simulated Rate", "Applied Rate", "Cap", "Floor (0%)"),
       col = c("gray40", "darkgreen", "red", "blue"),
       lty = c(1, 1, 2, 2), lwd = 2)

#Vasicek ZCB Pricing Functions

B_vas <- function(t, kappa) (1 - exp(-kappa * t)) / kappa

A_vas <- function(t, kappa, theta_annualised, sigma_annualised) {
  B <- B_vas(t, kappa)
  term1 <- (theta_annualised - (sigma_annualised^2) / (2 * kappa^2)) * (B - t)
  term2 <- (sigma_annualised^2 / (4 * kappa)) * B^2
  exp(term1 - term2)
}




#2.2: Credit Risk Adjustment (1% PD)

#Convert 1% one-year probability of default to default intensity (λ)
lambda <- -log(1 - 0.01)
lambda <- 0.01
#Fixed-rate loan with credit risk
compute_RF_lambda <- function() {
  PV_fixed_credit <- function(R) {
    p <- loan * R / (1 - (1 + R)^(-n_months))
    sum(sapply(1:n_months, function(t) {
      t_years <- t * dt
      discount <- ZCB_price(t_years, r0_annualized, kappa, theta_annualised, sigma_annualised)
      survival <- exp(-lambda * t_years)
      p * discount * survival
    }))
  }
  uniroot(function(R) PV_fixed_credit(R) - loan, interval = c(0.0005, 0.10))$root
}
RF_monthly_lambda <- compute_RF_lambda()
RF_lambda <- RF_monthly_lambda * 12
sF <- RF_lambda - RF

#Variable-rate loan with credit risk
compute_RV_lambda <- function(n_paths = 1000) {
  sim_matrix <- simulate_paths(n_paths, n_months, r0_annualized, kappa, theta_annualised, sigma_annualised, dt)
  
  objective <- function(rv_init) {
    pvs <- apply(sim_matrix * 12, 2, function(path) {
      applied <- numeric(n_months)
      for (year in 1:20) {
        idxs <- ((year - 1) * 12 + 1):(year * 12)
        raw <- path[idxs[1]]
        cap <- switch(as.character(year),
                      "1" = rv_init,
                      "2" = min(rv_init + 0.01, 2 * rv_init),
                      "3" = min(rv_init + 0.02, 2 * rv_init),
                      2 * rv_init)
        applied[idxs] <- rep(max(0, min(raw, cap)), length(idxs))
      }
      
      balance <- loan
      pv <- 0
      mensualite <- numeric(n_months)
      
      for (t in 1:n_months) {
        if ((t - 1) %% 12 == 0) {
          r_m <- applied[t] / 12
          n_r <- n_months - t + 1
          mensualite[t] <- if (r_m == 0) balance / n_r else balance * r_m / (1 - (1 + r_m)^(-n_r))
        } else {
          mensualite[t] <- mensualite[t - 1]
        }
        
        r_m <- applied[t] / 12
        interest <- balance * r_m
        capital <- mensualite[t] - interest
        balance <- balance - capital
        
        t_years <- t * dt
        discount <- ZCB_price(t_years, r0_annualized, kappa, theta_annualised, sigma_annualised)
        survival <- exp(-lambda * t_years)
        pv <- pv + mensualite[t] * discount * survival
      }
      return(pv)
    })
    mean(pvs) - loan
  }
  
  rv_grid <- seq(0.005, 0.15, by = 0.002)
  errs <- sapply(rv_grid, objective)
  valid <- which(sign(errs) != sign(errs[1]))
  if (length(valid) == 0) stop("No root bracket found for RV_lambda.")
  lower <- rv_grid[valid[1] - 1]
  upper <- rv_grid[valid[1]]
  uniroot(objective, interval = c(lower, upper), tol = 1e-6)$root
}

RV_lambda <- compute_RV_lambda()
sV <- RV_lambda - RV

#Output
cat("\n=== Credit Risk-Adjusted Results ===\n")
cat(sprintf("Credit-risk adjusted Fixed Rate (RFλ): %.4f%%\n", RF_lambda * 100))
cat(sprintf("Credit-risk adjusted Variable Rate (RVλ): %.4f%%\n", RV_lambda * 100))
cat(sprintf("Not adjusted RF: %.4f%%\n", RF * 100))
cat(sprintf("Not adjusted RV: %.4f%%\n", RV * 100))
cat(sprintf("Fixed Rate Credit Spread sF = RFλ - RF: %.4f%%\n", sF * 100))
cat(sprintf("Variable Rate Credit Spread sV = RVλ - RV: %.4f%%\n", sV * 100))

#2.3 Monte Carlo
# Fixed spread is constant (no MC simulation)
# sF is computed analytically based on Vasicek ZCB pricing and survival probability.
# It does not require simulation and is thus constant in this plot.
sF_fixed <- sF  # already computed

# Monte Carlo convergence for sV
n_paths_vec <- seq(100, 2000, by = 100)
sV_vec <- numeric(length(n_paths_vec))

for (i in seq_along(n_paths_vec)) {
  n_paths <- n_paths_vec[i]
  cat(sprintf("Computing RV_lambda for %d paths...\n", n_paths))
  
  RV_lambda_i <- compute_RV_lambda(n_paths)
  sV_vec[i] <- RV_lambda_i - RV
}

# Plotting
plot(n_paths_vec, sV_vec * 100, type = "b", pch = 19, col = "blue",
     ylim = range(c(sV_vec, sF_fixed)) * 100,
     xlab = "Number of Monte Carlo Paths",
     ylab = "Credit Spread (in %)",
     main = "Monte Carlo Convergence of Credit Spreads")

# Add sF as constant red line
abline(h = sF_fixed * 100, col = "red", lty = 2, lwd = 2)

# Add legend
legend("topright",
       legend = c("Variable Rate Spread (sV)", "Fixed Rate Spread (sF)"),
       col = c("blue", "red"),
       pch = c(19, NA),
       lty = c(1, 2),
       lwd = c(1, 2))
grid()


# === Plot 1: Variable Rate Credit Spread (sV) Convergence ===
plot(n_paths_vec, sV_vec * 100, type = "b", pch = 19, col = "blue",
     xlab = "Number of Monte Carlo Paths",
     ylab = "Variable Credit Spread sV (%)",
     main = "Monte Carlo Convergence of Variable Rate Credit Spread")
abline(h = 0, col = "gray", lty = 2)
grid()

# === Plot 2: Fixed Rate Credit Spread (sF) ===
plot(n_paths_vec, rep(sF_fixed * 100, length(n_paths_vec)), type = "l", lwd = 2, col = "red",
     xlab = "Number of Monte Carlo Paths",
     ylab = "Fixed Credit Spread sF (%)",
     main = "Constant Fixed Rate Credit Spread")
grid()


#### Part 3_Additionnal analysis ####

#3.1 Analysis of the moments of the fixed-rate payment PV distribution ===

# Install/load library for skewness and kurtosis if needed
if (!require(moments)) install.packages("moments")
library(moments)

#Parameters
n_paths <- 10000
#Simulation matrix: each column is one path
sim_mat <- simulate_paths(n_paths, n_months, r0, kappa, theta, sigma, dt)

#Compute the fixed monthly payment p at rate RF (already calculated)
monthly_rate <- RF / 12
fixed_payment <- loan * monthly_rate / (1 - (1 + monthly_rate)^(-n_months))

#For each path, compute the PV of fixed payments
pvs <- apply(sim_mat, 2, function(r_path) {
  discount_factors <- exp(-cumsum(r_path) * dt)
  sum(fixed_payment * discount_factors)
})

#Compute the moments
mean_pv   <- mean(pvs)
var_pv    <- var(pvs)
st_dev    <- sqrt(var_pv)
skew_pv   <- skewness(pvs)
kurt_pv   <- kurtosis(pvs)

#Display the results
moments_df <- data.frame(
  Moment     = c("Mean", "Variance", "Standard deviation", "Skewness", "Kurtosis"),
  Value      = c(mean_pv, var_pv,st_dev, skew_pv, kurt_pv)
)
print(moments_df)

#Histogram of the PV distribution
hist(pvs, breaks = 50,
     main = "PV of Monthly Payments (Fixed Rate)",
     xlab = "Present Value (PV)", col = "lightblue")
abline(v = mean_pv, col = "red", lwd = 2)


#3.2 Automated bank recommendation ===

#Based on the computed moments: mean_pv, var_pv, skew_pv, kurt_pv

#Skewness analysis
if (skew_pv < 0) {
  message("→ Distribution slightly left-skewed (negative skewness).\n",
          "   There is a risk of PVs below the mean.\n",
          "   The bank will therefore charge a premium and offer a FIXED RATE HIGHER than RF.")
} else if (skew_pv > 0) {
  message("→ Distribution right-skewed (positive skewness).\n",
          "   Many scenarios have PVs above the mean.\n",
          "   The bank may be willing to offer a FIXED RATE slightly LOWER than RF.")
} else {
  message("→ Distribution approximately symmetric (skewness ≃ 0):\n",
          "   No skew, neutral rate around RF.")
}

#Adjustment for relative volatility
relative_vol <- sqrt(var_pv) / mean_pv
if (relative_vol > 0.02) {
  message("→ PV relative volatility is high (",
          scales::percent(relative_vol),
          ").\n   To cover uncertainty, the bank will add a further premium.")
}

#Summary
message("\nSummary: The bank will propose a fixed rate ABOVE the expectation-based RF\n",
        "         to protect against distribution tails and PV uncertainty.\n")


#3.2 RF=RV
compute_probability_fixed_more_expensive <- function(n_paths = 1000) {
  paths <- simulate_paths(n_paths, n_months, r0_annualized, kappa, theta_annualised, sigma_annualised, dt)
  
  count_fixed_more <- 0
  
  for (i in 1:n_paths) {
    r_path <- paths[, i]
    
    #Fixed rate case
    fixed_rate_monthly <- RV / 12  # Fixed = Initial variable
    fixed_pmt <- loan * fixed_rate_monthly / (1 - (1 + fixed_rate_monthly)^(-n_months))
    balance_fixed <- loan
    pv_interest_fixed <- 0
    
    for (t in 1:n_months) {
      df <- exp(-sum(r_path[1:t]) * dt)
      interest_payment <- balance_fixed * fixed_rate_monthly
      pv_interest_fixed <- pv_interest_fixed + interest_payment * df
      principal_payment <- fixed_pmt - interest_payment
      balance_fixed <- balance_fixed - principal_payment
    }
    
    #Variable rate case with 1/1/1 cap
    balance_var <- loan
    pv_interest_var <- 0
    
    for (year in 1:20) {
      idxs <- ((year - 1) * 12 + 1):(year * 12)
      rate_year <- r_path[idxs[1]]
      
      if (year == 1) {
        applied_rate_annual <- RV
      } else if (year == 2) {
        applied_rate_annual <- min(max(rate_year, 0), min(RV + 0.01, 2 * RV))
      } else if (year == 3) {
        applied_rate_annual <- min(max(rate_year, 0), min(RV + 0.02, 2 * RV))
      } else {
        applied_rate_annual <- min(max(rate_year, 0), 2 * RV)
      }
      
      applied_rate_monthly <- applied_rate_annual / 12
      n_remain <- 240 - (year - 1) * 12
      if (applied_rate_monthly < 1e-6) {
        p <- balance_var / n_remain
      } else {
        p <- balance_var * applied_rate_monthly / (1 - (1 + applied_rate_monthly)^(-n_remain))
      }
      
      for (j in 0:11) {
        t <- idxs[1] + j
        df <- exp(-sum(r_path[1:t]) * dt)
        interest_payment <- balance_var * applied_rate_monthly
        pv_interest_var <- pv_interest_var + interest_payment * df
        balance_var <- balance_var * (1 + applied_rate_monthly) - p
      }
    }
    
    if (pv_interest_fixed > pv_interest_var) {
      count_fixed_more <- count_fixed_more + 1
    }
  }
  
  prob <- count_fixed_more / n_paths
  return(prob)
}

#Example usage
prob_fixed_more_expensive <- compute_probability_fixed_more_expensive(n_paths = 1000)
cat(sprintf("Probability fixed-rate is more expensive (discounted interest): %.2f%%\n", prob_fixed_more_expensive * 100))

#3.3 Sensitivity Analysis: Risk Premia vs. PD

#Set grid of 1Y default probabilities 
pd_grid <- seq(0.01, 0.20, by = 0.01)  
n_paths_sa <- 500                   

#Function to compute RF_lambda for a given PD
compute_RF_lambda_pd <- function(pd) {
  lambda <- -log(1 - pd)
  PV_fixed_credit <- function(R) {
    p <- loan * R / (1 - (1 + R)^(-n_months))
    sum(sapply(1:n_months, function(t) {
      t_years <- t * dt
      discount <- ZCB_price(t_years, r0_annualized, kappa, theta_annualised, sigma_annualised)
      survival <- exp(-lambda * t_years)
      p * discount * survival
    }))
  }
  uniroot(function(R) PV_fixed_credit(R) - loan, interval = c(0.0005, 0.10))$root * 12
}

#Function to compute RV_lambda for a given PD
compute_RV_lambda_pd <- function(pd) {
  lambda <- -log(1 - pd)
  sim_matrix <- simulate_paths(n_paths_sa, n_months, r0_annualized, kappa, theta_annualised, sigma_annualised, dt)
  
  objective <- function(rv_init) {
    pvs <- apply(sim_matrix * 12, 2, function(path) {
      applied <- numeric(n_months)
      for (year in 1:20) {
        idxs <- ((year - 1) * 12 + 1):(year * 12)
        raw <- path[idxs[1]]
        cap <- switch(as.character(year),
                      "1" = rv_init,
                      "2" = min(rv_init + 0.01, 2 * rv_init),
                      "3" = min(rv_init + 0.02, 2 * rv_init),
                      2 * rv_init)
        applied[idxs] <- rep(max(0, min(raw, cap)), length(idxs))
      }
      
      balance <- loan
      pv <- 0
      mensualite <- numeric(n_months)
      for (t in 1:n_months) {
        if ((t - 1) %% 12 == 0) {
          r_m <- applied[t] / 12
          n_r <- n_months - t + 1
          mensualite[t] <- if (r_m == 0) balance / n_r else balance * r_m / (1 - (1 + r_m)^(-n_r))
        } else {
          mensualite[t] <- mensualite[t - 1]
        }
        r_m <- applied[t] / 12
        interest <- balance * r_m
        capital <- mensualite[t] - interest
        balance <- balance - capital
        t_years <- t * dt
        discount <- ZCB_price(t_years, r0_annualized, kappa, theta_annualised, sigma_annualised)
        survival <- exp(-lambda * t_years)
        pv <- pv + mensualite[t] * discount * survival
      }
      return(pv)
    })
    mean(pvs) - loan
  }
  
  rv_grid <- seq(0.01, 0.2, by = 0.01)  
  errs <- sapply(rv_grid, objective)
  valid <- which(sign(errs) != sign(errs[1]))
  if (length(valid) == 0) return(NA)
  lower <- rv_grid[valid[1] - 1]
  upper <- rv_grid[valid[1]]
  uniroot(objective, interval = c(lower, upper), tol = 1e-6)$root
}

#Loop over PDs and store results
sensitivity_df <- data.frame(
  PD = pd_grid,
  RF_lambda = NA,
  RV_lambda = NA
)

for (i in seq_along(pd_grid)) {
  pd <- pd_grid[i]
  cat(sprintf("Computing for PD = %.2f%%\n", pd * 100))
  
  RF_l <- compute_RF_lambda_pd(pd)
  RV_l <- compute_RV_lambda_pd(pd)
  
  sensitivity_df$RF_lambda[i] <- RF_l
  sensitivity_df$RV_lambda[i] <- RV_l
}

#Remove rows with failed root finding (NA)
sensitivity_df <- na.omit(sensitivity_df)

#Add base rates RF and RV (assumed precomputed)
sensitivity_df$sF <- sensitivity_df$RF_lambda - RF
sensitivity_df$sV <- sensitivity_df$RV_lambda - RV

#Plot Risk Premia vs PD
library(ggplot2)
library(scales)

ggplot(sensitivity_df, aes(x = PD * 100)) +
  geom_line(aes(y = sF * 10000, color = "sF: RFλ − RF"), size = 1.2) +
  geom_point(aes(y = sF * 10000, color = "sF: RFλ − RF"), size = 2) +
  geom_line(aes(y = sV * 10000, color = "sV: RVλ − RV"), size = 1.2) +
  geom_point(aes(y = sV * 10000, color = "sV: RVλ − RV"), size = 2) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  scale_x_continuous(breaks = seq(0, 100, by = 5)) +
  scale_y_continuous(
    name = "Risk Premium (bps)",
    breaks = pretty_breaks(n = 10)
  ) +
  labs(
    title = "Sensitivity of Credit Risk Premia to 1-Year Default Probability",
    subtitle = "sF = RFλ − RF (fixed premium),   sV = RVλ − RV (variable premium)",
    x = "1-Year Probability of Default (%)",
    color = "Premium Type"
  ) +
  scale_color_manual(
    values = c("sF: RFλ − RF" = "#0072B2", "sV: RVλ − RV" = "#D55E00")
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank(),
    panel.grid.major.x = element_line(color = "gray85"),
    panel.grid.major.y = element_line(color = "gray85")
  )

#3.4: Bank Loss Probability with 70% Recovery Rate 

#Parameters
recovery_rate <- 0.70  # 70% recovery rate
LGD <- 1 - recovery_rate  # Loss Given Default = 30%

cat("\n=== Part 3.4: Bank Loss Analysis with 70% Recovery Rate ===\n")

#Function to simulate default time
simulate_default_time <- function(lambda) {
  # Generate random default time from exponential distribution
  u <- runif(1)
  -log(u) / lambda  # Convert to years
}

#Function to compute bank's NPV for one scenario
compute_bank_npv <- function(rate_path, rate_type = "fixed", rate_annual, recovery = 0.70, lambda) {
  
  #Simulate default time for this scenario
  default_time_years <- simulate_default_time(lambda)
  default_month <- ceiling(default_time_years * 12)
  
  #Initialize bank position
  balance <- loan
  bank_npv <- -loan  # Bank initially lends money (cash outflow)
  
  if (rate_type == "fixed") {
    #Fixed rate loan
    monthly_rate <- rate_annual / 12
    monthly_payment <- loan * monthly_rate / (1 - (1 + monthly_rate)^(-n_months))
    
    for (t in 1:n_months) {
      #Discount factor using the simulated rate path
      df <- exp(-sum(rate_path[1:t]) * dt)
      
      if (t < default_month || default_month > n_months) {
        #Normal payment received - no default yet
        bank_npv <- bank_npv + monthly_payment * df
        
        #Update remaining balance
        interest <- balance * monthly_rate
        principal <- monthly_payment - interest
        balance <- balance - principal
        
      } else if (t == default_month && default_month <= n_months) {
        # Default occurs this month - bank recovers fraction of remaining balance
        recovery_amount <- recovery * balance
        bank_npv <- bank_npv + recovery_amount * df
        break  # No more payments after default
      }
    }
    
  } else if (rate_type == "variable") {
    #Variable rate loan with 1/1/1 cap/floor rules
    
    for (year in 1:20) {
      year_months <- ((year - 1) * 12 + 1):(year * 12)
      year_months <- year_months[year_months <= n_months]  #Safety for last year
      
      if (length(year_months) == 0) break
      
      #Get market rate for this year (annualized)
      market_rate <- rate_path[year_months[1]] * 12
      
      #Apply cap/floor rules based on year
      if (year == 1) {
        applied_annual <- rate_annual  # Year 1: fixed at initial rate
      } else if (year == 2) {
        applied_annual <- min(max(market_rate, 0), min(rate_annual + 0.01, 2 * rate_annual))
      } else if (year == 3) {
        applied_annual <- min(max(market_rate, 0), min(rate_annual + 0.02, 2 * rate_annual))
      } else {
        applied_annual <- min(max(market_rate, 0), 2 * rate_annual)
      }
      
      applied_monthly <- applied_annual / 12
      remaining_months <- n_months - (year - 1) * 12
      
      #Calculate monthly payment for this year
      if (applied_monthly < 1e-6) {
        monthly_payment <- balance / remaining_months
      } else {
        monthly_payment <- balance * applied_monthly / (1 - (1 + applied_monthly)^(-remaining_months))
      }
      
      #Process each month of this year
      for (month_in_year in seq_along(year_months)) {
        t <- year_months[month_in_year]
        if (t > n_months) break
        
        #Discount factor
        df <- exp(-sum(rate_path[1:t]) * dt)
        
        if (t < default_month || default_month > n_months) {
          #Normal payment
          bank_npv <- bank_npv + monthly_payment * df
          
          #Update balance
          interest <- balance * applied_monthly
          principal <- monthly_payment - interest
          balance <- balance - principal
          
        } else if (t == default_month && default_month <= n_months) {
          #Default occurs - recover fraction of remaining balance
          recovery_amount <- recovery * balance
          bank_npv <- bank_npv + recovery_amount * df
          return(bank_npv)  #Exit early
        }
      }
    }
  }
  
  return(bank_npv)
}

#3.4a: Loss Probability with Current Rates
cat("\n--- Part 3.4a: Loss Probability with Current Rates ---\n")

n_scenarios <- 5000  # Number of scenarios to simulate
set.seed(123)  # For reproducibility

#Generate rate paths for all scenarios
cat("Generating", n_scenarios, "interest rate scenarios...\n")
all_paths <- simulate_paths(n_scenarios, n_months, r0_annualized, kappa, theta_annualised, sigma_annualised, dt)

#Fixed rate loan loss analysis
cat("Analyzing fixed rate loan losses...\n")
fixed_npvs <- numeric(n_scenarios)

pb_fixed <- txtProgressBar(min = 0, max = n_scenarios, style = 3)
for (i in 1:n_scenarios) {
  fixed_npvs[i] <- compute_bank_npv(all_paths[, i], "fixed", RF_lambda, recovery_rate, lambda)
  setTxtProgressBar(pb_fixed, i)
}
close(pb_fixed)

prob_loss_fixed <- mean(fixed_npvs < 0)
expected_npv_fixed <- mean(fixed_npvs)

cat(sprintf("\nFixed Rate Loan (RF_λ = %.4f%%)\n", RF_lambda * 100))
cat(sprintf("  - Probability of Loss: %.2f%%\n", prob_loss_fixed * 100))
cat(sprintf("  - Expected NPV: €%.0f\n", expected_npv_fixed))

#Variable rate loan loss analysis
cat("\nAnalyzing variable rate loan losses...\n")
variable_npvs <- numeric(n_scenarios)

pb_var <- txtProgressBar(min = 0, max = n_scenarios, style = 3)
for (i in 1:n_scenarios) {
  variable_npvs[i] <- compute_bank_npv(all_paths[, i], "variable", RV_lambda, recovery_rate, lambda)
  setTxtProgressBar(pb_var, i)
}
close(pb_var)

prob_loss_variable <- mean(variable_npvs < 0)
expected_npv_variable <- mean(variable_npvs)

cat(sprintf("\nVariable Rate Loan (RV_λ = %.4f%%)\n", RV_lambda * 100))
cat(sprintf("  - Probability of Loss: %.2f%%\n", prob_loss_variable * 100))
cat(sprintf("  - Expected NPV: €%.0f\n", expected_npv_variable))

#3.4b: Find Rates for P(Loss) < 1%
cat("\n--- Part 3.4b: Finding Rates for P(Loss) < 1% ---\n")

#Function to estimate loss probability for a given rate
estimate_loss_prob <- function(rate_annual, rate_type, n_sim = 2000) {
  set.seed(42)  # For consistent results
  sim_paths <- simulate_paths(n_sim, n_months, r0_annualized, kappa, theta_annualised, sigma_annualised, dt)
  
  npvs <- numeric(n_sim)
  for (i in 1:n_sim) {
    npvs[i] <- compute_bank_npv(sim_paths[, i], rate_type, rate_annual, recovery_rate, lambda)
  }
  
  return(mean(npvs < 0))
}

#Find safe fixed rate
cat("\nFinding safe fixed rate (P(Loss) < 1%)...\n")

if (prob_loss_fixed < 0.01) {
  RF_safe <- RF_lambda
  cat(sprintf("Current fixed rate already achieves target: %.4f%%\n", RF_safe * 100))
} else {
  # Search for rate that gives P(Loss) < 1%
  rate_candidates <- seq(RF_lambda, RF_lambda + 0.3, by = 0.005)
  
  for (test_rate in rate_candidates) {
    test_prob <- estimate_loss_prob(test_rate, "fixed", 1500)
    cat(sprintf("  Testing %.4f%% -> P(Loss) = %.2f%%\n", test_rate * 100, test_prob * 100))
    
    if (test_prob < 0.01) {
      # Refine with binary search
      lower <- RF_lambda
      upper <- test_rate
      
      while (upper - lower > 0.0001) {
        mid <- (lower + upper) / 2
        prob_mid <- estimate_loss_prob(mid, "fixed", 2000)
        
        if (prob_mid < 0.01) {
          upper <- mid
        } else {
          lower <- mid
        }
      }
      
      RF_safe <- upper
      break
    }
  }
  
  if (!exists("RF_safe")) {
    RF_safe <- tail(rate_candidates, 1)
    cat("Warning: May need higher rate than tested range\n")
  }
}

final_prob_fixed <- estimate_loss_prob(RF_safe, "fixed", 3000)
cat(sprintf("Safe Fixed Rate: %.4f%% (P(Loss) = %.3f%%)\n", RF_safe * 100, final_prob_fixed * 100))

#Find safe variable rate
cat("\nFinding safe variable rate (P(Loss) < 1%)...\n")

if (prob_loss_variable < 0.01) {
  RV_safe <- RV_lambda
  cat(sprintf("Current variable rate already achieves target: %.4f%%\n", RV_safe * 100))
} else {
  #Search for rate that gives P(Loss) < 1%
  rate_candidates <- seq(RV_lambda, RV_lambda + 0.3, by = 0.005)
  
  for (test_rate in rate_candidates) {
    test_prob <- estimate_loss_prob(test_rate, "variable", 1500)
    cat(sprintf("  Testing %.4f%% -> P(Loss) = %.2f%%\n", test_rate * 100, test_prob * 100))
    
    if (test_prob < 0.01) {
      #Refine with binary search
      lower <- RV_lambda
      upper <- test_rate
      
      while (upper - lower > 0.0001) {
        mid <- (lower + upper) / 2
        prob_mid <- estimate_loss_prob(mid, "variable", 2000)
        
        if (prob_mid < 0.01) {
          upper <- mid
        } else {
          lower <- mid
        }
      }
      
      RV_safe <- upper
      break
    }
  }
  
  if (!exists("RV_safe")) {
    RV_safe <- tail(rate_candidates, 1)
    cat("Warning: May need higher rate than tested range\n")
  }
}

final_prob_variable <- estimate_loss_prob(RV_safe, "variable", 3000)
cat(sprintf("Safe Variable Rate: %.4f%% (P(Loss) = %.3f%%)\n", RV_safe * 100, final_prob_variable * 100))


#Summary and Visualizations
cat("\n=== SUMMARY ===\n")
cat(sprintf("With 70%% recovery rate and 1%% annual PD:\n\n"))

cat(sprintf("Current Rates:\n"))
cat(sprintf("  - Fixed Rate (%.4f%%): P(Loss) = %.2f%%, E[NPV] = €%.0f\n", 
            RF_lambda * 100, prob_loss_fixed * 100, expected_npv_fixed))
cat(sprintf("  - Variable Rate (%.4f%%): P(Loss) = %.2f%%, E[NPV] = €%.0f\n", 
            RV_lambda * 100, prob_loss_variable * 100, expected_npv_variable))

cat(sprintf("\nRates for P(Loss) < 1%%:\n"))
cat(sprintf("  - Safe Fixed Rate: %.4f%% ", RF_safe * 100))
if (RF_safe > RF_lambda) {
  cat(sprintf("(+%.0f bp increase)\n", (RF_safe - RF_lambda) * 10000))
} else {
  cat("(already achieved)\n")
}

cat(sprintf("  - Safe Variable Rate: %.4f%% ", RV_safe * 100))
if (RV_safe > RV_lambda) {
  cat(sprintf("(+%.0f bp increase)\n", (RV_safe - RV_lambda) * 10000))
} else {
  cat("(already achieved)\n")
}
