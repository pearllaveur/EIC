# ====================================================================
# 1. General statistical functions
#
# alpha: Inequality parameter. Must be a finite scalar greater than 1.
# evi: Extreme-value index. Must be a finite scalar smaller than 1.
# x: Numeric sample. Must be non-negative with a positive mean.
# ====================================================================

# Required packages
library(ggplot2)
library(evmix)
library(evir)

# Tail extended Gini index (theoretical)
TEG <- function(alpha, evi) {
  (alpha - 1) / (alpha - evi)
}

# Extended Gini estimator
EGhat <- function(x, alpha) {
  x <- sort(x)
  n <- length(x)
  i <- seq_len(n)
  weights <- ((n + 1 - i) / n)^alpha -
    ((n - i) / n)^alpha
  1 - sum(weights * x) / mean(x)
}

# EIC estimator
#
# Computes the Excess extended Gini estimator for p = 1/n, ..., n
# and asymptotic pointwise confidence bounds (optional, evi is needed)
# associated with the direct tail extended Gini estimator.
EEGhat <- function(x, alpha, evi = NA_real_) {
  if (!is.numeric(x) || length(x) < 2L ||
      any(!is.finite(x))) {
    stop("'x' must contain at least two finite observations.")
  }
  x <- sort(x)
  n <- length(x)
  result <- matrix(data=NA, nrow=n, ncol=3)
  # column 1 = point estimate
  # column 2 = lower confidence bound
  # column 3 = upper confidence bound
  # Estimates for k = 1, ..., n - 1
  for (k in 1:(n-1)) {
    threshold <- x[n - k]
    idx <- (n - (1:k) + 1)
    excesses <- x[idx] - threshold
    weights <- ( (1:k)/k )^alpha - ( (0:(k-1))/k )^alpha
    mean_excess <- mean(excesses)
    # A zero mean excess makes this ratio undefined
    if (mean_excess > 0) {
      result[k,1] <-
        1 - sum(excesses * weights) / mean_excess # Direct tail extended Gini estimate at k
    }
  }
  # At k = n, the estimate equals the extended Gini estimate
  result[n, 1] <- EGhat(x, alpha)
  # Optional confidence bounds
  if (!is.na(evi)) {
    if (any(c(1 - 2 * evi,
              alpha - 2 * evi,
              2 * alpha - 2 * evi - 1) == 0)) {
      stop("The confidence interval is undefined for this evi.")
    }
    
    variance_factor <-
      TEG(alpha, evi)^2 *
      (4 * evi^2 - 2 * (alpha - 1) * evi + alpha) /
      ((1 - 2 * evi) *
         (alpha - 2 * evi) *
         (2 * alpha - 2 * evi - 1))
    
    if (!is.finite(variance_factor) ||
        variance_factor < 0) {
      stop("Infinite variance: The confidence interval is undefined.")
    }
    q <- qnorm(0.95, mean = 0, sd = variance_factor)
    k <- seq_len(n)
    margin <- (1 - evi) * q / sqrt(k)
    result[, 2] <- result[, 1] - margin
    result[, 3] <- result[, 1] + margin
  } else {
    result[, c(2, 3)] <- 0
  }
  
  result
}

# Indirect tail extended Gini estimator
# associated with the PWM estimator
# Computes the tail extended Gini estimates for k = 1, ..., n-1
TEGihat<- function(x,alpha){
  n <- length(x)
  values <- numeric(n-1)
  X <- sort(x)
  for (k in 1:(n-1)) {
    pwm <- gpd(x, threshold = X[n-k], method = "pwm")$par.ests[1]
    values[k] <- TEG(alpha,pwm)
  }
  values
}

# Hillplot
#
# Plots the Hillplot of the sample for k=1, ..., kmax.
# Highlights the point (kopt, Hill(kopt)) where Hill is the Hill estimator.
# (y0,y1): y axis bounds.
hillplot_ggplot <- function(x,kmax,kopt,y0,y1) { 
  HP=hillplot(x)
  df <- data.frame(k = HP$ks[1:kmax], Hill = HP$H[1:kmax],LCI = HP$cil.H[1:kmax],UCI = HP$ciu.H[1:kmax])
  ggplot(df, aes(x = k)) +
    geom_line(aes(y = Hill), color = "blue", linewidth = 1) +
    geom_line(aes(y = LCI), color = "black", linetype = "dashed", linewidth = 0.7) +
    geom_line(aes(y = UCI), color = "black", linetype = "dashed", linewidth = 0.7) +
    scale_x_continuous(
      expand = expansion(mult = c(0.02, 0.07))
    ) +
    annotate("point", x = kopt, y = HP$H[kopt], shape = 17, size = 5, color = "red", fill = "red")+
    labs(x = "", y = "", title = "") +
    ylim(y0,y1)+
    theme_minimal()+
    theme(axis.text = element_text(size=20))
}

# Pareto-quantile plot
# 
# Plots the Pareto-quantile plot of the sample
# and the line of slope = evi.
Pqplot <- function(x, k, evi){
  Xsort=sort(x)
  n=length(x) 
  x_vec <- log((k+1) / (1:k))
  y_vec <- log(Xsort[n - (1:k) + 1]) - rep(log(Xsort[n - k]), k)
  line_y <- evi * x_vec
  df <- data.frame(x = x_vec, y = y_vec, line_y = line_y)
  ggplot(df, aes(x = x, y = y)) +
    geom_point(colour="blue",size=2) +
    geom_line(aes(y = line_y),color="black",lwd=1) +
    labs(x = "", y = "", title = "") +
    theme_minimal()+
    theme(axis.text = element_text(size=20))
}

# ==============
# 2. Simulations
# ==============

# Additional required packages
library(dplyr)

# Set seed
set.seed(123)

# Generic simulation function BVMSE
#
# Generates simulated data for a given configuration
# Computes empirical relative bias and mean squared error
# of the direct tail extended Gini estimator
# and the indirect one associated with the PWM estimator
#
# N: Number of replicates
# n: Size of samples
# dist: Distribution to sample ("burr", "weibull" or "beta")
# evi: Extreme-value index (must coincides with the distribution)
# rho, a, theta: Distribution-specific parameters
BVMSE<-function(N, n, dist, evi, rho = NULL,a=NULL, theta=NULL, alpha){
  # Theoretical tail extended Gini index
  target <- TEG(alpha, evi)
  
  # Generate data
  data <- switch(dist,
                # Burr distribution in MDA(Fréchet)
                # evi > 0    
                # Parameter: rho < 0 
                "burr" = {
                  if(is.null(rho)) stop("rho is required for this distribution")
                  matrix(
                    actuar::rburr(N*n,
                                  scale=1,
                                  shape1=-1/rho,
                                  shape2=-rho/evi),
                    nrow=N
                  )
                },
                
                # Weibull distribution in MDA(Gumbel)
                # evi = 0
                # Parameter: theta > 0
                "weibull" = {
                  if(is.null(theta)) stop("theta is required for this distribution")
                  matrix(rweibull(N*n,theta,1),nrow=N)
                },
                
                # Beta distribution in MDA(Weibull)
                # evi < 0
                # Parameter: a > 0
                "beta" = {
                  if(is.null(a)) stop("a is required for this distribution")
                  matrix(rbeta(N*n,shape1=a,shape2=-1/evi),nrow=N)
                },
                stop("Unrecognised distibution")
  )
  # Direct and indirect tail extended Gini estimates
  Td <- t(vapply(seq_len(N),
                 function(j) EEGhat(data[j, ], alpha = alpha)[1:(n-1), 1],
                 numeric(n-1))) # Direct
  Ti <- t(apply(data,1,TEGihat,alpha=alpha)) # Indirect
  
  # Empirical relative biases
  RBd <- colMeans(Td)/target - 1 # Direct
  RBi <- colMeans(Ti)/target - 1 # Indirect
  
  # Empirical relative variances
  RVd <- apply(Td/target,2,var) # Direct
  RVi <- apply(Ti/target,2,var) # Indirect
  
  # Empirical relative mean squared error 
  RMSEd <- RBd**2 + RVd # Direct
  RMSEi <- RBi**2 + RVi # Indirect
  
  # Results formatting
  if (dist == "burr") {
    param <- rho
    param_name <- "rho"
    
  } else if (dist == "weibull") {
    param <- theta
    param_name <- "theta"
    
  } else if (dist == "beta") {
    param <- a
    param_name <- "a"
  }
  bias <- data.frame(
    k = 1:(n - 1),
    RBd = RBd,
    RBi = RBi
  ) %>%
    tidyr::pivot_longer(
      cols = c(RBd, RBi),
      names_to = "estimator",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      estimator = dplyr::recode(
        estimator,
        RBd = "Direct",
        RBi = "Indirect"
      ),
      measure = "RB"
    )
  rmse <- data.frame(
    k = 1:(n - 1),
    RMSEd = RMSEd,
    RMSEi = RMSEi
  ) %>%
    tidyr::pivot_longer(
      cols = c(RMSEd, RMSEi),
      names_to = "estimator",
      values_to = "value"
    ) %>%
    dplyr::mutate(
      estimator = dplyr::recode(
        estimator,
        RMSEd = "Direct",
        RMSEi = "Indirect"
      ),
      measure = "RMSE"
    )
  
  # Final dataframe of the results
  dplyr::bind_rows(bias, rmse) %>%
    dplyr::mutate(
      dist = dist,
      alpha = alpha,
      evi = evi,
      param = param,
      param_name = param_name
    )
}

# Generic simulation function simulate_BVMSE
#
# Generates simulation results for all parameter combinations
# specified in grid by applying the BVMSE function
# and combines the results into a single data frame
#
# grid: Data frame containing all combinations of parameters to consider
# (evi, the distribution-specific parameter and alpha)
# parameter: Name of the distribution-specific parameter that varies
# ("rho" for Burr, "theta" for Weibull or "a" for Beta)
simulate_BVMSE <- function(dist, grid, parameter, N, n) {
  
  dplyr::bind_rows(lapply(seq_len(nrow(grid)), function(i) {
    
    args <- list(
      N = N,
      n = n,
      dist = dist,
      evi = grid$evi[i],
      alpha = grid$alpha[i]
    )
    
    args[[parameter]] <- grid[[parameter]][i]
    
    do.call(BVMSE, args)
  }))
}

# Generic plotting function plot_BVMSE:
#
# Plots RB (left panel) and RMSE (right panel) in results
#
# results: Results produced by simulate_BVMSE
# dist_selection: Data distribution in simulate_BVMSE
# ylim_bias: Y axis limits to plot RB
# ylim_rmse: Y axis limits to plot RMSE
# alpha_supp: Additional values of alpha (other than 2)
# linetypes: Line types for additional values of alpha
plot_BVMSE <- function(results,
                       dist_selection = NULL, 
                       ylim_bias = NULL, 
                       ylim_rmse = NULL,
                       alpha_supp = NULL, 
                       linetypes = NULL) 
{
  
  data_plot <- results
  
  # Distribution selection
  if (!is.null(dist_selection)) {
    data_plot <- data_plot %>%
      dplyr::filter(dist == dist_selection)
  }
  
  # Additional values of alpha
  # Permanent: alpha = 2 
  if (is.null(alpha_supp)) { alpha_supp <- numeric(0) }
  alpha_to_plot <- unique(c(2, alpha_supp))
  
  # Estimator selection
  data_plot <- data_plot %>% 
    dplyr::filter( 
      (estimator == "Direct" &
         alpha %in% alpha_to_plot) | 
        (estimator == "Indirect" &
           alpha %in% alpha_supp) 
    )
  
  # Distribution parameters identification
  if (dist_selection == "burr") {
    
    data_plot <- data_plot %>%
      dplyr::mutate(
        param_label = paste0(
          "evi = ", round(evi,2),
          ", rho = ", param
        )
      )
    
  } else if (dist_selection == "weibull") {
    
    data_plot <- data_plot %>%
      dplyr::mutate(
        param_label = paste0(
          "evi = ", round(evi,2),
          ", theta = ", param
        )
      )
    
  } else if (dist_selection == "beta") {
    
    data_plot <- data_plot %>%
      dplyr::mutate(
        param_label = paste0(
          "evi = ", round(evi,2),
          ", a = ", param
        )
      )
  }
  
  # Colors: One color for each parameter value
  # Shades: Dark for direct estimator and light for indirect estimator
  comb <- data_plot %>%
    dplyr::distinct(param_label) %>%
    dplyr::pull(param_label)
  colors_base <- c(
    "blue",
    "red",
    "darkgreen",
    "yellow",
    "purple",
    "black",
    "grey",
    "brown"
  )
  # If more parameters than available colors
  if (length(comb) > length(colors_base)) {
    colors_base <- grDevices::colorRampPalette(
      colors_base
    )(length(comb))
  } else {
    colors_base <- colors_base[1:length(comb)]
  }
  names(colors_base) <- comb
  
  # Lightening colors function
  lightening <- function(color, factor = 0.65) {
    rgb_col <- grDevices::col2rgb(color)
    
    rgb_light <- rgb_col +
      (255 - rgb_col) * factor
    
    grDevices::rgb(
      rgb_light[1],
      rgb_light[2],
      rgb_light[3],
      maxColorValue = 255
    )
  }
  
  # Dark colors
  colors_direct <- colors_base
  
  # Light colors
  colors_indirect <- sapply(
    colors_base,
    lightening
  )
  
  names_direct <- paste(
    "Direct",
    comb,
    sep = " - "
  )
  
  names_indirect <- paste(
    "Indirect",
    comb,
    sep = " - "
  )
  
  colors <- c(
    colors_direct,
    colors_indirect
  )
  
  names(colors) <- c(
    names_direct,
    names_indirect
  )
  
  # Color variable
  data_plot <- data_plot %>%
    dplyr::mutate(
      color = ifelse(
        estimator == "Direct",
        paste("Direct",param_label,sep=" - "),
        paste("Indirect",param_label,sep=" - ")
      )
    )
  
  # Line types 
  # alpha = 2: Solid 
  # Additional values: Defined by the user
  if (is.null(linetypes)) { # First additional alpha: Dashed (by default)
    linetypes <- rep( "dashed", length(alpha_supp) ) 
  } 
  if (length(linetypes) != length(alpha_supp)) {
    stop( "The number of line types must be equal to ", "the number of values in alpha_supp." ) 
  }
  types_lines <- c( "2" = "solid" ) 
  if (length(alpha_supp) > 0) {
    types_supp <- setNames( linetypes, as.character(alpha_supp) ) 
    types_lines <- c( types_lines, types_supp ) 
  }
  
  # RB
  p_bias <- data_plot %>%
    dplyr::filter(measure == "RB") %>%
    ggplot2::ggplot(
      ggplot2::aes(
        x = k,
        y = value,
        color = color,
        linetype = factor(alpha),
        group = interaction(color, alpha)
      )
    ) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::scale_color_manual(
      values = colors
    ) +
    ggplot2::scale_linetype_manual( 
      values = types_lines 
    ) +
    ggplot2::labs(
      title = "",
      x = "",
      y = "",
      color = "",
      linetype = expression(alpha)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme( legend.position = "none" )
  
  if (!is.null(ylim_bias)) {
    p_bias <- p_bias +
      ggplot2::coord_cartesian(ylim = ylim_bias)
  }
  
  # RMSE
  p_rmse <- data_plot %>%
    dplyr::filter(measure == "RMSE") %>%
    ggplot2::ggplot(
      ggplot2::aes(
        x = k,
        y = value,
        color = color,
        linetype = factor(alpha),
        group = interaction(color, alpha)
      )
    ) +
    ggplot2::geom_line(linewidth = 0.8) +
    ggplot2::scale_color_manual(
      values = colors
    ) +
    ggplot2::scale_linetype_manual( values = types_lines ) +
    ggplot2::labs(
      title = "",
      x = "",
      y = "",
      color = "",
      linetype = expression(alpha)
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme( legend.position = "none" )
  
  if (!is.null(ylim_rmse)) {
    p_rmse <- p_rmse +
      ggplot2::coord_cartesian(ylim = ylim_rmse)
  }
  
  # Two charts side by side
  gridExtra::grid.arrange(
    p_bias,
    p_rmse,
    ncol = 2
  )
}

#############################
# Choose N,n and alpha values
#############################
N <- 1000
n <- 1000
alphas <- c(2,3/2)

##################################
# Burr distribution with fixed rho 
##################################
rho <- -1
evis <- c(1/5, 1/3)

# Compute results
res_burr_rho_fixed <- simulate_BVMSE(
  dist = "burr",
  grid = expand.grid(evi = evis, rho = rho, alpha = alphas),
  parameter = "rho",
  N = N, n = n
)

# Save results
# saveRDS(res_burr_rho_fixed, file = "res_burr_rho_fixed.rds")

# Plot results
plot_BVMSE(
  res_burr_rho_fixed,
  dist_selection = "burr",
  alpha_supp = 3/2,
  linetypes = "dashed",
  ylim_bias = c(-0.5,0),
  ylim_rmse = c(0,0.3)
)

##################################
# Burr distribution with fixed evi
##################################
evi <- 1/4
rhos <- c(-1, -1/5)

# Compute results
res_burr_gamma_fixed <- simulate_BVMSE(
  dist = "burr",
  grid = expand.grid(rho = rhos, evi = evi, alpha = alphas),
  parameter = "rho",
  N = N, n = n
)

# Save results
# saveRDS(res_burr_gamma_fixed, file = "res_burr_gamma_fixed.rds")

# Plot results
plot_BVMSE(
  res_burr_gamma_fixed,
  dist_selection = "burr",
  alpha_supp = 3/2,
  linetypes = "dashed",
  ylim_bias = c(-0.5,0.2),
  ylim_rmse = c(0,0.3)
)

################################
# Weibull distribution (evi = 0)
################################
evi <- 0
thetas <- c(1/2, 2)

# Compute results
res_weibull <- simulate_BVMSE(
  dist = "weibull",
  grid = expand.grid(theta = thetas, evi = evi, alpha = alphas),
  parameter = "theta",
  N = N, n = n
)

# Save results
# saveRDS(res_weibull, file = "res_weibull.rds")

# Plot results
plot_BVMSE(
  res_weibull,
  dist_selection = "weibull",
  alpha_supp = 3/2,
  linetypes = "dashed",
  ylim_bias = c(-0.5,0.5),
  ylim_rmse = c(0,0.3)
)

##################################
# Beta distribution with fixed evi
##################################
evi <- -1/2
as <- c(1/2, 2)

# Compute results
res_beta_gamma_fixed <- simulate_BVMSE(
  dist = "beta",
  grid = expand.grid(a = as, evi = evi, alpha = alphas),
  parameter = "a",
  N = N, n = n
)

# Save results
# saveRDS(res_beta_gamma_fixed, file = "res_beta_gamma_fixed.rds")

# Plot results
plot_BVMSE(
  res_beta_gamma_fixed,
  dist_selection = "beta",
  alpha_supp = 3/2,
  linetypes = "dashed",
  ylim_bias = c(-0.5,0.5),
  ylim_rmse = c(0,0.3)
)

################################
# Beta distribution with fixed a
################################
evis <- c(-1/2, -1/3)
a <- 2

# Compute results
res_beta_a_fixed <- simulate_BVMSE(
  dist = "beta",
  grid = expand.grid(evi = evis, a = a, alpha = alphas),
  parameter = "a",
  N = N, n = n
)

# Save results
saveRDS(res_beta_a_fixed, file = "res_beta_a_fixed.rds")

# Plot results
plot_BVMSE(
  res_beta_a_fixed,
  dist_selection = "beta",
  alpha_supp = 3/2,
  linetypes = "dashed",
  ylim_bias = c(-0.5,0),
  ylim_rmse = c(0,0.3)
)

# =========================
# 3. Real data: GHG per GDP
# =========================

# Additional required packages
library(ReIns)

# Import data
data <- readRDS("CO2perGDP_2024_final.rds")

# ==================
# 3.1. Tail analysis
# ==================
# Histogram
ggplot(data.frame(data), aes(x = data,y=after_stat(density))) +
  geom_histogram(bins = 50, fill = "blue", color = "black",linewidth=0.3)+
  labs(x = "", y = "", title = "")+
  theme_minimal()+
  theme(axis.text = element_text(size=20))

# Hill estimate at kstar
# where kstar is selected by minimizing the AMSE of the Hill estimator
HP <- Hill.kopt(data)
kstar <- HP$kopt
pstar <- kstar/length(data)
hillstar <- HP$gammaopt

# Hillplot
hillplot_ggplot(data,length(data)-1,kstar,0,1)

# Pareto-quantile plot
Pqplot(data, kstar, hillstar)

# ========================
# 3.2. Inequality analysis
# ========================

# EIC estimate (alpha = 2)
EIC <- EEGhat(data, 2, NA)[,1]

# Classical Gini estimate (alpha = 2)
EG <- EGhat(data,2)

# Direct tail Gini index estimate
TEGd <- EIC[kstar]

# Indirect tail Gini index estimate 
# associated with the Hill estimator
TEGi <- TEG(2,hillstar) 

# Convert estimation results into a data frame
df_plot <- 
  data.frame(
    k = seq(from=1,to=length(data),by=1),
    p = seq(from=1,to=length(data),by=1)/length(data),
    EIC = EIC,
    pstar = kstar / length(data),
    TEGd = rep(TEGd,length(data)),
    TEGi = rep(TEGi,length(data)),
    LCI = EEGhat(data, 2, hillstar)[,2], 
    UCI = EEGhat(data, 2, hillstar)[,3],
    EG = rep(EG, length(data)),
    alpha = "alpha = 2"
  )

# First k to get positive lower confidence bounds
kmin <- min(df_plot$k[df_plot$LCI > 0])

# Final plot
ggplot(df_plot, aes(x = p)) +
  # EIC
  geom_line(
    data = subset(df_plot, k >= kmin),
    aes(y = EIC, color = "EIC"),
    linewidth = 1
  ) + 
  # CI
  geom_line(
    data = subset(df_plot, k >= kmin),
    aes(y = LCI, color = "CI"
    ),
    linewidth = 1,
    linetype = "dotted"
  ) +
  geom_line(
    data = subset(df_plot, k >= kmin),
    aes(y = UCI, color = "CI"
    ),
    linewidth = 1,
    linetype = "dotted"
  ) +
  # Gini estimate
  geom_line(
    aes(y = EG, color = "EG"),
    linewidth = 1
  ) +
  # Direct tail Gini estimate
  geom_line(
    aes(y = TEGd, color = "TEG"),
    linewidth = 1
  ) +
  # Indirect tail Gini estimate
  geom_line(
    aes(y = TEGi, color = "TEG"),
    linewidth = 1,
    linetype="dashed"
  ) +
  scale_color_manual(
    values = c(
      "EIC" = "blue",
      "EG" = "red",
      "CI" = "black",
      "TEG" = "darkgreen"
    )
  ) +
  labs(
    title = "",
    x = "",
    y = "",
    color = "",
    linetype = ""
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text = element_text(size=20)
  )

# Asymptotic confidence interval 
# of the direct tail Gini estimator at kstar
ICstar <- c(df_plot$LCI[kstar],df_plot$UCI[kstar])

# =====================
# 4. Real data: Incomes
# =====================

# Define countries
countries <- c(
  "Austria",
  "Belgium",
  "Finland",
  "France",
  "Greece",
  "Italy",
  "Netherlands",
  "Namibia",
  "South Africa"
)

# Import data
data <- setNames(
  lapply(countries,
         function(country){readRDS(paste0(tolower(gsub(" ", "", country)), ".rds"))}
  ),
  countries)

# ===================
# 4.1. Tail analysis
# ===================

# Select country
country <- "Austria"
x <- data[[country]]

# Histogram
ggplot(data.frame(x), aes(x = x,y=after_stat(density))) +
  geom_histogram(bins = 50, fill = "blue", color = "black",linewidth=0.3)+
  labs(x = "", y = "", title = "")+
  theme_minimal()+
  theme(axis.text = element_text(size=20))

# Hill estimate at kstar
# where kstar is selected by minimizing the AMSE of the Hill estimator
HP <- Hill.kopt(x)
kstar <- HP$kopt
hillstar <- HP$gammaopt

# Hillplot
hillplot_ggplot(x,length(x)-1,kstar,0,1)

# Pareto-quantile plot
Pqplot(x,kstar,hillstar)

# ========================
# 4.2. Inequality analysis
# ========================

# estimate function:
#
# data: Income data set
# country: "Country name"
#
# Returns:
# - Sample size (n)
# - EIC estimate (EIC)
# - Gini estimate (EG, alpha = 2)
# - Selected k by minimizing the AMSE of the Hill estimator (kstar)
# - Corresponding proportion (pstar)
# - Hill estimate at kstar
# - Direct and indirect tail Gini estimates (alpha = 2)

estimate <- function(x,country) {
  n <- length(x)
  # EIC
  EIC <- EEGhat(x, 2,NA)[,1] 
  # Gini
  EG <- EGhat(x, 2) 
  HP <- Hill.kopt(x)
  kstar <- HP$kopt
  # Extreme-value index (Hill) estimate
  hillstar <- HP$gammaopt
  pstar <- kstar / n
  # Direct tail Gini estimate
  TEGd <- EIC[kstar]
  # Indirect tail Gini estimate
  TEGi <- TEG(2,hillstar)
  # Results list
  list(
    country = country,
    n = n,
    EIC = EIC,
    EG = EG,
    kstar = kstar,
    pstar = pstar,
    hillstar = hillstar,
    TEGd = TEGd,
    TEGi = TEGi
  )
}

# Results
results <- lapply(
  names(data),
  function(country) {
    estimate(data[[country]], country)
  }
)
names(results) <- names(data)

# Save results
# saveRDS(results, file = "results_income.rds")

# Convert estimation results into a data frame
prepare_plot_data <- function(res) {
  p <- seq_along(res$EIC) / res$n
  data.frame(
    p = p,
    EIC = res$EIC,
    country = res$country
  ) |>
    subset(p >= 0.01)
}

# Combine results across countries
df_all <- do.call(
  rbind,
  lapply(results, prepare_plot_data)
)

# Define country colors
country_colors <- c(
        "Austria"     = "red",
        "Belgium"    = "blue",
        "Finland"    = "darkgreen",
        "France"     = "purple",
        "Greece"     = "orange",
        "Italy"      = "black",
        "Netherlands"= "#F781BF",
        "Namibia"     = "grey",
        "South Africa"    = "#0FC0FC"
)

# Plot associated EIC estimates
ggplot(
  df_all,
  aes(
    x = p,
    y = EIC,
    color = country,
    group = country
  )
) +
  geom_line(linewidth = 0.8) +
  scale_color_manual(values = country_colors) +
  coord_cartesian(ylim = c(0.34, 0.76)) +
  labs(
    x = "",
    y = "",
    color = ""
  ) +
  theme_minimal() +
  theme(
    legend.position = "none",
    axis.text = element_text(size = 15)
  )