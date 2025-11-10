#---------------------
# Required packages
#
library(ggplot2)
library(gamlss)
library(numDeriv)
library(readxl)
library(copula)
library(dplyr)
library(gamlss.dist)

#----------------------
# Loading functions
#
source("functions.R")
#----------------------
#-----------------------------------------------
# Loading the data
#
setwd('...') # Set the working directory.
dados <- read_excel('.../trt5.xlsx') #  Load the data.
View(dados_dsb)

# Defining the y's
y <- data.frame(dados_dsb$Depression, 
                dados_dsb$Alcohol_use_disorders)

#-------------------------------------------------
cat("=== STARTING ANALYSIS WITH REAL DATA ===\n")
cat("Data dimensions:", dim(y), "\n")
cat("Summary of variables:\n")
print(summary(y))

# Fit model with Simplex distribution
cat("\n1. FITTING SIMPLEX MODEL...\n")
result_simplex <- estimBSB_FGM(y, dist = "Simplex")

# Fit model with Beta distribution  
cat("\n2. FITTING BETA MODEL...\n")
result_beta <- estimBSB_FGM(y, dist = "Beta")

# Compare both models
cat("\n3. COMPARING MODELS...\n")
comparison <- compare_FGM_models(y)
###################################

#--------------------------------------------------------------------------
#--------------------------------------
# Calculation of the joint expectation:
#
theta <- c(result_simplex$parameters[1],result_simplex$parameters[3],
                 result_simplex$parameters[2],result_simplex$parameters[4], 
                 result_simplex$parameters[5])
eBsimplex(theta, method = "struve")
eBsimplex(theta, method = "bessel") 
###################################

#---------------------------------------------
# In the final analysis section, replace with:
cat("\n4. GENERATING IMPROVED PLOTS...\n")

# Individual plots for details
cat("\n5. DETAILED INDIVIDUAL PLOTS...\n")

plot_simplex_FGM(y, result_simplex, "contour")
plot_simplex_FGM(y, result_simplex, "surface3d")
plot_beta_FGM(y, result_beta, "contour")
plot_beta_FGM(y, result_beta, "surface3d")

cat("\n=== ANALYSIS COMPLETED ===\n")

###---------------------------------------------

ggplot(dados_dsb, aes(x = Depression)) +
  geom_histogram(
    aes(y = after_stat(density)),
    fill = "white",
    color = "black",
    binwidth = 0.005
  ) +
  geom_density(
    color = "red",
    fill = "blue",
    alpha = 0.2,
    linewidth = 1
  ) +
  labs(
    title = "", 
    x = "Depression",
    y = "density"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.line = element_line(colour = "black", linewidth = 0.6),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    axis.title.x = element_text(size = 16, face = "bold"),  
    axis.title.y = element_text(size = 16, face = "bold")   
  )

#-------------------------------------------------

ggplot(dados_dsb, aes(x = Alcohol_use_disorders)) +
  geom_histogram(
    aes(y = after_stat(density)),
    fill = "white",
    color = "black",
    binwidth = 0.005
  ) +
  geom_density(
    color = "red",
    fill = "blue",
    alpha = 0.2,
    linewidth = 1
  ) +
  labs(
    title = "",
    x = "Alcohol use Disorders",
    y = "density"
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(face = "bold", hjust = 0.5),
    axis.line = element_line(colour = "black", linewidth = 0.6),
    panel.border = element_rect(colour = "black", fill = NA, linewidth = 0.8),
    axis.title.x = element_text(size = 16, face = "bold"),
    axis.title.y = element_text(size = 16, face = "bold") 
  )
###-----------------------------------------------------------------------------




