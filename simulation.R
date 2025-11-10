#--------------------
# Load the functions
#
source("functions.R")
#------------------
# Simulation Study:

sim <- rBSBC(150, copula = "FGM", theta = 0.5,  dist = "Simplex",
             par1 = c(0.5, 7.1), par2 = c(0.5, 5))

y <- data.frame(sim[,1],sim[,2])
est <- estimBSB_FGM(y, dist = "Simplex") 

#--------------------------------------
# Calculation of the joint expectation:
theta <- c(est$parameters[1],est$parameters[3],
           est$parameters[2],est$parameters[4], 
           est$parameters[5])
eBsimplex(theta, method = "struve")
eBsimplex(theta, method = "bessel") 
#----------------------------------
#
# Plot BSD Joint Density
#
plot_simplex_FGM(y, est, "contour")
plot_simplex_FGM(y, est, "surface3d")
#------------------------------------
#-------------------------------------------------------------------------------