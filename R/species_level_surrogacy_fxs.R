library(FD)
library(parallel)
library(foreach)
library(doParallel)
library(ape)
library(arrow)

# Load Mazel et al fxs

  source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")

# Robust convhull

  source("R/robust_convhulln.R")

# Function to generate a random FD curve

  source("R/random_fd_curve.R")

# Function to generate a maximum FD curve

  source("R/maximum_fd_curve.R")


