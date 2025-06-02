library(FD)
library(parallel)
library(foreach)
library(doParallel)
library(ape)
library(arrow)

# Load Mazel et al fxs

  source("https://raw.githubusercontent.com/FloMazel/FD_PD_Max/master/FD_PD_Max_Functions")

# Function to avoid convhull errors

  robust_convhulln<-function(matrix){

    tryCatch(expr = geometry::convhulln(p = matrix,options = "FA")$vol,
             warning = function(w){print("something broke")},
             error = function(e) {0 }
    )
  }

# Function to generate a random FD curve

  source("R/random_fd_curve.R")

# Function to generate a maximum FD curve

  source("R/maximum_fd_curve.R")


