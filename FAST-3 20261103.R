# This is identical to 20261019 but has an updated recruitment rate

rm(list=ls())

# Set working directory 
setwd("C:/Users/Arlene Jiang/OneDrive - SickKids/Documents/PRACTICAL/FAST-3")

# Import relevant packages
library(INLA)
library(doParallel)

# Trial data parameters
pdf <- readRDS("pdf_outcome.rds")

# Set parameters for sample size
n_burn <- 500/2
n_add <- 120/2
n_max <- 5000/2

# Set parameters for stopping rules
sup_thresh <- 0.99 # prob sup
fut_thresh <- 0.95 # prob fut

# Set parameter for OR
OR <- 1.3

trial_simulation <- function(OR, sup_thresh, fut_thresh, n_burn, n_add, n_max,
                             pdf) {
  or_string <- paste0(OR)
  # Create patient data
  outcome_UC <- sample(pdf$VFDs, replace=T, prob=pdf$`1`, n_max)
  outcome_TX <- sample(pdf$VFDs, replace=T, prob=pdf[,or_string], n_max) 
  
  # Create analysis schedule 
  schedule <- c(seq(n_burn, n_max, n_add), n_max)
  schedule <- schedule[!duplicated(schedule)] # Removes duplicated n_max if applicable
  
  # Create result dataframe
  result <- data.frame (
    sample_size = NA,
    te = NA,
    conclusion = NA
  )
  
  for (n_analysis in schedule) {
    # Assemble dataset
    data <- data.frame(
      trt=rep(c(0,1), each=n_analysis),
      outcome=c(outcome_UC[1:n_analysis], outcome_TX[1:n_analysis])
    )
    
    # Adjusts categories if k < 10
    data$outcome <- as.numeric(factor(data$outcome))
    
    # Run model
    model <- inla(outcome~trt,
                  family="pom",
                  data=data, 
                  control.family = list(hyper = list(theta1 = list(param = 1))))
    
    # Extract treatment effect, its distribution, and relevant posterior probs
    if (exists('model')) {
      te <- exp(model$summary.fixed["trt", '0.5quant']) # Exponentiate median
      te_dist <- model$marginals.fixed$trt
      rm(model)
      prob_sup <- 1 - inla.pmarginal(0, te_dist)
      prob_fut <- inla.pmarginal(log(1.2), te_dist)
      
      # Superiority
      if (prob_sup >= sup_thresh) {
        result$sample_size <- n_analysis * 2 # Total sample size = per arm * 2
        result$te <- te
        result$conclusion <- "Superiority"
        return(result)
      }
      # Futility
      else if (prob_fut >= fut_thresh) {
        result$sample_size <- n_analysis * 2 # Total sample size = per arm * 2
        result$te <- te
        result$conclusion <- "Futility"
        return(result)
      }
    }
    else {
      # Return NA's if model doesn't run
      result$conclusion <- "Error"
      return(result)
    }
  }
  # Inconclusive result
  result$sample_size <- n_analysis * 2 # Total sample size = per arm * 2
  result$te <- te
  result$conclusion <- "Inconclusive"
  return(result)
}

# Test
trial_simulation(1, sup_thresh, fut_thresh, n_burn, n_add, n_max, pdf)


# # Set parameters for OR
# OR <- 1
# 
# # Set parameters for sample size
# n_burn <- 1000
# n_add <- 1000
# n_max <- 25000
# 
# # Set parameters for stopping rules
# noninf_prob <- 0.99
# inf_prob <- 0.975
n_sim <- 1000
ncores <- detectCores() - 2
registerDoParallel(cores=ncores/2)
inla.setOption('num.threads', 2)
params <- read.csv('cases 20261019.csv')
for (p in 1:nrow(params)) {
  OR <- params$OR[p] #alter this for different treatment effect odds ratio settings
  n_burn <- params$n_burn[p] #alter this for different initial enrollment before analysis settings
  n_add <- params$n_add[p] 
  n_max <- params$n_max[p]
  sup_thresh <- params$sup_thresh[p]
  fut_thresh <- params$fut_thresh[p]
  
  Sim_Res <- foreach(k=1:n_sim, .combine=rbind,
                     .packages=c("INLA")
  ) %dopar% { 
    set.seed(k + 123)
    trial_simulation(OR = OR, sup_thresh = sup_thresh, fut_thresh = fut_thresh, 
                     n_burn = n_burn, n_add = n_add, n_max = n_max, pdf = pdf)
  }
  saveRDS(Sim_Res, paste0("Results 20261103/OR_", OR, "sup_", sup_thresh,
                                 "fut_", fut_thresh, "burn_", n_burn *2, "add_",
                                 n_add*2, "max_", n_max*2, ".rds"))
}
stopImplicitCluster()
