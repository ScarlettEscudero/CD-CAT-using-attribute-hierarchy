################################################################################
## CD-CAT Simulation with hierarchical attributes                              #
## CAT course Fall 2025                                                        #
## Scarlett Escudero                                                           #
## Version: November 2025                                                      #
################################################################################

library(GDINA)
library(cdcatR)
library(dplyr)

source("cdcat_sim_functions.R") 
load("cdcat_ready_for_sim.RData")

## Setup -----------------------------------------------------------------------

set.seed(1645)

N <- 1000
J <- 300
K <- 6 # main number of attributes according to Tjoe & de la Torre
replicas <- 1:10

attr_hierarchy_levels <- c("none", "linear", "divergent", "pyramidal")
stopping_rules <- c("fixed15", "post080")   # fixed length and posterior >= .80 and with content constraints

conditions <- expand.grid(
hierarchy = attr_hierarchy_levels,
stopping = stopping_rules,
replica = replicas
)
conditions$condition_id <- seq_len(nrow(conditions))
rownames(conditions) <- NULL

set.seed(635)
conditions$seed <- as.numeric(
  paste0(conditions$condition_id,
         sample(1:100000, nrow(conditions), replace = TRUE))
)


# Generate and store all true alphas for all conditions
all_true_alpha <- vector("list", length = nrow(conditions))
names(all_true_alpha) <- apply(conditions, 1, function(row) {
  paste0("cond_",
         row[["hierarchy"]], "_",
         row[["stopping"]], "_rep_", row[["replica"]], "_",
         row[["seed"]])
})

for (r in 1:nrow(conditions)) {
  cond <- conditions[r, ]
  all_true_alpha[[r]] <- generate_alpha_hier(
    N = N,
    K = K,
    hierarchy = cond$hierarchy,
    seed = cond$seed
  )
}

#save(all_true_alpha, file = "true_alphas_all_conditions.RData")

# Generate Q-matrices for each attribute hierarchy levels (4 in total)
Q_by_hier <- lapply(attr_hierarchy_levels, function(h) generate_Q_hier(J = 300, hierarchy = h))
names(Q_by_hier) <- attr_hierarchy_levels

Q_none <- generate_Q_hier(J = 300, hierarchy = "none")
Q_linear <- generate_Q_hier(J = 300, hierarchy = "linear")
Q_divergent <- generate_Q_hier(J = 300, hierarchy = "divergent")
Q_pyramidal <- generate_Q_hier(J = 300, hierarchy = "pyramidal")


# Generate item banks
item.bank_none <- cdcatR::gen.itembank(
  Q = Q_none,
  model = "GDINA",
  gs.parm = data.frame(g = runif(J, 0.1, 0.2), s = runif(J, 0.1, 0.2))  # low slip and guessing
)

item.bank_linear <- cdcatR::gen.itembank(
  Q = Q_linear,
  model = "GDINA",
  gs.parm = data.frame(g = runif(J, 0.1, 0.2), s = runif(J, 0.1, 0.2))  # low slip and guessing
)

item.bank_divergent <- cdcatR::gen.itembank(
  Q = Q_divergent,
  model = "GDINA",
  gs.parm = data.frame(g = runif(J, 0.1, 0.2), s = runif(J, 0.1, 0.2))  # low slip and guessing
)

item.bank_pyramidal <- cdcatR::gen.itembank(
  Q = Q_pyramidal,
  model = "GDINA",
  gs.parm = data.frame(g = runif(J, 0.1, 0.2), s = runif(J, 0.1, 0.2))  # low slip and guessing
)

## Prepare storage -------------------------------------------------------------
cdcat_random_list <- vector("list", length = nrow(conditions))
cdcat_PWKL_prior_list <- vector("list", length = nrow(conditions))
cdcat_GDI_prior_list <- vector("list", length = nrow(conditions))
# cdcat_PWKL_withoutprior_list <- vector("list", length = nrow(conditions))
# cdcat_GDI_withoutprior_list <- vector("list", length = nrow(conditions))

cond_labels <- apply(conditions, 1, function(row) {
  paste0("cond_",
         row[["hierarchy"]], "_",
         row[["stopping"]], "_rep_", row[["replica"]], "_",
         row[["seed"]])
})
names(cdcat_random_list) <- cond_labels
names(cdcat_PWKL_prior_list) <- cond_labels
names(cdcat_GDI_prior_list) <- cond_labels
# names(cdcat_PWKL_withoutprior_list) <- cond_labels
# names(cdcat_GDI_withoutprior_list) <- cond_labels

# Start simulation -------------------------------------------------------------
start <- Sys.time()
for (r in 1:nrow(conditions)) {
  cond <- conditions[r, ]
  cat("Progress: Condition", r, "of", nrow(conditions))
  
  hierarchy <- as.character(cond$hierarchy)
  stopping  <- cond$stopping
  seed <- cond$seed
  
  # True alphas for this condition
  alpha_true <- all_true_alpha[[r]]
  
  # Choose Q and item bank
  
  if (cond$hierarchy == "none") {
    Q <- Q_none
    item_bank <- item.bank_none
  } else if (cond$hierarchy == "linear") {
    Q <- Q_linear
    item_bank <- item.bank_linear
  } else if (cond$hierarchy == "divergent") {
    Q <- Q_divergent
    item_bank <- item.bank_divergent
  } else if (cond$hierarchy == "pyramidal") {
    Q <- Q_pyramidal
    item_bank <- item.bank_pyramidal
  }
  
  # simulate responses
  gen_obj <- gen.data(
    N = nrow(alpha_true),
    R = 1,
    item.bank = item_bank,
    att.profiles = alpha_true)
  dat <- as.data.frame(gen_obj$simdat)
  
  # fit GDINA model to item bank responses
  fit <- GDINA::GDINA(dat = dat, Q = Q, model = "GDINA", verbose = 0)
  
  # hierarchical prior for this hierarchy
  att_prior <- make_prior_hier(K = K, hierarchy = hierarchy)
  
  # stopping rule settings
  if (stopping == "fixed15") {
    FIXED.LENGTH  <- TRUE
    MAXJ <- 15
    precision.cut <- 0.80   # unused in fixed-length, but ok to set
  } else {   # stopping == "post080"
    FIXED.LENGTH  <- FALSE
    MAXJ <- 35      
    precision.cut <- 0.80
  }
  
  cond_name <- cond_labels[r]
  
  ## ISS: Random
  start_random <- Sys.time()
  res_cdcat_random <- cdcat(
    fit = fit,
    dat = dat,
    itemSelect = "random",
    MAXJ = MAXJ,
    FIXED.LENGTH = FIXED.LENGTH,
    startRule = "random",
    startK = TRUE,
    att.prior = att_prior, # hierarchical prior
    initial.distr = att_prior, # makes first item hierarchy-aware too
    precision.cut = precision.cut,
    n.cores = 4,
    seed = seed
  )
  end_random <- Sys.time()
  time_random <- end_random - start_random
  
  res_cdcat_random_sum <- cdcat.summary(
    cdcat.obj = res_cdcat_random,
    alpha = alpha_true,
    plots = FALSE)
  
  overlap_rate_random <- res_cdcat_random_sum$item.exposure$stats[7]
  names(overlap_rate_random) <- paste0("overlap_rate_", "random")
  PCA_random <- res_cdcat_random_sum$alpha.recovery$PCA   # attribute-level (CAC)
  names(PCA_random) <- paste0(names(PCA_random), "_random")
  PCV_random <- res_cdcat_random_sum$alpha.recovery$PCV   # vector-level (CVC)
  names(PCV_random) <- paste0("PCV_", names(PCV_random), "_random")
  
  cdcat_random_list[[cond_name]] <- list(
    cdcat   = res_cdcat_random,
    summary = res_cdcat_random_sum)
  
  ## ISS: PWKL with prior
  start_PWKL_prior <- Sys.time()
  res_cdcat_PWKL_prior <- cdcat(
    fit = fit,
    dat = dat,
    itemSelect = "PWKL",
    MAXJ = MAXJ,
    FIXED.LENGTH = FIXED.LENGTH,
    startRule = "random",
    startK = TRUE,
    att.prior = att_prior,
    initial.distr = att_prior,
    precision.cut = precision.cut,
    n.cores = 4,
    seed = seed
  )
  end_PWKL_prior <- Sys.time()
  time_PWKL_prior <- end_PWKL_prior - start_PWKL_prior
  
  res_cdcat_PWKL_prior_sum <- cdcat.summary(
    cdcat.obj = res_cdcat_PWKL_prior,
    alpha = alpha_true,
    plots  = FALSE)
  
  overlap_rate_PWKL_prior <- res_cdcat_PWKL_prior_sum$item.exposure$stats[7]
  names(overlap_rate_PWKL_prior) <- paste0("overlap_rate_", "PWKL_prior")
  PCA_PWKL_prior <- res_cdcat_PWKL_prior_sum$alpha.recovery$PCA
  names(PCA_PWKL_prior) <- paste0(names(PCA_PWKL_prior), "_PWKL_prior")
  PCV_PWKL_prior <- res_cdcat_PWKL_prior_sum$alpha.recovery$PCV
  names(PCV_PWKL_prior) <- paste0("PCV_", names(PCV_PWKL_prior), "_PWKL_prior")
  
  cdcat_PWKL_prior_list[[cond_name]] <- list(
    cdcat   = res_cdcat_PWKL_prior,
    summary = res_cdcat_PWKL_prior_sum)
  
  ## ISS: GDI with prior
  start_GDI_prior <- Sys.time()
  res_cdcat_GDI_prior <- cdcat(
    fit = fit,
    dat = dat,
    itemSelect = "GDI",
    MAXJ = MAXJ,
    FIXED.LENGTH  = FIXED.LENGTH,
    startRule = "random",
    startK = TRUE,
    att.prior = att_prior,
    initial.distr = att_prior,
    precision.cut = precision.cut,
    n.cores = 4,
    seed = seed
  )
  end_GDI_prior <- Sys.time()
  time_GDI_prior <- end_GDI_prior - start_GDI_prior
  
  res_cdcat_GDI_prior_sum <- cdcat.summary(
    cdcat.obj = res_cdcat_GDI_prior,
    alpha = alpha_true,
    plots = FALSE)
  
  overlap_rate_GDI_prior <- res_cdcat_GDI_prior_sum$item.exposure$stats[7]
  names(overlap_rate_GDI_prior) <- paste0("overlap_rate_", "GDI_prior")
  PCA_GDI_prior <- res_cdcat_GDI_prior_sum$alpha.recovery$PCA
  names(PCA_GDI_prior) <- paste0(names(PCA_GDI_prior), "_GDI_prior")
  PCV_GDI_prior <- res_cdcat_GDI_prior_sum$alpha.recovery$PCV
  names(PCV_GDI_prior) <- paste0("PCV_", names(PCV_GDI_prior), "_GDI_prior")
  
  cdcat_GDI_prior_list[[cond_name]] <- list(
    cdcat   = res_cdcat_GDI_prior,
    summary = res_cdcat_GDI_prior_sum)
  
  # ## ISS: PWKL without prior
  # start_PWKL_withoutprior <- Sys.time()
  # res_cdcat_PWKL_withoutprior <- cdcat(
  #   fit = fit,
  #   dat = dat,
  #   itemSelect = "PWKL",
  #   MAXJ = MAXJ,
  #   FIXED.LENGTH = FIXED.LENGTH,
  #   startRule = "random",
  #   startK = TRUE,
  #   precision.cut = precision.cut,
  #   n.cores = 4,
  #   seed = seed
  # )
  # end_PWKL_withoutprior <- Sys.time()
  # time_PWKL_withoutprior <- end_PWKL_withoutprior - start_PWKL_withoutprior
  # 
  # res_cdcat_PWKL_withoutprior_sum <- cdcat.summary(
  #   cdcat.obj = res_cdcat_PWKL_withoutprior,
  #   alpha = alpha_true,
  #   plots  = FALSE)
  # 
  # overlap_rate_PWKL_withoutprior <- res_cdcat_PWKL_withoutprior_sum$item.exposure$stats[7]
  # names(overlap_rate_PWKL_withoutprior) <- paste0("overlap_rate_", "PWKL_withoutprior")
  # PCA_PWKL_withoutprior <- res_cdcat_PWKL_withoutprior_sum$alpha.recovery$PCA
  # names(PCA_PWKL_withoutprior) <- paste0(names(PCA_PWKL_withoutprior), "_PWKL_withoutprior")
  # PCV_PWKL_withoutprior <- res_cdcat_PWKL_withoutprior_sum$alpha.recovery$PCV
  # names(PCV_PWKL_withoutprior) <- paste0("PCV_", names(PCV_PWKL_withoutprior), "_PWKL_withoutprior")
  # 
  # cdcat_PWKL_withoutprior_list[[cond_name]] <- list(
  #   cdcat   = res_cdcat_PWKL_withoutprior,
  #   summary = res_cdcat_PWKL_withoutprior_sum)
  # 
  # ## ISS: GDI without prior
  # start_GDI_withoutprior <- Sys.time()
  # res_cdcat_GDI_withoutprior <- cdcat(
  #   fit = fit,
  #   dat = dat,
  #   itemSelect = "GDI",
  #   MAXJ = MAXJ,
  #   FIXED.LENGTH  = FIXED.LENGTH,
  #   startRule = "random",
  #   startK = TRUE,
  #   precision.cut = precision.cut,
  #   n.cores = 4,
  #   seed = seed
  # )
  # end_GDI_withoutprior <- Sys.time()
  # time_GDI_withoutprior <- end_GDI_withoutprior - start_GDI_withoutprior
  # 
  # res_cdcat_GDI_withoutprior_sum <- cdcat.summary(
  #   cdcat.obj = res_cdcat_GDI_withoutprior,
  #   alpha = alpha_true,
  #   plots = FALSE)
  # 
  # overlap_rate_GDI_withoutprior <- res_cdcat_GDI_withoutprior_sum$item.exposure$stats[7]
  # names(overlap_rate_GDI_withoutprior) <- paste0("overlap_rate_", "GDI_withoutprior")
  # PCA_GDI_withoutprior <- res_cdcat_GDI_withoutprior_sum$alpha.recovery$PCA
  # names(PCA_GDI_withoutprior) <- paste0(names(PCA_GDI_withoutprior), "_GDI_withoutprior")
  # PCV_GDI_withoutprior <- res_cdcat_GDI_withoutprior_sum$alpha.recovery$PCV
  # names(PCV_GDI_withoutprior) <- paste0("PCV_", names(PCV_GDI_withoutprior), "_GDI_withoutprior")
  # 
  # cdcat_GDI_withoutprior_list[[cond_name]] <- list(
  #   cdcat   = res_cdcat_GDI_withoutprior,
  #   summary = res_cdcat_GDI_withoutprior_sum)
  
  ## Results
  res <- data.frame(
    conditions[r, ],
    t(round(PCA_random, 2)),
    t(round(PCV_random, 2)),
    t(round(PCA_PWKL_prior, 2)),
    t(round(PCV_PWKL_prior, 2)),
    t(round(PCA_GDI_prior, 2)),
    t(round(PCV_GDI_prior, 2)),
    # t(round(PCA_PWKL_withoutprior, 2)),
    # t(round(PCV_PWKL_withoutprior, 2)),
    # t(round(PCA_GDI_withoutprior, 2)),
    # t(round(PCV_GDI_withoutprior, 2)),
    round(time_random, 2),
    round(time_PWKL_prior, 2),
    #round(time_PWKL_withoutprior, 2),
    round(time_GDI_prior, 2)
    #round(time_GDI_withoutprior, 2)
  )
  
  write.table(x = res,
    file = "cdcat_sim_results.txt",
    append = TRUE,
    quote = FALSE,
    sep = "\t",
    col.names = !file.exists("cdcat_sim_results.txt"),
    row.names = FALSE)
  
}

end <- Sys.time()
print(end - start)

# Save everything for later analysis
save(list = ls(), file = "cdcat_sim_res_obj.RData") 

sim_res <- read.table("cdcat_sim_results.txt", header = T); View(sim_res)
