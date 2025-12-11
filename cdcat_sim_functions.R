################################################################################
## CD-CAT Simulation with hierarchical attributes
## Auxiliary functions
## CAT course Fall 2025 
## Scarlett Escudero
## Version: November 2025
################################################################################

# Generator of alpha_i (attribute profile) under hierarchy
generate_alpha_hier <- function(N, K, hierarchy, seed = NULL) {
  if (!is.null(seed)) set.seed(seed)
  
  alpha <- matrix(0, nrow = N, ncol = K)
  colnames(alpha) <- paste0("A", 1:K)
  
  if (hierarchy == "none") { # independent mastery, p = .5 as a default
    p <- rep(0.5, K)
    for (k in 1:K) alpha[, k] <- rbinom(N, 1, p[k])
    
  } else if (hierarchy == "linear") {
    level <- sample(0:K, N, replace = TRUE)
    for (i in 1:N) {
      if (level[i] > 0) alpha[i, 1:level[i]] <- 1
    }
    
  } else if (hierarchy == "divergent") {   # A1 prerequisite for A2 and A3; A4–A6 independent given previous mastery
    alpha[, 1] <- rbinom(N, 1, 0.5)   # A1
    idx1 <- alpha[, 1] == 1
    alpha[idx1, 2] <- rbinom(sum(idx1), 1, 0.5)
    alpha[idx1, 3] <- rbinom(sum(idx1), 1, 0.5)
    for (k in 4:K) alpha[, k] <- rbinom(N, 1, 0.5)
    
  } else if (hierarchy == "pyramidal") { # A1 root; A2 & A3 depend on A1; A4–A6 depend on (A2 or A3)
    alpha[, 1] <- rbinom(N, 1, 0.5)
    idx1 <- alpha[, 1] == 1
    alpha[idx1, 2] <- rbinom(sum(idx1), 1, 0.5)
    alpha[idx1, 3] <- rbinom(sum(idx1), 1, 0.5)
    idx2 <- (alpha[, 2] + alpha[, 3]) > 0
    for (k in 4:K) alpha[idx2, k] <- rbinom(sum(idx2), 1, 0.5)
  }
  
  alpha
}


# Q-matrix generator for each hierarchy
generate_Q_hier <- function(J = 300,
                            hierarchy = c("none", "linear", "divergent", "pyramidal")) {
  hierarchy <- match.arg(hierarchy)
  K <- 6
  attr_names <- c("A1", "A2", "A3", "A4", "A5", "A6")
  
  Q <- matrix(0, nrow = J, ncol = K)
  colnames(Q) <- attr_names
  
  # Simple structure: guarantee coverage and variety following Tjoe & de la Torre
  base_patterns <- rbind(
    c(1,0,0,0,0,0),
    c(0,1,0,0,0,0),
    c(0,0,1,0,0,0),
    c(0,0,0,1,0,0),
    c(0,0,0,0,1,0),
    c(0,0,0,0,0,1),
    c(1,1,0,0,0,0),
    c(0,1,1,0,0,0),
    c(0,0,1,1,0,0),
    c(0,0,0,1,1,0),
    c(0,0,0,0,1,1),
    c(1,1,1,0,0,0),
    c(0,1,1,1,0,0),
    c(0,0,1,1,1,0),
    c(0,0,0,1,1,1)
  )
  
  for (j in 1:J) {
    Q[j, ] <- base_patterns[sample(1:nrow(base_patterns), 1), ]
  }
  
  Q
}

# Hierarchical prior for the cd-cat (att.prior)
make_prior_hier <- function(K, hierarchy = c("none", "linear", "divergent", "pyramidal")) {
  hierarchy <- match.arg(hierarchy)
  
  pattern <- GDINA::attributepattern(K)  # 2^K × K
  L       <- nrow(pattern)
  
  is_valid <- function(alpha_row) {
    a <- as.numeric(alpha_row)
    
    if (hierarchy == "none") {
      return(TRUE)
    }
    
    if (hierarchy == "linear") { # If A_k = 1 then all earlier attributes must be 1
      for (k in 2:length(a)) {
        if (a[k] == 1 && any(a[1:(k-1)] == 0)) return(FALSE)
      }
      return(TRUE)
    }
    
    if (hierarchy == "divergent") { # A1 prerequisite for A2 and A3
      if (a[2] == 1 && a[1] == 0) return(FALSE)
      if (a[3] == 1 && a[1] == 0) return(FALSE)
      return(TRUE)
    }
    
    if (hierarchy == "pyramidal") { # A1 root; A2 & A3 depend on A1; A4–A6 depend on (A2 or A3)
      if ((a[2] == 1 || a[3] == 1) && a[1] == 0) return(FALSE)
      if (any(a[4:6] == 1) && (a[2] + a[3] == 0)) return(FALSE)
      return(TRUE)
    }
  }
  
  valid_vec <- apply(pattern, 1, is_valid)
  prior <- rep(0, L)
  prior[valid_vec] <- 1 / sum(valid_vec)   # uniform over valid patterns
  
  prior
}

