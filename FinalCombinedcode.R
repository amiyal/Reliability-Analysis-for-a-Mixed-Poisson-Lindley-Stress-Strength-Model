rm(list=ls(all=TRUE))
library(VGAM)
require(maxLik)

set.seed(2025)

# ---- Fixed Parameters ----
alpha <- 1; theta <- 0.5; a1 <- 1.75; b1 <- 1.75; a2 <- 1; b2 <- 2       #1
#alpha <- 1; theta <- 1;   a1 <- 1.75; b1 <- 1.75; a2 <- 1.5; b2 <- 1.5   #2
#alpha <- 1; theta <- 2;   a1 <- 1.75; b1 <- 1.75; a2 <- 3.5; b2 <- 1.75   #3
#alpha <- 1; theta <- 5;   a1 <- 1.75; b1 <- 1.75; a2 <- 6; b2 <- 1.2      #4

#alpha <- 2; theta <- 0.5; a1 <- 3; b1 <- 1.5; a2 <- 1; b2 <- 2       #5
#alpha <- 2; theta <- 1;   a1 <- 3; b1 <- 1.5; a2 <- 1.5; b2 <- 1.5   #6
#alpha <- 2; theta <- 2;   a1 <- 3; b1 <- 1.5; a2 <- 3.5; b2 <- 1.75   #7
#alpha <- 2; theta <- 5;   a1 <- 3; b1 <- 1.5; a2 <- 6; b2 <- 1.2      #8

#alpha <- 3; theta <- 0.5; a1 <- 4.6; b1 <- 1.2; a2 <- 1; b2 <- 2       #9
#alpha <- 3; theta <- 1;   a1 <- 4.6; b1 <- 1.2; a2 <- 1.5; b2 <- 1.5   #10
#alpha <- 3; theta <- 2;   a1 <- 4.6; b1 <- 1.2; a2 <- 3.5; b2 <- 1.75   #11
#alpha <- 3; theta <- 5;   a1 <- 4.6; b1 <- 1.2; a2 <- 6; b2 <- 1.2      #12

True_R <- exp(alpha*(exp(-theta)-1)) * (1 + alpha*theta*exp(-theta)/(1+theta))

# ---- Varying Sample Sizes ----
n_vals <- c(10,20,30,50,70,100)
chain <- 1000
Nsim <- 210000
burn_in <- 10000
lim <- 500

# ---- Storage for results ----
final_results <- data.frame()

# ---- MPS function ----
fmps <- function(thet){
  alpha <- thet[1]
  theta <- thet[2]
  D1 <- NULL; D2 <- NULL
  D1[1] <- ppois(y[1], alpha);  D2[1] <- plind(z[1], theta)
  D1[m+1] <- 1 - ppois(y[m], alpha); D2[n+1] <- 1 - plind(z[n], theta)
  for (i in 2:m){
    if (y[i] == y[i-1]) {
      D1[i] <- dpois(y[i], alpha)
      next
    }
    D1[i] <- ppois(y[i], alpha) - ppois(y[i-1], alpha)
  }
  for (i in 2:n){
    if (z[i] == z[i-1]) {
      D2[i] <- dlind(z[i], theta)
      next
    }
    D2[i] <- plind(z[i], theta) - plind(z[i-1], theta)
  }
  aux <- 1/(m+1)*sum(log(D1)) + 1/(n+1)*sum(log(D2))
  return(aux)
}

# ---- Main Loop: Vary only n ----
for (n in n_vals) {
  m <- n
  R_hat_MLE <- R_hat_MPS <- R_hat_UMVUE <- R_hat_Lind  <-R_hat_MH <- rep(0, chain)
  
  for (j in 1:chain) {
    # Print simulation progress
    cat("Simulation:", j, "for n =", n, "\n")
    y <- sort(rpois(m, alpha))
    z <- sort(rlind(n, theta))
    
    ybar <- mean(y)
    zbar <- mean(z)
    
    # MLE
    alpha.hat_MLE <- ybar
    theta.hat_MLE <- (-zbar + 1 + sqrt(zbar^2 + 1 + 6*zbar)) / (2*zbar)
    R_hat_MLE[j] <- exp(alpha.hat_MLE*(exp(-theta.hat_MLE)-1)) * (1 + alpha.hat_MLE*theta.hat_MLE*exp(-theta.hat_MLE)/(1+theta.hat_MLE))
    
    # MPS
    mps <- maxBFGS(fmps, start=c(alpha, theta))$estimate
    R_hat_MPS[j] <- exp(mps[1]*(exp(-mps[2])-1)) * (1 + mps[1]*mps[2]*exp(-mps[2])/(1 + mps[2]))
    
    # UMVUE
    Ty <- sum(y)
    Tz <- sum(z)
    s <- floor(Tz)
    w <- min(Ty, s)
    d11 <- rep(0, w)
    
    d2 <- (Tz^(2*n-2)) * ((2*n-1) + Tz) / (gamma(2*n))
    for (i in 1:(n-1)) {
      d2 <- d2 + choose(n-1, i) * (Tz^(2*n-2-i)) * ((2*n-i-1) + Tz) / gamma(2*n - i)
    }
    for (k in 1:w) {
      d <- 0
      d0 <- ((Tz-k)^(2*n-2)) * ((k+1)*(2*n-1) + (Tz-k)) / gamma(2*n)
      for (i in 1:(n-1)) {
        d <- d + choose(n-1, i) * ((Tz-k)^(2*n-2-i)) * ((k+1)*(2*n - i -1) + (Tz-k)) / gamma(2*n - i)
      }
      d11[k] <- choose(Ty, k) * (1 / ((m-1)^k)) * (d0 + d)
    }
    Num <- sum(d11) + d2
    e0 <- (Tz^(2*n - 1)) / gamma(2*n)
    e <- 0
    for (i in 1:n) {
      e <- e + choose(n, i) * (Tz^(2*n - 1 - i)) / gamma(2*n - i)
    }
    Din <- e0 + e
    R_hat_UMVUE[j] <- ((1 - 1/m)^Ty) * (Num / Din)
    
    # Lindley approximation
    talpha <- ybar
    ttheta <- (-zbar + 1 + sqrt(zbar^2 + 1 + 6*zbar)) / (2*zbar)
    g <- ((1 + ttheta + talpha * ttheta * exp(-ttheta)) * exp(talpha * (exp(-ttheta) - 1))) 
    h <- 1 + ttheta
    rr <- g / h
    g1 <- exp(talpha * (exp(-ttheta) - 1)) * 
      ((exp(-ttheta) - 1) * (talpha * exp(-ttheta) * ttheta + ttheta + 1) + exp(-ttheta) * ttheta)
    h1 <- 0
    g2 <- exp(talpha * (exp(-ttheta) - 1) - 2 * ttheta) * 
      (-talpha^2 * ttheta - 2 * talpha * ttheta * exp(ttheta) + exp(2 * ttheta))
    h2 <- 1
    g11 <- (exp(ttheta) - 1) * exp(talpha * (exp(-ttheta) - 1) - 3 * ttheta) * 
      (-talpha * ttheta + exp(ttheta) * ((talpha - 3) * ttheta - 1) + exp(2 * ttheta) * (ttheta + 1))
    h11 <- 0
    g22 <- talpha * exp(talpha * (exp(-ttheta) - 1) - 3 * ttheta) * 
      (talpha^2 * ttheta + talpha * exp(ttheta) * (4 * ttheta - 1) + exp(2 * ttheta) * (2 * ttheta - 3))
    h22 <- 0
    g12 <- -exp(talpha * (exp(-ttheta) - 1) - 3 * ttheta) * 
      (talpha^2 * ttheta - (talpha - 4) * talpha * exp(ttheta) * ttheta - exp(2 * ttheta) * (2 * (talpha - 1) * ttheta + 1) + exp(3 * ttheta))
    h12 <- 0
    rr1 <- (h*g1 - g*h1) / h^2
    rr2 <- (h*g2 - g*h2) / h^2
    rr11 <- (h^2*(h*g11 - g*h11) - 2*h*h1*(h*g1 - g*h1)) / h^4
    rr22 <- (h^2*(h*g22 - g*h22) - 2*h*h2*(h*g2 - g*h2)) / h^4
    Tau11 <- talpha^2 / (m * ybar + a1 - 1)
    Tau22 <- 1 / ((2*n / (ttheta^2)) - (n / ((1 + ttheta)^2)) + ((a2 - 1) / (ttheta^2)))
    Qstar30 <- 2 * (m * ybar + a1 - 1) / (talpha^3)
    Qstar03 <- (4 * n / ttheta^3) - 2 * n / ((1 + ttheta)^3) + (2 * (a2 - 1) / (ttheta^3))
    R_hat_Lind[j] <- rr + 0.5 * (rr11*Tau11 + rr22*Tau22 + Qstar30*rr1*(Tau11^2) + Qstar03*rr2*(Tau22^2))
    
    
    
    
    
    
    ######MH Algorithm: Gibbs + MH
    alpha1 <- rgamma(Nsim, a1 + m * ybar, b1 + m)
    c_theta <- rep(0, Nsim)
    theta_cand <- zbar
    proposal_sd <- 0.15 + 5 / sqrt(n)
    accept <- 0
    log_f <- function(theta) {
      (2 * n + a2 - 1) * log(theta) - (n * zbar + b2) * theta - n * log(1 + theta)
    }
    for (k in 1:Nsim) {
      theta_prop <- abs(rnorm(1, theta_cand, proposal_sd))
      ratio1 <- log_f(theta_prop) - log_f(theta_cand)
      if (log(runif(1)) < ratio1) {
        theta_cand <- theta_prop
        accept <- accept + 1
      }
      c_theta[k] <- theta_cand
    }
    alpha_c <- alpha1[(burn_in + 1):Nsim]
    theta_c <- c_theta[(burn_in + 1):Nsim]
    # Thinning every 10th value
    thin_index <- seq(1, length(alpha_c), by = 10)
    alpha_c <- alpha_c[thin_index]
    theta_c <- theta_c[thin_index]
    
    R_c <- exp(alpha_c * (exp(-theta_c) - 1)) * (1 + alpha_c * theta_c * exp(-theta_c) / (1 + theta_c))
    R_hat_MH[j] <- mean(R_c)
  }
  
  
  
  # Summary
  
  
  results <- data.frame(
    n = n,
    MLE_Bias = mean(R_hat_MLE - True_R),
    MLE_MSE = mean((R_hat_MLE - True_R)^2),
    
    MPS_Bias = mean(R_hat_MPS - True_R),
    MPS_MSE = mean((R_hat_MPS - True_R)^2),
    
    UMVUE_Bias = mean(R_hat_UMVUE - True_R),
    UMVUE_MSE = mean((R_hat_UMVUE - True_R)^2),
    
    Lindley_Bias = mean(R_hat_Lind - True_R),
    Lindley_MSE = mean((R_hat_Lind - True_R)^2),
    
    MCMC_Bias = mean(R_hat_MH - True_R),
    MCMC_MSE = mean((R_hat_MH - True_R)^2)
  )
  
  final_results <- rbind(final_results, results)
  
}

# Save to CSV
write.csv(final_results, "C:/Users/amitn/Desktop/Stress-Strength Reliability Analysis Under a Mixture of Discrete and Continuous Model/Simulation/R_estimates1.csv", row.names = FALSE)
cat("✅ Simulation complete. ")
