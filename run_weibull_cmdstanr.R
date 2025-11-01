# ---- run_weibull_cmdstan.R ----
# 再現元：7_Weibull_PCprior&HalfT_PDFChange.py（構造・命名・計算手順を忠実再現）
# 乱数は一致しませんが、処理・出力仕様は一致させています。
# Python側ソース: 7_Weibull_PCprior&HalfT_PDFChange.py  :contentReference[oaicite:0]{index=0}

master_seed <- 0
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(master_seed)

library(cmdstanr)
library(posterior)
library(parallel)
library(ggplot2)
library(matrixStats)
library(numDeriv)
library(reshape2)   
# ---------- 0) 共通関数 ----------
EULER_GAMMA <- 0.5772156649015328606065

weibull_survival <- function(t, alpha, lam) {
  ifelse(t <= 0, 1.0, exp(-lam * (t^alpha)))
}

# ★ Python の quad と同等クラス：R の integrate()（適応型求積）
integral_weibull_survival <- function(alpha, lam, lower, upper) {
  if (upper <= lower) return(0)
  f <- function(x) exp(-lam * (x^alpha))
  integrate(f, lower, upper, rel.tol = 1e-8, abs.tol = 1e-10)$value
}

generate_test_data_weibull <- function(alpha_true, lambda_true, n_test) {
  u <- runif(n_test)
  (lambda_true^(-1.0/alpha_true)) * (-log(u))^(1.0/alpha_true)
}

calculate_coverage <- function(lower, upper, test_data) {
  if (is.null(test_data) || length(test_data) == 0) return(NaN)
  mean(test_data >= lower & test_data <= upper)
}

drop_tag <- function(vec, fmt = function(x) sprintf("%.2g", x)) {
  if (length(vec) == 0) return("")
  parts <- c(); run_val <- vec[1]; run_len <- 1
  for (v in c(vec[-1], NA)) {
    if (!is.na(v) && v == run_val) run_len <- run_len + 1
    else {
      if (run_len == 1) parts <- c(parts, fmt(run_val))
      else parts <- c(parts, sprintf("%sx%d", fmt(run_val), run_len))
      if (!is.na(v)) { run_val <- v; run_len <- 1 }
    }
  }
  paste(parts, collapse = "-")
}

five_num_summary <- function(x) {
  x <- x[!is.na(x)]
  if (!length(x)) return(c(NA, NA, NA, NA, NA))
  c(min(x), quantile(x, 0.25), median(x), quantile(x, 0.75), max(x))
}

# 事後サンプルから MST/RMST/WMST を算出（RMST/WMST は integrate() 使用）
metrics_from_param_samples <- function(alpha_samples, lam_samples, tau, tau1, tau2) {
  MST  <- (lam_samples^(-1/alpha_samples)) * gamma(1 + 1/alpha_samples)
  RMST <- mapply(function(a, l) integral_weibull_survival(a,l,0,tau), alpha_samples, lam_samples)
  WMST <- mapply(function(a, l) integral_weibull_survival(a,l,tau1,tau2), alpha_samples, lam_samples)
  summ <- function(v) list(mean=mean(v), median=median(v),
                           ci_low=quantile(v, .025), ci_up=quantile(v, .975))
  list(MST=MST, RMST=RMST, WMST=WMST,
       MST_sum=summ(MST), RMST_sum=summ(RMST), WMST_sum=summ(WMST))
}

# データ生成（Python と同ロジック）
generate_weibull_interval_censored_data <- function(
    n_val, alpha_true, lambda_true, K, l, p_dropout_vector, p_exact,
    full_observation = "strong_event_control"
) {
  delta <- integer(n_val)
  L <- numeric(n_val); R <- numeric(n_val)
  U <- runif(n_val)
  T_true <- (lambda_true^(-1/alpha_true)) * (-log(U))^(1/alpha_true)
  
  if (identical(full_observation, TRUE)) {
    delta[] <- 1; L <- T_true; R <- T_true
    return(list(delta=delta, L=L, R=R, T_true=T_true))
  }
  
  if (identical(full_observation, "strong_event_control")) {
    forced_exact_count <- round(n_val * p_exact)
    idx <- sample.int(n_val)
    forced <- idx[1:forced_exact_count]
    normal <- idx[(forced_exact_count+1):n_val]
    delta[forced] <- 1; L[forced] <- T_true[forced]; R[forced] <- T_true[forced]
    for (ii in normal) {
      t0 <- runif(1, 0, 1)
      sched <- t0 + (0:K)*l
      t_final <- sched[K+1]
      Ti <- T_true[ii]
      last_success <- 0.0
      event_recorded <- FALSE
      for (j in 1:K) {
        if (Ti < sched[j]) { delta[ii] <- 0; L[ii] <- last_success; R[ii] <- sched[j]; event_recorded <- TRUE; break }
        if (runif(1) < p_dropout_vector[j]) next
        last_success <- sched[j]
      }
      if (event_recorded) next
      if (Ti < t_final) { delta[ii] <- 0; L[ii] <- last_success; R[ii] <- t_final }
      else { delta[ii] <- 0; L[ii] <- t_final; R[ii] <- 1.0e20 }
    }
    return(list(delta=delta, L=L, R=R, T_true=T_true))
  }
  
  for (i in 1:n_val) {
    t0 <- runif(1, 0, 1)
    sched <- t0 + (0:K)*l
    t_final <- sched[K+1]
    if (runif(1) < p_exact) {
      if (T_true[i] <= t_final) { delta[i] <- 1; L[i] <- T_true[i]; R[i] <- T_true[i] }
      else { delta[i] <- 0; L[i] <- t_final; R[i] <- 1.0e20 }
    } else {
      Ti <- T_true[i]
      last_success <- 0.0
      event_recorded <- FALSE
      for (j in 1:K) {
        if (Ti < sched[j]) { delta[i] <- 0; L[i] <- last_success; R[i] <- sched[j]; event_recorded <- TRUE; break }
        if (runif(1) < p_dropout_vector[j]) next
        last_success <- sched[j]
      }
      if (event_recorded) next
      if (Ti < t_final) { delta[i] <- 0; L[i] <- last_success; R[i] <- t_final }
      else { delta[i] <- 0; L[i] <- t_final; R[i] <- 1.0e20 }
    }
  }
  list(delta=delta, L=L, R=R, T_true=T_true)
}

print_and_save <- function(msg, fh) { cat(msg, "\n"); writeLines(msg, fh) }

save_sample_data <- function(out_dir, run_number, delta, L_i, R_i, T_true) {
  fp <- file.path(out_dir, sprintf("sample_data_run_%d.csv", run_number))
  con <- file(fp, "w", encoding="UTF-8"); on.exit(close(con))
  writeLines("index,true_time,obs_type,obs_L,obs_R", con)
  for (i in seq_along(T_true)) {
    if (delta[i] == 1L) { obs_type <- "exact"; obs_L <- T_true[i]; obs_R <- T_true[i] }
    else { obs_type <- ifelse(R_i[i] >= 1.0e12, "right", "interval"); obs_L <- L_i[i]; obs_R <- R_i[i] }
    writeLines(sprintf("%d,%.6f,%s,%.6f,%.6f", i-1, T_true[i], obs_type, obs_L, obs_R), con)
  }
}

posterior_predictive_metrics <- function(alpha_samples, lam_samples,
                                         MST_true, RMST_true, WMST_true,
                                         tau, tau1, tau2) {
  M <- length(alpha_samples)
  U <- runif(M)
  T_post <- (lam_samples^(-1/alpha_samples)) * (-log(U))^(1/alpha_samples)
  
  sorted_t <- sort(T_post); m <- length(sorted_t)
  surv_emp <- (m - seq_len(m))/m
  ext_t <- c(0, sorted_t, tail(sorted_t,1)+1)
  ext_s <- c(1.0, surv_emp, 0.0)
  
  MST_emp <- sum( (ext_s[-1] + ext_s[-length(ext_s)])/2 * diff(ext_t) )
  
  empirical_integral <- function(tval, sval, lo, up) {
    if (up <= lo) return(0)
    idx <- which(tval >= lo & tval <= up)
    if (!length(idx)) {
      k <- which.max(tval >= lo)
      s0 <- if (k>1) sval[k-1] else 1.0
      return(s0 * (up - lo))
    }
    area <- 0; tprev <- lo; sprev <- sval[max(1, which.max(tval >= lo)-1)]
    for (k in idx) { area <- area + sprev * (tval[k] - tprev); tprev <- tval[k]; sprev <- sval[k] }
    if (tprev < up) area <- area + sprev * (up - tprev)
    area
  }
  RMST_emp <- empirical_integral(ext_t, ext_s, 0,    tau)
  WMST_emp <- empirical_integral(ext_t, ext_s, tau1, tau2)
  
  mse_vec <- c(MST=(MST_emp - MST_true)^2,
               RMST=(RMST_emp - RMST_true)^2,
               WMST=(WMST_emp - WMST_true)^2)
  
  list(mse=mse_vec, est=c(MST=MST_emp, RMST=RMST_emp, WMST=WMST_emp))
}


# ---------- MLE 関連（安定化） ----------
# safe_log_interval_prob <- function(alpha, lam, Li, Ri) {
#   if (is.infinite(Ri) || Ri >= 1e19) return(-lam * (max(Li, 0)^alpha))
#   Li <- max(Li, 0); Ri <- max(Ri, Li)
#   dL <- -lam * (Li^alpha); dR <- -lam * (Ri^alpha)
#   x  <- dR - dL
#   if (x > 0) return(-Inf)
#   dL + log1p(-exp(x))
# }
# 
# loglik_weibull_interval <- function(alpha, lam, delta, L, R) {
#   if (!is.finite(alpha) || !is.finite(lam) || alpha <= 0 || lam <= 0) return(-Inf)
#   eps <- 1e-12; ll <- 0
#   for (i in seq_along(delta)) {
#     Li <- L[i]; Ri <- R[i]
#     if (delta[i] == 1L) {
#       t <- max(Li, eps); if (!is.finite(t)) return(-Inf)
#       logf <- log(alpha) + log(lam) + (alpha - 1)*log(t) - lam * (t^alpha)
#       if (!is.finite(logf)) return(-Inf)
#       ll <- ll + logf
#     } else {
#       lg <- safe_log_interval_prob(alpha, lam, Li, Ri)
#       if (!is.finite(lg)) return(-Inf); ll <- ll + lg
#     }
#   }
#   ll
# }

# ---------- MLE 関連（非安定化） ----------
safe_log_interval_prob <- function(alpha, lam, Li, Ri) {
  # 右打切り専用処理なし／そのまま S(L)-S(R) を使う
  SL <- exp(-lam * (max(Li, 0)^alpha))
  SR <- exp(-lam * (max(Ri, 0)^alpha))
  prob <- SL - SR                      # ここが桁落ちしやすい
  if (prob <= 0 || !is.finite(prob)) return(-Inf)
  log(prob)                            # 直に log を取る（不安定）
}

loglik_weibull_interval <- function(alpha, lam, delta, L, R) {
  if (!is.finite(alpha) || !is.finite(lam) || alpha <= 0 || lam <= 0) return(-Inf)
  ll <- 0
  for (i in seq_along(delta)) {
    Li <- L[i]; Ri <- R[i]
    if (delta[i] == 1L) {
      t <- Li               # ★ クリップしない（t が 0 付近や 0 だと爆発）
      # ★ t^alpha をそのまま（exp(alpha*log t) の安定化を意図的に不使用）
      logf <- log(alpha) + log(lam) + (alpha - 1)*log(t) - lam * (t^alpha)
      if (!is.finite(logf)) return(-Inf)
      ll <- ll + logf
    } else {
      # 区間は現行安定版のまま（原因2 を単独で検証するため）
      lg <- safe_log_interval_prob(alpha, lam, Li, Ri)
      if (!is.finite(lg)) return(-Inf)
      ll <- ll + lg
    }
  }
  ll
}


negloglik_weibull_interval <- function(par, delta, L, R) {
  alpha <- par[1]; lam <- par[2]
  ll <- loglik_weibull_interval(alpha, lam, delta, L, R)
  if (!is.finite(ll)) return(1e12)
  -ll
}

mle_weibull_interval <- function(delta, L, R, init=c(1,1)) {
  opt <- optim(init, negloglik_weibull_interval,
               delta=delta, L=L, R=R,
               method="L-BFGS-B", lower=c(1e-8, 1e-8))
  list(par=opt$par, value=opt$value, convergence=opt$convergence, message=opt$message)
}


# 安定化した共分散正定化
# fisher_vcov_at_mle <- function(par_hat, delta, L, R) {
#  H <- hessian(function(p) negloglik_weibull_interval(p, delta, L, R), x=par_hat)
#  H <- (H + t(H))/2
#  eigmin <- min(eigen(H, symmetric=TRUE, only.values=TRUE)$values)
#  if (!is.finite(eigmin) || eigmin < 1e-8) H <- H + diag(2)*(abs(eigmin)+1e-6)
#  tryCatch(solve(H), error=function(e) diag(2)*1e-4)
# }

#安定化なし
fisher_vcov_at_mle <- function(par_hat, delta, L, R) {
  H <- hessian(function(p) negloglik_weibull_interval(p, delta, L, R), x=par_hat)
  solve(H)  # 対称化も下駄も付けない（失敗しやすい）
}


simulate_T_weibull <- function(alpha, lam, n) {
  u <- runif(n); (lam^(-1/alpha)) * (-log(u))^(1/alpha)
}

mle_predictive_interval_coverage <- function(par_hat, V_hat, B=2000, n_test=100,
                                             alpha_min=1e-9, lam_min=1e-9,
                                             alpha_true=NULL, lambda_true=NULL) {
  sims <- matrix(NA_real_, B, 2)
  k <- 1; attempts <- 0; max_attempts <- B*200
  while (k <= B && attempts < max_attempts) {
    draw <- try(as.numeric(MASS::mvrnorm(1, mu=par_hat, Sigma=V_hat)), silent=TRUE)
    attempts <- attempts + 1
    if (inherits(draw, "try-error")) next
    if (is.finite(draw[1]) && is.finite(draw[2]) && draw[1] > alpha_min && draw[2] > lam_min) {
      sims[k,] <- draw; k <- k + 1
    }
  }
  if (k <= B) return(list(pi=c(NA_real_, NA_real_), cover=NA_real_, pred_mean=NA_real_, pred_mse=NA_real_))
  al <- sims[,1]; la <- sims[,2]; u <- runif(B)
  T_star <- (la^(-1/al)) * (-log(u))^(1/al)
  T_star <- T_star[is.finite(T_star)]
  if (!length(T_star)) return(list(pi=c(NA_real_, NA_real_), cover=NA_real_, pred_mean=NA_real_, pred_mse=NA_real_))
  rng <- range(T_star, na.rm=TRUE)
  if (!all(is.finite(rng))) pi <- c(NA_real_, NA_real_)
  else if (rng[1] == rng[2]) pi <- c(rng[1], rng[2])
  else pi <- as.numeric(quantile(T_star, c(.025,.975), na.rm=TRUE))
  if (!is.null(alpha_true) && !is.null(lambda_true)) {
    T_test <- generate_test_data_weibull(alpha_true, lambda_true, n_test)
    cover <- calculate_coverage(pi[1], pi[2], T_test)
    pred_mean <- mean(T_star, na.rm=TRUE)
    pred_mse  <- mean((pred_mean - T_test)^2, na.rm=TRUE)
  } else { cover <- NA_real_; pred_mean <- mean(T_star, na.rm=TRUE); pred_mse <- NA_real_ }
  list(pi=pi, cover=cover, pred_mean=pred_mean, pred_mse=pred_mse)
}

count_finite <- function(x) sum(is.finite(x))

# ---------- 1) 設定 ----------
base_dir <- "C:\\Users\\0ne09\\OneDrive\\デスクトップ\\研究\\Rプログラム\\2025.10.14\\Results_PC_theta=5.0&HalfT_1e-15_seed0_PDFch"
param_list <- list(
  list(alpha_true=1.1962143884028782, lambda_true=0.025842332872468617, tau=24, tau1=0.5754, tau2=24)
)
n_values <- c(20)
K_values <- c(18)
l_values <- c(2.0)
p_exact_values <- c(0.5)
p_dropout_candidates <- list(c(0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.2))
runs <- 100L

`%||%` <- function(a,b) if (!is.null(a)) a else b
stan_file <- file.path(dirname(sys.frame(1)$ofile %||% "."), "weibull_interval_jeffreys.stan")
mod <- cmdstan_model(stan_file)

n_cores <- min(detectCores(), 14L)

# ---------- 2) 実行 ----------
for (pp in param_list) {
  for (n_val in n_values) for (K in K_values) for (l in l_values) for (p_ex in p_exact_values) for (p_drop in p_dropout_candidates) {
    
    MST_true  <- (pp$lambda_true^(-1/pp$alpha_true)) * gamma(1 + 1/pp$alpha_true)
    RMST_true <- integral_weibull_survival(pp$alpha_true, pp$lambda_true, 0, pp$tau)
    WMST_true <- integral_weibull_survival(pp$alpha_true, pp$lambda_true, pp$tau1, pp$tau2)
    
    drop_short <- drop_tag(p_drop)
    alpha_str <- sprintf("Weibull_alpha=%s", pp$alpha_true)
    n_str <- sprintf("n=%d", n_val)
    sub_str <- sprintf("K=%d_l=%s_pExact=%.2f_drop=%s", K, l, p_ex, paste0(drop_short, collapse="-"))
    out_dir <- file.path(base_dir, alpha_str, n_str, sub_str)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    
    # --- 予測区間の幅（Bayes / MLE） ---
    bayes_pi_width_list <- c()
    mle_pi_width_list   <- c()
    
    # --- 収集変数 ---
    mse_mst_list <- c(); mse_rmst_list <- c(); mse_wmst_list <- c()
    mse_mst_dist_list <- c(); mse_rmst_dist_list <- c(); mse_wmst_dist_list <- c()
    mse_mst_dist_med_list <- c(); mse_rmst_dist_med_list <- c(); mse_wmst_dist_med_list <- c()
    alpha_mean_vals <- c(); alpha_med_vals <- c()
    lambda_mean_vals <- c(); lambda_med_vals <- c()
    n_test_data_for_coverage <- 100L
    bayes_coverage_list <- c()
    bayes_pred_mean_list <- c(); bayes_pred_mse_list <- c()
    
    # MLE
    mse_mst_mle_list <- c(); mse_rmst_mle_list <- c(); mse_wmst_mle_list <- c()
    mse_alpha_mle_list <- c(); mse_lambda_mle_list <- c()
    mle_coverage_list <- c(); mle_pred_mean_list <- c(); mle_pred_mse_list <- c()
    
    # ★ 追加：Bayes パラメータの二乗誤差（posterior mean / median）
    mse_alpha_bayes_mean_list   <- c()
    mse_alpha_bayes_median_list <- c()
    mse_lambda_bayes_mean_list   <- c()
    mse_lambda_bayes_median_list <- c()
    
    mst_pp_est_list  <- c(); rmst_pp_est_list <- c(); wmst_pp_est_list <- c()
    mst_mle_est_list <- c(); rmst_mle_est_list<- c(); wmst_mle_est_list<- c()
    
    for (run_number in seq_len(runs)) {
      run_seed <- master_seed + run_number
      set.seed(run_seed)
      dd <- generate_weibull_interval_censored_data(
        n_val, pp$alpha_true, pp$lambda_true, K, l, p_drop, p_ex,
        full_observation = "None"
      )
      delta <- dd$delta; L_i <- dd$L; R_i <- dd$R; T_true <- dd$T_true
      save_sample_data(out_dir, run_number, delta, L_i, R_i, T_true)
      T_test <- generate_test_data_weibull(pp$alpha_true, pp$lambda_true, n_test_data_for_coverage)
      
      # ===== (A) MLE =====
      mle <- mle_weibull_interval(delta, L_i, R_i, init=c(1,1))
      alpha_mle <- mle$par[1]; lambda_mle <- mle$par[2]
      if (mle$convergence==0 && is.finite(alpha_mle) && is.finite(lambda_mle) && alpha_mle>0 && lambda_mle>0) {
        MST_mle  <- (lambda_mle^(-1/alpha_mle)) * gamma(1 + 1/alpha_mle)
        RMST_mle <- integral_weibull_survival(alpha_mle, lambda_mle, 0, pp$tau)
        WMST_mle <- integral_weibull_survival(alpha_mle, lambda_mle, pp$tau1, pp$tau2)
        mse_mst_mle_list  <- c(mse_mst_mle_list,  (MST_mle - MST_true)^2)
        mse_rmst_mle_list <- c(mse_rmst_mle_list, (RMST_mle - RMST_true)^2)
        mse_wmst_mle_list <- c(mse_wmst_mle_list, (WMST_mle - WMST_true)^2)
        mse_alpha_mle_list  <- c(mse_alpha_mle_list,  (alpha_mle  - pp$alpha_true)^2)
        mse_lambda_mle_list <- c(mse_lambda_mle_list, (lambda_mle - pp$lambda_true)^2)
        mst_mle_est_list  <- c(mst_mle_est_list,  MST_mle)
        rmst_mle_est_list <- c(rmst_mle_est_list, RMST_mle)
        wmst_mle_est_list <- c(wmst_mle_est_list, WMST_mle)
        
        V_hat <- try(fisher_vcov_at_mle(c(alpha_mle, lambda_mle), delta, L_i, R_i), silent=TRUE)
        if (inherits(V_hat,"try-error")) {
          mle_cov <- list(pi=c(NA_real_, NA_real_), cover=NA_real_, pred_mean=NA_real_, pred_mse=NA_real_)
        } else {
          mle_cov <- mle_predictive_interval_coverage(
            par_hat=c(alpha_mle, lambda_mle), V_hat=V_hat, B=2000, n_test=n_test_data_for_coverage,
            alpha_true=pp$alpha_true, lambda_true=pp$lambda_true
          )
        }
        mle_coverage_list <- c(mle_coverage_list, mle_cov$cover)
        mle_pred_mean_list <- c(mle_pred_mean_list, mle_cov$pred_mean)
        mle_pred_mse_list  <- c(mle_pred_mse_list,  mle_cov$pred_mse)
        mle_pi_lower <- mle_cov$pi[1]; mle_pi_upper <- mle_cov$pi[2]
      } else {
        mse_mst_mle_list  <- c(mse_mst_mle_list,  NA_real_)
        mse_rmst_mle_list <- c(mse_rmst_mle_list, NA_real_)
        mse_wmst_mle_list <- c(mse_wmst_mle_list, NA_real_)
        mse_alpha_mle_list  <- c(mse_alpha_mle_list,  NA_real_)
        mse_lambda_mle_list <- c(mse_lambda_mle_list, NA_real_)
        mle_coverage_list <- c(mle_coverage_list, NA_real_)
        mle_pred_mean_list <- c(mle_pred_mean_list, NA_real_)
        mle_pred_mse_list  <- c(mle_pred_mse_list,  NA_real_)
        mle_pi_lower <- NA_real_; mle_pi_upper <- NA_real_
        mst_mle_est_list  <- c(mst_mle_est_list,  NA_real_)
        rmst_mle_est_list <- c(rmst_mle_est_list, NA_real_)
        wmst_mle_est_list <- c(wmst_mle_est_list, NA_real_)
      }
      
      # ===== (B) Bayes =====
      # ★ Stan へ渡すデータから integ_steps を削除（Stan 側でも受け取らない）
      stan_data <- list(
        N = n_val, delta = as.integer(delta), L = as.vector(L_i), R = as.vector(R_i),
        tau = pp$tau, tau1 = pp$tau1, tau2 = pp$tau2,
        theta_alpha = 5.0
      )
      init_fun <- function() list(alpha = 1.5, lambda_r = 0.03)
      fit <- mod$sample(
        data = stan_data,
        chains = 4, parallel_chains = min(4, n_cores),
        iter_warmup = 1000, iter_sampling = 4000, thin = 2,  # ★ 4,000 with thinning=2 → 2,000/chain
        refresh = 0, adapt_delta = 0.99, max_treedepth = 12,
        seed = run_seed, init = init_fun,
        save_cmdstan_config = TRUE
      )
      dr <- as_draws_df(fit$draws())
      alpha_s <- dr$alpha; lambda_s <- dr$lambda_r
      
      # 事後サンプルからの指標（RMST/WMST は integrate() で適応積分）
      mm <- metrics_from_param_samples(alpha_s, lambda_s, pp$tau, pp$tau1, pp$tau2)
      MST_sum <- mm$MST_sum; RMST_sum <- mm$RMST_sum; WMST_sum <- mm$WMST_sum
      
      mse_mst_dist_list  <- c(mse_mst_dist_list,  (MST_sum$mean  - MST_true)^2)
      mse_rmst_dist_list <- c(mse_rmst_dist_list, (RMST_sum$mean - RMST_true)^2)
      mse_wmst_dist_list <- c(mse_wmst_dist_list, (WMST_sum$mean - WMST_true)^2)
      
      mse_mst_dist_med_list  <- c(mse_mst_dist_med_list,  (MST_sum$median  - MST_true)^2)
      mse_rmst_dist_med_list <- c(mse_rmst_dist_med_list, (RMST_sum$median - RMST_true)^2)
      mse_wmst_dist_med_list <- c(mse_wmst_dist_med_list, (WMST_sum$median - WMST_true)^2)
      
      # 予測区間カバレッジ
      U_pred <- runif(length(alpha_s))
      T_post_pred <- (lambda_s^(-1/alpha_s)) * (-log(U_pred))^(1/alpha_s)
      if (min(T_post_pred) != max(T_post_pred)) {
        bayes_pi_lower <- quantile(T_post_pred, .025); bayes_pi_upper <- quantile(T_post_pred, .975)
      } else { bayes_pi_lower <- T_post_pred[1]; bayes_pi_upper <- T_post_pred[1] }
      bayes_cov <- calculate_coverage(bayes_pi_lower, bayes_pi_upper, T_test)
      bayes_coverage_list <- c(bayes_coverage_list, bayes_cov)
      
      # Posterior predictive MSE（経験生存で）
      res    <- posterior_predictive_metrics(alpha_s, lambda_s,
                                             MST_true, RMST_true, WMST_true,
                                             pp$tau, pp$tau1, pp$tau2)
      pp_mse <- res$mse
      
      mse_mst_list  <- c(mse_mst_list,  pp_mse["MST"])
      mse_rmst_list <- c(mse_rmst_list, pp_mse["RMST"])
      mse_wmst_list <- c(mse_wmst_list, pp_mse["WMST"])
      
      mst_pp_est_list  <- c(mst_pp_est_list,  res$est["MST"])
      rmst_pp_est_list <- c(rmst_pp_est_list, res$est["RMST"])
      wmst_pp_est_list <- c(wmst_pp_est_list, res$est["WMST"])
      
      # 事後の alpha/lambda の mean/median と、その二乗誤差を保存（箱ひげ用）
      a_mean <- mean(alpha_s); a_med <- median(alpha_s)
      l_mean <- mean(lambda_s); l_med <- median(lambda_s)
      alpha_mean_vals  <- c(alpha_mean_vals,  a_mean)
      alpha_med_vals   <- c(alpha_med_vals,   a_med)
      lambda_mean_vals <- c(lambda_mean_vals, l_mean)
      lambda_med_vals  <- c(lambda_med_vals,  l_med)
      mse_alpha_bayes_mean_list   <- c(mse_alpha_bayes_mean_list,   (a_mean - pp$alpha_true)^2)
      mse_alpha_bayes_median_list <- c(mse_alpha_bayes_median_list, (a_med  - pp$alpha_true)^2)
      mse_lambda_bayes_mean_list   <- c(mse_lambda_bayes_mean_list,   (l_mean - pp$lambda_true)^2)
      mse_lambda_bayes_median_list <- c(mse_lambda_bayes_median_list, (l_med  - pp$lambda_true)^2)
      
      # ===== 予測区間の「幅」を計算・保存 =====
      bayes_pi_width <- if (is.finite(bayes_pi_lower) && is.finite(bayes_pi_upper)) (bayes_pi_upper - bayes_pi_lower) else NA_real_
      mle_pi_width   <- if (is.finite(mle_pi_lower)   && is.finite(mle_pi_upper))   (mle_pi_upper   - mle_pi_lower)   else NA_real_
      bayes_pi_width_list <- c(bayes_pi_width_list, bayes_pi_width)
      mle_pi_width_list   <- c(mle_pi_width_list,   mle_pi_width)
      
      # per-run 出力（既存どおり。省略せずに残す）
      run_file <- file.path(out_dir, sprintf("results_run_%d.txt", run_number))
      fh <- file(run_file, "w", encoding="UTF-8")
      tryCatch({
        header <- sprintf(
          "Run %d/%d\nWeibull: alpha_true=%s, lambda_true=%s\nn=%d, K=%d, l=%s, p_exact=%s, p_drop=%s\ntau=%s, tau1=%s, tau2=%s\n",
          run_number, runs, pp$alpha_true, pp$lambda_true, n_val, K, l, p_ex,
          paste(p_drop, collapse=","), pp$tau, pp$tau1, pp$tau2
        )
        print_and_save(header, fh)
        num_exact <- sum(delta == 1L)
        num_right <- sum(delta == 0L & R_i >= 1e12)
        num_interval <- sum(delta == 0L & R_i < 1e12)
        print_and_save("=== Data Generation Summary ===", fh)
        print_and_save(sprintf("Number of exact events    : %d", num_exact), fh)
        print_and_save(sprintf("Number of right-censored : %d", num_right), fh)
        print_and_save(sprintf("Number of interval-cens. : %d", num_interval), fh)
        
        print_and_save("\n=== MLE-based MSE ===", fh)
        if (is.finite(tail(mse_mst_mle_list,1))) {
          print_and_save(sprintf("MSE(MST) : %.6f", tail(mse_mst_mle_list,1)), fh)
          print_and_save(sprintf("MSE(RMST): %.6f", tail(mse_rmst_mle_list,1)), fh)
          print_and_save(sprintf("MSE(WMST): %.6f", tail(mse_wmst_mle_list,1)), fh)
        } else print_and_save("MLE did not converge -> NaN", fh)
        print_and_save("\nMLE Parameter Estimates:", fh)
        print_and_save(sprintf(" alpha_mle=%.6f, lambda_mle=%.6f", alpha_mle, lambda_mle), fh)
        
        print_and_save("\n======= [Prior: (PC/halft)] Posterior MST, RMST, WMST distribution ========", fh)
        print_and_save(sprintf("MST  : mean=%.6f, median=%.6f, 95%%CI=(%.6f,%.6f)",
                               MST_sum$mean, MST_sum$median, MST_sum$ci_low, MST_sum$ci_up), fh)
        print_and_save(sprintf("RMST : mean=%.6f, median=%.6f, 95%%CI=(%.6f,%.6f)",
                               RMST_sum$mean, RMST_sum$median, RMST_sum$ci_low, RMST_sum$ci_up), fh)
        print_and_save(sprintf("WMST : mean=%.6f, median=%.6f, 95%%CI=(%.6f,%.6f)",
                               WMST_sum$mean, WMST_sum$median, WMST_sum$ci_low, WMST_sum$ci_up), fh)
        
        print_and_save("\n=== [Prior: (PC/halft)] Posterior Predictive MSE ===", fh)
        print_and_save(sprintf("MSE(MST) : %.6f", tail(mse_mst_list,1)), fh)
        print_and_save(sprintf("MSE(RMST): %.6f", tail(mse_rmst_list,1)), fh)
        print_and_save(sprintf("MSE(WMST): %.6f", tail(mse_wmst_list,1)), fh)
        
        print_and_save("\n=== Prediction Interval (95%) and Coverage ===", fh)
        print_and_save(sprintf("Test data size: %d", n_test_data_for_coverage), fh)
        print_and_save(sprintf("Bayes Posterior Predictive Interval: [%.6f, %.6f]", bayes_pi_lower, bayes_pi_upper), fh)
        print_and_save(sprintf("Bayes Posterior Predictive Coverage : %.6f", bayes_cov), fh)
        print_and_save(sprintf("MLE Predictive Interval            : [%.6f, %.6f]", mle_pi_lower, mle_pi_upper), fh)
        print_and_save(sprintf("MLE  Predictive Coverage           : %.6f", tail(mle_coverage_list,1)), fh)
        
        print_and_save("\n=== Bayes Posterior Predictive Mean and MSE ===", fh)
        bayes_pred_mean <- mean(T_post_pred); bayes_pred_mse <- mean((bayes_pred_mean - T_test)^2)
        bayes_pred_mean_list <- c(bayes_pred_mean_list, bayes_pred_mean)
        bayes_pred_mse_list  <- c(bayes_pred_mse_list,  bayes_pred_mse)
        print_and_save(sprintf("Posterior Predictive Mean : %.6f", bayes_pred_mean), fh)
        print_and_save(sprintf("Predictive MSE vs Test Data: %.6f", bayes_pred_mse), fh)
        
        print_and_save("\n=== MLE Predictive Mean and MSE ===", fh)
        print_and_save(sprintf("MLE Predictive Mean         : %.6f", tail(mle_pred_mean_list,1)), fh)
        print_and_save(sprintf("Predictive MSE vs Test Data : %.6f", tail(mle_pred_mse_list,1)), fh)
        
        print_and_save("\n=== Prediction Interval Width (Bayes / MLE) ===", fh)
        print_and_save(sprintf("Bayes 95%% PI width : %.6f", bayes_pi_width), fh)
        print_and_save(sprintf("MLE   95%% PI width : %.6f", mle_pi_width), fh)
        
        # === 各runのベイズ・パラメータ要約（既に出力していますが見出しを明確化） ===
        print_and_save("\n=== Bayes Parameter Estimates (posterior) ===", fh)
        print_and_save(sprintf(" alpha_mean=%.6f, alpha_median=%.6f", a_mean, a_med), fh)
        print_and_save(sprintf(" lambda_mean=%.6f, lambda_median=%.6f", l_mean, l_med), fh)
        
        # ===== 図出力：パラメータ分布 & 生存関数（事後予測 vs MLE） =====
        fig_dir <- file.path(out_dir, sprintf("figures_run_%d", run_number))
        dir.create(fig_dir, showWarnings = FALSE)
        
        # (1) 事後サンプルの分布：alpha
        png(file.path(fig_dir, "alpha_posterior_density.png"), width=700, height=450)
        df_a <- data.frame(alpha = alpha_s)
        p1 <- ggplot(df_a, aes(x = alpha)) +
          geom_histogram(aes(y = after_stat(density)), bins = 60, alpha = 0.4) +
          geom_density(linewidth = 0.8) +
          geom_vline(xintercept = a_mean, linetype = 2) +
          labs(title = sprintf("Posterior of alpha (run %d)", run_number),
               x = "alpha", y = "density")
        print(p1)
        dev.off()
        
        # (2) 事後サンプルの分布：lambda
        png(file.path(fig_dir, "lambda_posterior_density.png"), width=700, height=450)
        df_l <- data.frame(lambda = lambda_s)
        p2 <- ggplot(df_l, aes(x = lambda)) +
          geom_histogram(aes(y = after_stat(density)), bins = 60, alpha = 0.4) +
          geom_density(linewidth = 0.8) +
          geom_vline(xintercept = l_mean, linetype = 2) +
          labs(title = sprintf("Posterior of lambda (run %d)", run_number),
               x = "lambda", y = "density")
        print(p2)
        dev.off()
        
        # (3) 生存関数：事後予測（混合の平均） vs MLE
        #    S_mix(t) = mean( exp( -lambda_s * t^alpha_s ) )
        #    S_mle(t) = exp( -lambda_mle * t^alpha_mle )
        t_max <- max(c(R_i[R_i < 1e12], pp$tau2, pp$tau, quantile(T_true, 0.99)), na.rm=TRUE)
        t_max <- ifelse(is.finite(t_max) && t_max > 0, t_max,  quantile(T_true, 0.99))
        t_seq <- seq(0, t_max, length.out=400)
        
        S_mix <- sapply(t_seq, function(tt) mean(exp(-lambda_s * (tt^alpha_s))))
        df_S  <- data.frame(t=t_seq, Posterior=S_mix)
        
        if (is.finite(alpha_mle) && is.finite(lambda_mle) && alpha_mle>0 && lambda_mle>0) {
          df_S$MLE <- exp(-lambda_mle * (t_seq^alpha_mle))
        }
        
        df_long <- reshape2::melt(df_S, id.vars="t", variable.name="curve", value.name="S")
        
        png(file.path(fig_dir, "survival_curves_posterior_vs_mle.png"), width=750, height=480)
        p3 <- ggplot(df_long, aes(x=t, y=S, color=curve)) +
          geom_line(linewidth=1) +
          coord_cartesian(ylim=c(0,1)) +
          labs(title=sprintf("Survival (run %d): posterior predictive mean vs MLE", run_number),
               x="time", y="S(t)") +
          theme(legend.title=element_blank())
        print(p3)
        dev.off()
        
        
      }, finally = { try(close(fh), silent = TRUE) })
    } # runs
    
    # 箱ひげ図（既存：事後推定の分布）
    # 画像保存ディレクトリ
    bp_dir <- file.path(out_dir, "boxplots")
    dir.create(bp_dir, showWarnings = FALSE)
    
    # 共通: 真値の水平線
    hline_mst  <- MST_true
    hline_rmst <- RMST_true
    hline_wmst <- WMST_true
    
    library(ggplot2)
    
    # ---- MST ----
    df_MST <- data.frame(
      method = factor(c(rep("Bayes-PP", length(mst_pp_est_list)),
                        rep("MLE",      length(mst_mle_est_list))),
                      levels=c("Bayes-PP","MLE")),
      value  = c(mst_pp_est_list, mst_mle_est_list)
    )
    p_mst <- ggplot(df_MST, aes(x=method, y=value)) +
      geom_boxplot(outlier.shape=21, width=0.6) +
      geom_hline(yintercept=hline_mst, linetype=2) +
      labs(title="MST estimates: Posterior Predictive vs MLE",
           x=NULL, y="MST")
    ggsave(file.path(bp_dir, "MST_boxplot_pp_vs_mle.png"),
           plot=p_mst, width=7, height=4.5, dpi=150)
    
    # ---- RMST ----
    df_RMST <- data.frame(
      method = factor(c(rep("Bayes-PP", length(rmst_pp_est_list)),
                        rep("MLE",      length(rmst_mle_est_list))),
                      levels=c("Bayes-PP","MLE")),
      value  = c(rmst_pp_est_list, rmst_mle_est_list)
    )
    p_rmst <- ggplot(df_RMST, aes(x=method, y=value)) +
      geom_boxplot(outlier.shape=21, width=0.6) +
      geom_hline(yintercept=hline_rmst, linetype=2) +
      labs(title=sprintf("RMST (tau=%.3g): Posterior Predictive vs MLE", pp$tau),
           x=NULL, y="RMST")
    ggsave(file.path(bp_dir, "RMST_boxplot_pp_vs_mle.png"),
           plot=p_rmst, width=7, height=4.5, dpi=150)
    
    # ---- WMST ----
    df_WMST <- data.frame(
      method = factor(c(rep("Bayes-PP", length(wmst_pp_est_list)),
                        rep("MLE",      length(wmst_mle_est_list))),
                      levels=c("Bayes-PP","MLE")),
      value  = c(wmst_pp_est_list, wmst_mle_est_list)
    )
    p_wmst <- ggplot(df_WMST, aes(x=method, y=value)) +
      geom_boxplot(outlier.shape=21, width=0.6) +
      geom_hline(yintercept=hline_wmst, linetype=2) +
      labs(title=sprintf("WMST (%.3g–%.3g): Posterior Predictive vs MLE", pp$tau1, pp$tau2),
           x=NULL, y="WMST")
    ggsave(file.path(bp_dir, "WMST_boxplot_pp_vs_mle.png"),
           plot=p_wmst, width=7, height=4.5, dpi=150)
    
    png(file.path(bp_dir, "alpha_post_est.png"), width=600, height=400)
    boxplot(list(`J-mean`=alpha_mean_vals, `J-med`=alpha_med_vals),
            ylab="estimate", main="alpha posterior estimates")
    abline(h=pp$alpha_true, lty=2); dev.off()
    
    png(file.path(bp_dir, "lambda_post_est.png"), width=600, height=400)
    boxplot(list(`J-mean`=lambda_mean_vals, `J-med`=lambda_med_vals),
            ylab="estimate", main="lambda posterior estimates")
    abline(h=pp$lambda_true, lty=2); dev.off()
    
    # ★ 追加：パラメータ二乗誤差の箱ひげ図（MLE vs Bayes mean/median）
    png(file.path(bp_dir, "alpha_sqerr.png"), width=600, height=400)
    boxplot(list(`MLE`=mse_alpha_mle_list,
                 `J-mean`=mse_alpha_bayes_mean_list,
                 `J-med`=mse_alpha_bayes_median_list),
            ylab="squared-error(alpha)", main="alpha squared-error")
    dev.off()
    
    png(file.path(bp_dir, "lambda_sqerr.png"), width=600, height=400)
    boxplot(list(`MLE`=mse_lambda_mle_list,
                 `J-mean`=mse_lambda_bayes_mean_list,
                 `J-med`=mse_lambda_bayes_median_list),
            ylab="squared-error(lambda)", main="lambda squared-error")
    dev.off()
    
    # ---- 集計（既存） ----
    mst_5num_dist      <- five_num_summary(mse_mst_dist_list)
    rmst_5num_dist     <- five_num_summary(mse_rmst_dist_list)
    wmst_5num_dist     <- five_num_summary(mse_wmst_dist_list)
    mst_5num_dist_med  <- five_num_summary(mse_mst_dist_med_list)
    rmst_5num_dist_med <- five_num_summary(mse_rmst_dist_med_list)
    wmst_5num_dist_med <- five_num_summary(mse_wmst_dist_med_list)
    
    avg_mst <- mean(mse_mst_list, na.rm=TRUE)
    avg_rmst <- mean(mse_rmst_list, na.rm=TRUE)
    avg_wmst <- mean(mse_wmst_list, na.rm=TRUE)
    
    avg_mst_dist <- mean(mse_mst_dist_list, na.rm=TRUE)
    avg_rmst_dist <- mean(mse_rmst_dist_list, na.rm=TRUE)
    avg_wmst_dist <- mean(mse_wmst_dist_list, na.rm=TRUE)
    
    avg_mst_dist_med <- mean(mse_mst_dist_med_list, na.rm=TRUE)
    avg_rmst_dist_med <- mean(mse_rmst_dist_med_list, na.rm=TRUE)
    avg_wmst_dist_med <- mean(mse_wmst_dist_med_list, na.rm=TRUE)
    
    mst_mle_5num <- five_num_summary(mse_mst_mle_list)
    rmst_mle_5num <- five_num_summary(mse_rmst_mle_list)
    wmst_mle_5num <- five_num_summary(mse_wmst_mle_list)
    avg_mst_mle <- mean(mse_mst_mle_list, na.rm=TRUE)
    avg_rmst_mle <- mean(mse_rmst_mle_list, na.rm=TRUE)
    avg_wmst_mle <- mean(mse_wmst_mle_list, na.rm=TRUE)
    
    avg_alpha_mse_mle  <- mean(mse_alpha_mle_list,  na.rm=TRUE)
    avg_lambda_mse_mle <- mean(mse_lambda_mle_list, na.rm=TRUE)
    
    avg_bayes_cov <- mean(bayes_coverage_list, na.rm=TRUE)
    avg_mle_cov   <- mean(mle_coverage_list,   na.rm=TRUE)
    
    # 共通集合（前回の修正を維持）
    N_total <- runs
    bayes_ok_mst  <- is.finite(mse_mst_list)
    bayes_ok_rmst <- is.finite(mse_rmst_list)
    bayes_ok_wmst <- is.finite(mse_wmst_list)
    mle_ok_mst    <- is.finite(mse_mst_mle_list)
    mle_ok_rmst   <- is.finite(mse_rmst_mle_list)
    mle_ok_wmst   <- is.finite(mse_wmst_mle_list)
    
    n_bayes_mst  <- sum(bayes_ok_mst);  n_bayes_rmst <- sum(bayes_ok_rmst); n_bayes_wmst <- sum(bayes_ok_wmst)
    n_mle_mst    <- sum(mle_ok_mst);    n_mle_rmst   <- sum(mle_ok_rmst);   n_mle_wmst   <- sum(mle_ok_wmst)
    n_bayes_cov <- sum(is.finite(bayes_coverage_list)); n_mle_cov <- sum(is.finite(mle_coverage_list))
    
    mask_mst_mle_valid  <- mle_ok_mst  & bayes_ok_mst
    mask_rmst_mle_valid <- mle_ok_rmst & bayes_ok_rmst
    mask_wmst_mle_valid <- mle_ok_wmst & bayes_ok_wmst
    n_bayes_mst_on_mle_valid  <- sum(mask_mst_mle_valid)
    n_bayes_rmst_on_mle_valid <- sum(mask_rmst_mle_valid)
    n_bayes_wmst_on_mle_valid <- sum(mask_wmst_mle_valid)
    avg_bayes_mst_on_mle_valid  <- if (n_bayes_mst_on_mle_valid  > 0) mean(mse_mst_list [mask_mst_mle_valid ],  na.rm=TRUE) else NA_real_
    avg_bayes_rmst_on_mle_valid <- if (n_bayes_rmst_on_mle_valid > 0) mean(mse_rmst_list[mask_rmst_mle_valid],  na.rm=TRUE) else NA_real_
    avg_bayes_wmst_on_mle_valid <- if (n_bayes_wmst_on_mle_valid > 0) mean(mse_wmst_list[mask_wmst_mle_valid],  na.rm=TRUE) else NA_real_
    
    mask_mst_bayes_valid  <- bayes_ok_mst  & mle_ok_mst
    mask_rmst_bayes_valid <- bayes_ok_rmst & mle_ok_rmst
    mask_wmst_bayes_valid <- bayes_ok_wmst & mle_ok_wmst
    n_mle_mst_on_bayes_valid  <- sum(mask_mst_bayes_valid)
    n_mle_rmst_on_bayes_valid <- sum(mask_rmst_bayes_valid)
    n_mle_wmst_on_bayes_valid <- sum(mask_wmst_bayes_valid)
    avg_mle_mst_on_bayes_valid  <- if (n_mle_mst_on_bayes_valid  > 0) mean(mse_mst_mle_list [mask_mst_bayes_valid ],  na.rm=TRUE) else NA_real_
    avg_mle_rmst_on_bayes_valid <- if (n_mle_rmst_on_bayes_valid > 0) mean(mse_rmst_mle_list[mask_rmst_bayes_valid],  na.rm=TRUE) else NA_real_
    avg_mle_wmst_on_bayes_valid <- if (n_mle_wmst_on_bayes_valid > 0) mean(mse_wmst_mle_list[mask_wmst_bayes_valid],  na.rm=TRUE) else NA_real_
    # --- 予測区間幅の平均・中央値 ---
    avg_bayes_pi_width   <- mean(bayes_pi_width_list, na.rm=TRUE)
    median_bayes_pi_width<- median(bayes_pi_width_list, na.rm=TRUE)
    avg_mle_pi_width     <- mean(mle_pi_width_list,   na.rm=TRUE)
    median_mle_pi_width  <- median(mle_pi_width_list, na.rm=TRUE)
    
    # --- ベイズ・パラメータ要約（各runの平均・中央値の、さらに run 平均） ---
    overall_alpha_mean_of_means   <- mean(alpha_mean_vals,   na.rm=TRUE)
    overall_alpha_mean_of_medians <- mean(alpha_med_vals,    na.rm=TRUE)
    overall_lambda_mean_of_means  <- mean(lambda_mean_vals,  na.rm=TRUE)
    overall_lambda_mean_of_medians<- mean(lambda_med_vals,   na.rm=TRUE)
    
    five_num <- function(x) {
      x <- x[is.finite(x)]
      if (!length(x)) return(rep(NA_real_,5))
      c(min(x), quantile(x, 0.25), median(x), quantile(x, 0.75), max(x))
    }
    
    # ベイズ（事後予測）・MLE の要約
    mst_pp_5   <- five_num(mst_pp_est_list)
    rmst_pp_5  <- five_num(rmst_pp_est_list)
    wmst_pp_5  <- five_num(wmst_pp_est_list)
    
    mst_mle_5  <- five_num(mst_mle_est_list)
    rmst_mle_5 <- five_num(rmst_mle_est_list)
    wmst_mle_5 <- five_num(wmst_mle_est_list)
    
    # バイアス（平均と中央値）
    bias <- function(x, true) {
      c(mean=mean(x, na.rm=TRUE)-true, median=median(x, na.rm=TRUE)-true)
    }
    bias_mst_pp   <- bias(mst_pp_est_list,  MST_true)
    bias_rmst_pp  <- bias(rmst_pp_est_list, RMST_true)
    bias_wmst_pp  <- bias(wmst_pp_est_list, WMST_true)
    
    bias_mst_mle  <- bias(mst_mle_est_list,  MST_true)
    bias_rmst_mle <- bias(rmst_mle_est_list, RMST_true)
    bias_wmst_mle <- bias(wmst_mle_est_list, WMST_true)
    
    final_file <- file.path(out_dir, "final_average_MSE.txt")
    ff <- file(final_file, "w", encoding="UTF-8")
    tryCatch({
      lines <- c(
        sprintf("=== Average of MSE over %d runs ===", N_total),
        sprintf("Weibull: alpha_true=%s, lambda_true=%s", pp$alpha_true, pp$lambda_true),
        sprintf("n=%d, K=%d, l=%s, p_exact=%s, p_drop=%s", n_val, K, l, p_ex, paste(p_drop, collapse=",")),
        sprintf("tau=%s, tau1=%s, tau2=%s", pp$tau, pp$tau1, pp$tau2),
        "",
        "=== Jeffreys MSE (Bayes predictive) ===",
        sprintf("Average MSE(MST)  : %.6f  [used runs: %d/%d]", avg_mst,  n_bayes_mst,  N_total),
        sprintf("Average MSE(RMST) : %.6f  [used runs: %d/%d]", avg_rmst, n_bayes_rmst, N_total),
        sprintf("Average MSE(WMST) : %.6f  [used runs: %d/%d]", avg_wmst, n_bayes_wmst, N_total),
        "--- Five-number summary (Jeffreys) ---",
        sprintf("MST  -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                mst_5num_dist[1], mst_5num_dist[2], mst_5num_dist[3], mst_5num_dist[4], mst_5num_dist[5]),
        sprintf("RMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                rmst_5num_dist[1], rmst_5num_dist[2], rmst_5num_dist[3], rmst_5num_dist[4], rmst_5num_dist[5]),
        sprintf("WMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                wmst_5num_dist[1], wmst_5num_dist[2], wmst_5num_dist[3], wmst_5num_dist[4], wmst_5num_dist[5]),
        "",
        "=== Jeffreys posterior-mean MSE (direct metrics) ===",
        sprintf("Average MSE(MST)  : %.6f", avg_mst_dist),
        sprintf("Average MSE(RMST) : %.6f", avg_rmst_dist),
        sprintf("Average MSE(WMST) : %.6f", avg_wmst_dist),
        "--- Five-number summary (posterior-mean) ---",
        sprintf("MST  -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                five_num_summary(mse_mst_dist_list)[1], five_num_summary(mse_mst_dist_list)[2],
                five_num_summary(mse_mst_dist_list)[3], five_num_summary(mse_mst_dist_list)[4],
                five_num_summary(mse_mst_dist_list)[5]),
        sprintf("RMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                five_num_summary(mse_rmst_dist_list)[1], five_num_summary(mse_rmst_dist_list)[2],
                five_num_summary(mse_rmst_dist_list)[3], five_num_summary(mse_rmst_dist_list)[4],
                five_num_summary(mse_rmst_dist_list)[5]),
        sprintf("WMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                five_num_summary(mse_wmst_dist_list)[1], five_num_summary(mse_wmst_dist_list)[2],
                five_num_summary(mse_wmst_dist_list)[3], five_num_summary(mse_wmst_dist_list)[4],
                five_num_summary(mse_wmst_dist_list)[5]),
        "",
        "=== Jeffreys posterior-median MSE (direct metrics) ===",
        sprintf("Average MSE(MST)  : %.6f", avg_mst_dist_med),
        sprintf("Average MSE(RMST) : %.6f", avg_rmst_dist_med),
        sprintf("Average MSE(WMST) : %.6f", avg_wmst_dist_med),
        "--- Five-number summary (posterior-median) ---",
        sprintf("MST  -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                five_num_summary(mse_mst_dist_med_list)[1], five_num_summary(mse_mst_dist_med_list)[2],
                five_num_summary(mse_mst_dist_med_list)[3], five_num_summary(mse_mst_dist_med_list)[4],
                five_num_summary(mse_mst_dist_med_list)[5]),
        sprintf("RMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                five_num_summary(mse_rmst_dist_med_list)[1], five_num_summary(mse_rmst_dist_med_list)[2],
                five_num_summary(mse_rmst_dist_med_list)[3], five_num_summary(mse_rmst_dist_med_list)[4],
                five_num_summary(mse_rmst_dist_med_list)[5]),
        sprintf("WMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                five_num_summary(mse_wmst_dist_med_list)[1], five_num_summary(mse_wmst_dist_med_list)[2],
                five_num_summary(mse_wmst_dist_med_list)[3], five_num_summary(mse_wmst_dist_med_list)[4],
                five_num_summary(mse_wmst_dist_med_list)[5]),
        "",
        "=== MLE-based MSE ===",
        sprintf("Average MSE(MST)  : %.6f  [used runs: %d/%d]", avg_mst_mle,  sum(is.finite(mse_mst_mle_list)),  N_total),
        sprintf("Average MSE(RMST) : %.6f  [used runs: %d/%d]", avg_rmst_mle, sum(is.finite(mse_rmst_mle_list)), N_total),
        sprintf("Average MSE(WMST) : %.6f  [used runs: %d/%d]", avg_wmst_mle, sum(is.finite(mse_wmst_mle_list)), N_total),
        "--- Five-number summary (MLE) ---",
        sprintf("MST  -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                mst_mle_5num[1], mst_mle_5num[2], mst_mle_5num[3], mst_mle_5num[4], mst_mle_5num[5]),
        sprintf("RMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                rmst_mle_5num[1], rmst_mle_5num[2], rmst_mle_5num[3], rmst_mle_5num[4], rmst_mle_5num[5]),
        sprintf("WMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f",
                wmst_mle_5num[1], wmst_mle_5num[2], wmst_mle_5num[3], wmst_mle_5num[4], wmst_mle_5num[5]),
        "",
        "=== Parameter MSE (MLE) ===",
        sprintf("alpha  : %.6f", avg_alpha_mse_mle),
        sprintf("lambda : %.6f", avg_lambda_mse_mle),
        "",
        "=== Average Prediction Interval Coverage (95%) ===",
        sprintf("Bayes Posterior Predictive Coverage : %.6f  [used runs: %d/%d]", avg_bayes_cov, sum(is.finite(bayes_coverage_list)), N_total),
        sprintf("MLE  Predictive Coverage            : %.6f  [used runs: %d/%d]", avg_mle_cov,   sum(is.finite(mle_coverage_list)),   N_total),
        "",
        "=== Matched-set Averages ===",
        sprintf("[Bayes | MLE-valid]  MSE(MST)  : %.6f  [runs: %d]", avg_bayes_mst_on_mle_valid,  n_bayes_mst_on_mle_valid),
        sprintf("[Bayes | MLE-valid]  MSE(RMST) : %.6f  [runs: %d]", avg_bayes_rmst_on_mle_valid, n_bayes_rmst_on_mle_valid),
        sprintf("[Bayes | MLE-valid]  MSE(WMST) : %.6f  [runs: %d]", avg_bayes_wmst_on_mle_valid, n_bayes_wmst_on_mle_valid),
        sprintf("[MLE   | Bayes-valid] MSE(MST) : %.6f  [runs: %d]", avg_mle_mst_on_bayes_valid,  n_mle_mst_on_bayes_valid),
        sprintf("[MLE   | Bayes-valid] MSE(RMST): %.6f  [runs: %d]", avg_mle_rmst_on_bayes_valid, n_mle_rmst_on_bayes_valid),
        sprintf("[MLE   | Bayes-valid] MSE(WMST): %.6f  [runs: %d]", avg_mle_wmst_on_bayes_valid, n_mle_wmst_on_bayes_valid),
        "",
        "=== Average 95% Prediction Interval Width ===",
        sprintf("Bayes: mean=%.6f, median=%.6f  [used runs: %d/%d]",
                avg_bayes_pi_width, median_bayes_pi_width,
                sum(is.finite(bayes_pi_width_list)), runs),
        sprintf("MLE  : mean=%.6f, median=%.6f  [used runs: %d/%d]",
                avg_mle_pi_width, median_mle_pi_width,
                sum(is.finite(mle_pi_width_list)), runs),
        "",
        "=== Bayes Parameter Estimates across runs (mean of per-run summaries) ===",
        sprintf("alpha: mean(of means)=%.6f, mean(of medians)=%.6f",
                overall_alpha_mean_of_means, overall_alpha_mean_of_medians),
        sprintf("lambda: mean(of means)=%.6f, mean(of medians)=%.6f",
                overall_lambda_mean_of_means, overall_lambda_mean_of_medians),
        "",
        "=== Estimates (Posterior Predictive vs MLE) per run ===",
        sprintf("MST  True=%.6f | PP mean=%.6f (bias mean=%.6f, bias median=%.6f) | MLE mean=%.6f (bias mean=%.6f, bias median=%.6f)",
                MST_true,
                mean(mst_pp_est_list, na.rm=TRUE), bias_mst_pp["mean"], bias_mst_pp["median"],
                mean(mst_mle_est_list, na.rm=TRUE), bias_mst_mle["mean"], bias_mst_mle["median"]),
        sprintf("RMST True=%.6f | PP mean=%.6f (bias mean=%.6f, bias median=%.6f) | MLE mean=%.6f (bias mean=%.6f, bias median=%.6f)",
                RMST_true,
                mean(rmst_pp_est_list, na.rm=TRUE), bias_rmst_pp["mean"], bias_rmst_pp["median"],
                mean(rmst_mle_est_list, na.rm=TRUE), bias_rmst_mle["mean"], bias_rmst_mle["median"]),
        sprintf("WMST True=%.6f | PP mean=%.6f (bias mean=%.6f, bias median=%.6f) | MLE mean=%.6f (bias mean=%.6f, bias median=%.6f)",
                WMST_true,
                mean(wmst_pp_est_list, na.rm=TRUE), bias_wmst_pp["mean"], bias_wmst_pp["median"],
                mean(wmst_mle_est_list, na.rm=TRUE), bias_wmst_mle["mean"], bias_wmst_mle["median"]),
        "--- Five-number summaries (values, not MSE) ---",
        sprintf("MST  PP : min=%.6f, Q1=%.6f, med=%.6f, Q3=%.6f, max=%.6f", mst_pp_5[1], mst_pp_5[2], mst_pp_5[3], mst_pp_5[4], mst_pp_5[5]),
        sprintf("MST  MLE: min=%.6f, Q1=%.6f, med=%.6f, Q3=%.6f, max=%.6f", mst_mle_5[1], mst_mle_5[2], mst_mle_5[3], mst_mle_5[4], mst_mle_5[5]),
        sprintf("RMST PP : min=%.6f, Q1=%.6f, med=%.6f, Q3=%.6f, max=%.6f", rmst_pp_5[1], rmst_pp_5[2], rmst_pp_5[3], rmst_pp_5[4], rmst_pp_5[5]),
        sprintf("RMST MLE: min=%.6f, Q1=%.6f, med=%.6f, Q3=%.6f, max=%.6f", rmst_mle_5[1], rmst_mle_5[2], rmst_mle_5[3], rmst_mle_5[4], rmst_mle_5[5]),
        sprintf("WMST PP : min=%.6f, Q1=%.6f, med=%.6f, Q3=%.6f, max=%.6f", wmst_pp_5[1], wmst_pp_5[2], wmst_pp_5[3], wmst_pp_5[4], wmst_pp_5[5]),
        sprintf("WMST MLE: min=%.6f, Q1=%.6f, med=%.6f, Q3=%.6f, max=%.6f", wmst_mle_5[1], wmst_mle_5[2], wmst_mle_5[3], wmst_mle_5[4], wmst_mle_5[5]),
        "",
        "Note: PP=Posterior Predictive (area under empirical S_post), MLE=plug-in estimate (area under S(t; alpha_hat, lambda_hat)).",
        "See PNGs: MST_boxplot_pp_vs_mle.png, RMST_boxplot_pp_vs_mle.png, WMST_boxplot_pp_vs_mle.png"
      )
      writeLines(lines, ff)
    }, finally = { try(close(ff), silent = TRUE) })
    
  }
}

