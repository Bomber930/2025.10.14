# ---- run_weibull_cmdstan.R ----
# 再現元：7_Weibull_PCprior&HalfT_PDFChange.py（構造・命名・計算手順を忠実再現）
# 乱数は一致しませんが、処理・出力仕様は一致させています。
# Python側ソース: :contentReference[oaicite:0]{index=0}

master_seed <- 0  # ← 好きな固定整数。例では日付
# （任意）Rの乱数法を明示して将来の挙動差を回避
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(master_seed)

library(cmdstanr)
library(posterior)
library(parallel)
library(ggplot2)
library(matrixStats)
library(numDeriv)  # ← 追加：MLEのヘッセ行列計算に使用

# ---------- 0) 共通関数（PythonのロジックをR化） ----------
EULER_GAMMA <- 0.5772156649015328606065

weibull_survival <- function(t, alpha, lam) {
  ifelse(t <= 0, 1.0, exp(-lam * (t^alpha)))
}

integral_weibull_survival <- function(alpha, lam, lower, upper) {
  if (upper <= lower) return(0)
  f <- function(x) exp(-lam * (x^alpha))
  val <- integrate(f, lower, upper, rel.tol = 1e-8, abs.tol = 1e-10)$value
  val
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
  parts <- c()
  run_val <- vec[1]; run_len <- 1
  for (v in c(vec[-1], NA)) {
    if (!is.na(v) && v == run_val) {
      run_len <- run_len + 1
    } else {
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

# 事後サンプルから MST/RMST/WMST を直接算出（Python同名関数のR版）
metrics_from_param_samples <- function(alpha_samples, lam_samples, tau, tau1, tau2) {
  MST <- (lam_samples^(-1/alpha_samples)) * gamma(1 + 1/alpha_samples)
  RMST <- mapply(function(a, l) integral_weibull_survival(a,l,0,tau), alpha_samples, lam_samples)
  WMST <- mapply(function(a, l) integral_weibull_survival(a,l,tau1,tau2), alpha_samples, lam_samples)
  summ <- function(v) list(mean=mean(v), median=median(v),
                           ci_low=quantile(v, .025), ci_up=quantile(v, .975))
  list(MST=MST, RMST=RMST, WMST=WMST,
       MST_sum=summ(MST), RMST_sum=summ(RMST), WMST_sum=summ(WMST))
}

# Pythonの「検閲データ生成」完全再現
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
        if (Ti < sched[j]) {
          delta[ii] <- 0; L[ii] <- last_success; R[ii] <- sched[j]
          event_recorded <- TRUE; break
        }
        if (runif(1) < p_dropout_vector[j]) next
        last_success <- sched[j]
      }
      if (event_recorded) next
      if (Ti < t_final) {
        delta[ii] <- 0; L[ii] <- last_success; R[ii] <- t_final
      } else {
        delta[ii] <- 0; L[ii] <- t_final; R[ii] <- 1.0e20
      }
    }
    return(list(delta=delta, L=L, R=R, T_true=T_true))
  }
  
  for (i in 1:n_val) {
    t0 <- runif(1, 0, 1)
    sched <- t0 + (0:K)*l
    t_final <- sched[K+1]
    if (runif(1) < p_exact) {
      if (T_true[i] <= t_final) {
        delta[i] <- 1; L[i] <- T_true[i]; R[i] <- T_true[i]
      } else {
        delta[i] <- 0; L[i] <- t_final; R[i] <- 1.0e20
      }
    } else {
      Ti <- T_true[i]
      last_success <- 0.0
      event_recorded <- FALSE
      for (j in 1:K) {
        if (Ti < sched[j]) {
          delta[i] <- 0; L[i] <- last_success; R[i] <- sched[j]
          event_recorded <- TRUE; break
        }
        if (runif(1) < p_dropout_vector[j]) next
        last_success <- sched[j]
      }
      if (event_recorded) next
      if (Ti < t_final) {
        delta[i] <- 0; L[i] <- last_success; R[i] <- t_final
      } else {
        delta[i] <- 0; L[i] <- t_final; R[i] <- 1.0e20
      }
    }
  }
  list(delta=delta, L=L, R=R, T_true=T_true)
}

print_and_save <- function(msg, fh) { cat(msg, "\n"); writeLines(msg, fh) }

save_sample_data <- function(out_dir, run_number, delta, L_i, R_i, T_true) {
  fp <- file.path(out_dir, sprintf("sample_data_run_%d.csv", run_number))
  con <- file(fp, "w", encoding="UTF-8")
  on.exit(close(con))
  writeLines("index,true_time,obs_type,obs_L,obs_R", con)
  for (i in seq_along(T_true)) {
    if (delta[i] == 1L) {
      obs_type <- "exact"; obs_L <- T_true[i]; obs_R <- T_true[i]
    } else {
      obs_type <- ifelse(R_i[i] >= 1.0e12, "right", "interval")
      obs_L <- L_i[i]; obs_R <- R_i[i]
    }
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
    area <- 0
    if (length(idx) == 0) return(0)
    tprev <- lo; sprev <- sval[max(1, which.max(tval >= lo)-1)]
    for (k in idx) { area <- area + sprev * (tval[k] - tprev); tprev <- tval[k]; sprev <- sval[k] }
    if (tprev < up) area <- area + sprev * (up - tprev)
    area
  }
  RMST_emp <- empirical_integral(ext_t, ext_s, 0, tau)
  WMST_emp <- empirical_integral(ext_t, ext_s, tau1, tau2)
  c(MST=(MST_emp - MST_true)^2,
    RMST=(RMST_emp - RMST_true)^2,
    WMST=(WMST_emp - WMST_true)^2)
}

# ---------- MLE 関連（追加入り口） ----------

# 対数尤度（率パラメータ化 S(t)=exp(-lam*t^alpha)）
safe_log_interval_prob <- function(alpha, lam, Li, Ri) {
  # 右打切り (Ri が巨大) は S(R)=0 とみなす
  if (is.infinite(Ri) || Ri >= 1e19) {
    dL <- -lam * (max(Li, 0)^alpha)
    return(dL)  # log(S(L) - 0) = log(S(L)) = dL
  }
  # dR <= dL になる（R>=L を仮定）
  Li <- max(Li, 0)
  Ri <- max(Ri, Li)
  dL <- -lam * (Li^alpha)
  dR <- -lam * (Ri^alpha)
  # log(SL - SR) = dL + log(1 - exp(dR - dL))
  x  <- dR - dL # <= 0 が保証されるはず
  if (x > 0) return(-Inf)          # 数値異常のガード
  # log1p(-exp(x)) は x~0^- でも安定（Stan では log1m_exp に相当）
  return(dL + log1p(-exp(x)))
}

# 対数尤度（率パラメータ化 S(t)=exp(-lam*t^alpha)）--- 安定化版
loglik_weibull_interval <- function(alpha, lam, delta, L, R) {
  if (!is.finite(alpha) || !is.finite(lam) || alpha <= 0 || lam <= 0) return(-Inf)
  eps <- 1e-12
  ll <- 0
  for (i in seq_along(delta)) {
    Li <- L[i]; Ri <- R[i]
    if (delta[i] == 1L) {
      t <- max(Li, eps)
      if (!is.finite(t)) return(-Inf)
      # log f(t) = log α + log λ + (α-1) log t - λ t^α
      logf <- log(alpha) + log(lam) + (alpha - 1)*log(t) - lam * (t^alpha)
      if (!is.finite(logf)) return(-Inf)
      ll <- ll + logf
    } else {
      lg <- safe_log_interval_prob(alpha, lam, Li, Ri)
      if (!is.finite(lg)) return(-Inf)
      ll <- ll + lg
    }
  }
  ll
}

# 目的関数（最小化）--- 非有限は大罰則で返して optim を進める
negloglik_weibull_interval <- function(par, delta, L, R) {
  alpha <- par[1]; lam <- par[2]
  ll <- loglik_weibull_interval(alpha, lam, delta, L, R)
  if (!is.finite(ll)) return(1e12)
  return(-ll)
}

# MLE (L-BFGS-B) --- 初期値は既定引数で渡す（既存呼出しを変更しない）
mle_weibull_interval <- function(delta, L, R, init=c(1,1)) {
  opt <- optim(init, negloglik_weibull_interval,
               delta=delta, L=L, R=R,
               method="L-BFGS-B", lower=c(1e-8, 1e-8))
  list(par=opt$par, value=opt$value, convergence=opt$convergence, message=opt$message)
}

fisher_vcov_at_mle <- function(par_hat, delta, L, R) {
  H <- hessian(function(p) negloglik_weibull_interval(p, delta, L, R), x=par_hat)
  # 数値誤差の防御
  H <- (H + t(H))/2
  eigmin <- min(eigen(H, symmetric=TRUE, only.values=TRUE)$values)
  if (!is.finite(eigmin) || eigmin < 1e-8) {
    H <- H + diag(2)*(abs(eigmin)+1e-6)
  }
  tryCatch(solve(H), error=function(e) diag(2)*1e-4)
}

simulate_T_weibull <- function(alpha, lam, n) {
  u <- runif(n)
  (lam^(-1/alpha)) * (-log(u))^(1/alpha)
}

mle_predictive_interval_coverage <- function(par_hat, V_hat, B=2000, n_test=100,
                                             alpha_min=1e-9, lam_min=1e-9,
                                             alpha_true=NULL, lambda_true=NULL) {
  # 予測区間（パラメトリック・ブートストラップ）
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
  
  al <- sims[,1]; la <- sims[,2]
  u  <- runif(B)
  T_star <- (la^(-1/al)) * (-log(u))^(1/al)
  
  # ← ここが重要：有限値にフィルタ
  T_star <- T_star[is.finite(T_star)]
  if (length(T_star) == 0) {
    pi <- c(NA_real_, NA_real_)
    cover <- NA_real_; pred_mean <- NA_real_; pred_mse <- NA_real_
    return(list(pi=pi, cover=cover, pred_mean=pred_mean, pred_mse=pred_mse))
  }
  
  rng <- range(T_star, na.rm=TRUE)
  if (!is.finite(rng[1]) || !is.finite(rng[2])) {
    pi <- c(NA_real_, NA_real_)
  } else if (rng[1] == rng[2]) {
    pi <- c(rng[1], rng[2])
  } else {
    pi <- as.numeric(quantile(T_star, c(.025,.975), na.rm=TRUE))
  }
  
  if (!is.null(alpha_true) && !is.null(lambda_true)) {
    T_test <- generate_test_data_weibull(alpha_true, lambda_true, n_test)
    cover <- calculate_coverage(pi[1], pi[2], T_test)
    pred_mean <- mean(T_star, na.rm=TRUE)
    pred_mse  <- mean((pred_mean - T_test)^2, na.rm=TRUE)
  } else {
    cover <- NA_real_; pred_mean <- mean(T_star, na.rm=TRUE); pred_mse <- NA_real_
  }
  
  list(pi=pi, cover=cover, pred_mean=pred_mean, pred_mse=pred_mse)
}

count_finite <- function(x) sum(is.finite(x))

# ---------- 1) 設定（Pythonのmainを踏襲） ----------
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

# Stanモデルの準備
`%||%` <- function(a,b) if (!is.null(a)) a else b
stan_file <- file.path(dirname(sys.frame(1)$ofile %||% "."), "weibull_interval_jeffreys.stan")
mod <- cmdstan_model(stan_file)

# Windows並列（今回は未使用）
n_cores <- min(detectCores(), 14L)

# ---------- 2) 1組合せずつ実行 ----------
for (pp in param_list) {
  for (n_val in n_values) for (K in K_values) for (l in l_values) for (p_ex in p_exact_values) for (p_drop in p_dropout_candidates) {
    
    MST_true <- (pp$lambda_true^(-1/pp$alpha_true)) * gamma(1 + 1/pp$alpha_true)
    RMST_true <- integral_weibull_survival(pp$alpha_true, pp$lambda_true, 0, pp$tau)
    WMST_true <- integral_weibull_survival(pp$alpha_true, pp$lambda_true, pp$tau1, pp$tau2)
    
    drop_short <- drop_tag(p_drop)
    alpha_str <- sprintf("Weibull_alpha=%s", pp$alpha_true)
    n_str <- sprintf("n=%d", n_val)
    sub_str <- sprintf("K=%d_l=%s_pExact=%.2f_drop=%s", K, l, p_ex, paste0(drop_short, collapse="-"))
    out_dir <- file.path(base_dir, alpha_str, n_str, sub_str)
    dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
    
    # --- 収集変数（既存） ---
    accum_mst <- 0; accum_rmst <- 0; accum_wmst <- 0
    mse_mst_list <- c(); mse_rmst_list <- c(); mse_wmst_list <- c()
    accum_mst_dist <- 0; accum_rmst_dist <- 0; accum_wmst_dist <- 0
    mse_mst_dist_list <- c(); mse_rmst_dist_list <- c(); mse_wmst_dist_list <- c()
    accum_mst_dist_med <- 0; accum_rmst_dist_med <- 0; accum_wmst_dist_med <- 0
    mse_mst_dist_med_list <- c(); mse_rmst_dist_med_list <- c(); mse_wmst_dist_med_list <- c()
    alpha_mean_vals <- c(); alpha_med_vals <- c()
    lambda_mean_vals <- c(); lambda_med_vals <- c()
    n_test_data_for_coverage <- 100L
    bayes_coverage_list <- c()
    bayes_pred_mean_list <- c(); bayes_pred_mse_list <- c()
    
    # --- 収集変数（MLE 追加） ---
    accum_mst_mle <- 0; accum_rmst_mle <- 0; accum_wmst_mle <- 0
    mse_mst_mle_list <- c(); mse_rmst_mle_list <- c(); mse_wmst_mle_list <- c()
    accum_alpha_mle <- 0; accum_lambda_mle <- 0
    mse_alpha_mle_list <- c(); mse_lambda_mle_list <- c()
    mle_coverage_list <- c()
    mle_pred_mean_list <- c(); mle_pred_mse_list <- c()
    
    # --- runs ---
    for (run_number in seq_len(runs)) {
      # 旧: set.seed(run_number)
      run_seed <- master_seed + run_number
      set.seed(run_seed)   # R側のデータ生成・MLEブートストラップ用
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
      # MLE のメトリクス（点推定）
      if (mle$convergence==0 && is.finite(alpha_mle) && is.finite(lambda_mle) && alpha_mle>0 && lambda_mle>0) {
        MST_mle <- (lambda_mle^(-1/alpha_mle)) * gamma(1 + 1/alpha_mle)
        RMST_mle <- integral_weibull_survival(alpha_mle, lambda_mle, 0, pp$tau)
        WMST_mle <- integral_weibull_survival(alpha_mle, lambda_mle, pp$tau1, pp$tau2)
        mse_mst_mle <- (MST_mle - MST_true)^2
        mse_rmst_mle <- (RMST_mle - RMST_true)^2
        mse_wmst_mle <- (WMST_mle - WMST_true)^2
        mse_alpha_mle <- (alpha_mle - pp$alpha_true)^2
        mse_lambda_mle <- (lambda_mle - pp$lambda_true)^2
        accum_mst_mle <- accum_mst_mle + mse_mst_mle
        accum_rmst_mle <- accum_rmst_mle + mse_rmst_mle
        accum_wmst_mle <- accum_wmst_mle + mse_wmst_mle
        mse_mst_mle_list <- c(mse_mst_mle_list, mse_mst_mle)
        mse_rmst_mle_list <- c(mse_rmst_mle_list, mse_rmst_mle)
        mse_wmst_mle_list <- c(mse_wmst_mle_list, mse_wmst_mle)
        accum_alpha_mle <- accum_alpha_mle + mse_alpha_mle
        accum_lambda_mle <- accum_lambda_mle + mse_lambda_mle
        mse_alpha_mle_list <- c(mse_alpha_mle_list, mse_alpha_mle)
        mse_lambda_mle_list <- c(mse_lambda_mle_list, mse_lambda_mle)
        
        # 予測区間（正規近似のパラメトリック・ブートストラップ）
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
        # 失敗時は NA
        mse_mst_mle <- mse_rmst_mle <- mse_wmst_mle <- NA_real_
        # ---- ここから追加（★）: リストに NA を push して長さ=100 を担保 ----
        mse_mst_mle_list  <- c(mse_mst_mle_list,  NA_real_)
        mse_rmst_mle_list <- c(mse_rmst_mle_list, NA_real_)
        mse_wmst_mle_list <- c(mse_wmst_mle_list, NA_real_)
        mse_alpha_mle_list  <- c(mse_alpha_mle_list,  NA_real_)
        mse_lambda_mle_list <- c(mse_lambda_mle_list, NA_real_)
        # ---- ここまで追加（★） ----
        
        mle_coverage_list <- c(mle_coverage_list, NA_real_)
        mle_pred_mean_list <- c(mle_pred_mean_list, NA_real_)
        mle_pred_mse_list  <- c(mle_pred_mse_list,  NA_real_)
        mle_pi_lower <- NA_real_; mle_pi_upper <- NA_real_
      }
      
      # ===== (B) Bayes（既存） =====
      stan_data <- list(
        N = n_val, delta = as.integer(delta), L = as.vector(L_i), R = as.vector(R_i),
        tau = pp$tau, tau1 = pp$tau1, tau2 = pp$tau2,
        theta_alpha = 5.0, integ_steps = 400
      )
      init_fun <- function() list(alpha = 1.5, lambda_r = 0.03)
      fit <- mod$sample(
        data = stan_data,
        chains = 4, parallel_chains = min(4, n_cores),
        iter_warmup = 1000, iter_sampling = 1000, refresh = 0,
        adapt_delta = 0.99, max_treedepth = 12,
        seed = run_seed,
        init = init_fun
      )
      dr <- as_draws_df(fit$draws())
      alpha_s <- dr$alpha; lambda_s <- dr$lambda_r
      mm <- metrics_from_param_samples(alpha_s, lambda_s, pp$tau, pp$tau1, pp$tau2)
      MST_sum <- mm$MST_sum; RMST_sum <- mm$RMST_sum; WMST_sum <- mm$WMST_sum
      mse_mst_dist  <- (MST_sum$mean  - MST_true)^2
      mse_rmst_dist <- (RMST_sum$mean - RMST_true)^2
      mse_wmst_dist <- (WMST_sum$mean - WMST_true)^2
      mse_mst_dist_list <- c(mse_mst_dist_list, mse_mst_dist)
      mse_rmst_dist_list <- c(mse_rmst_dist_list, mse_rmst_dist)
      mse_wmst_dist_list <- c(mse_wmst_dist_list, mse_wmst_dist)
      accum_mst_dist <- accum_mst_dist + mse_mst_dist
      accum_rmst_dist <- accum_rmst_dist + mse_rmst_dist
      accum_wmst_dist <- accum_wmst_dist + mse_wmst_dist
      mse_mst_dist_med  <- (MST_sum$median  - MST_true)^2
      mse_rmst_dist_med <- (RMST_sum$median - RMST_true)^2
      mse_wmst_dist_med <- (WMST_sum$median - WMST_true)^2
      mse_mst_dist_med_list <- c(mse_mst_dist_med_list, mse_mst_dist_med)
      mse_rmst_dist_med_list <- c(mse_rmst_dist_med_list, mse_rmst_dist_med)
      mse_wmst_dist_med_list <- c(mse_wmst_dist_med_list, mse_wmst_dist_med)
      accum_mst_dist_med <- accum_mst_dist_med + mse_mst_dist_med
      accum_rmst_dist_med <- accum_rmst_dist_med + mse_rmst_dist_med
      accum_wmst_dist_med <- accum_wmst_dist_med + mse_wmst_dist_med
      
      U_pred <- runif(length(alpha_s))
      T_post_pred <- (lambda_s^(-1/alpha_s)) * (-log(U_pred))^(1/alpha_s)
      if (min(T_post_pred) != max(T_post_pred)) {
        bayes_pi_lower <- quantile(T_post_pred, .025)
        bayes_pi_upper <- quantile(T_post_pred, .975)
      } else {
        bayes_pi_lower <- T_post_pred[1]; bayes_pi_upper <- T_post_pred[1]
      }
      bayes_cov <- calculate_coverage(bayes_pi_lower, bayes_pi_upper, T_test)
      bayes_coverage_list <- c(bayes_coverage_list, bayes_cov)
      pp_mse <- posterior_predictive_metrics(alpha_s, lambda_s,
                                             MST_true, RMST_true, WMST_true,
                                             pp$tau, pp$tau1, pp$tau2)
      mse_mst <- pp_mse["MST"]; mse_rmst <- pp_mse["RMST"]; mse_wmst <- pp_mse["WMST"]
      mse_mst_list <- c(mse_mst_list, mse_mst)
      mse_rmst_list <- c(mse_rmst_list, mse_rmst)
      mse_wmst_list <- c(mse_wmst_list, mse_wmst)
      accum_mst <- accum_mst + mse_mst
      accum_rmst <- accum_rmst + mse_rmst
      accum_wmst <- accum_wmst + mse_wmst
      a_mean <- mean(alpha_s); a_med <- median(alpha_s)
      l_mean <- mean(lambda_s); l_med <- median(lambda_s)
      alpha_mean_vals <- c(alpha_mean_vals, a_mean); alpha_med_vals <- c(alpha_med_vals, a_med)
      lambda_mean_vals <- c(lambda_mean_vals, l_mean); lambda_med_vals <- c(lambda_med_vals, l_med)
      
      # --- per-run 出力 ---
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
        
        # ---- MLE ブロック（Pythonの出力様式に整合） ----
        print_and_save("\n=== MLE-based MSE ===", fh)
        if (is.finite(mse_mst_mle)) {
          print_and_save(sprintf("MSE(MST) : %.6f", mse_mst_mle), fh)
          print_and_save(sprintf("MSE(RMST): %.6f", mse_rmst_mle), fh)
          print_and_save(sprintf("MSE(WMST): %.6f", mse_wmst_mle), fh)
        } else {
          print_and_save("MLE did not converge -> NaN", fh)
        }
        print_and_save("\nMLE Parameter Estimates:", fh)
        print_and_save(sprintf(" alpha_mle=%.6f, lambda_mle=%.6f", alpha_mle, lambda_mle), fh)
        
        # Bayes 本体（既存）
        print_and_save("\n======= [Prior: Jeffreys(PC/t)] Posterior MST, RMST, WMST distribution ========", fh)
        print_and_save(sprintf(
          "MST  : mean=%.6f, median=%.6f, 95%%CI=(%.6f,%.6f)",
          MST_sum$mean, MST_sum$median, MST_sum$ci_low, MST_sum$ci_up), fh)
        print_and_save(sprintf(
          "RMST : mean=%.6f, median=%.6f, 95%%CI=(%.6f,%.6f)",
          RMST_sum$mean, RMST_sum$median, RMST_sum$ci_low, RMST_sum$ci_up), fh)
        print_and_save(sprintf(
          "WMST : mean=%.6f, median=%.6f, 95%%CI=(%.6f,%.6f)",
          WMST_sum$mean, WMST_sum$median, WMST_sum$ci_low, WMST_sum$ci_up), fh)
        
        print_and_save("\nSquared-error (posterior-mean vs. truth)", fh)
        print_and_save(sprintf("MST  : %.6f", mse_mst_dist), fh)
        print_and_save(sprintf("RMST : %.6f", mse_rmst_dist), fh)
        print_and_save(sprintf("WMST : %.6f", mse_wmst_dist), fh)
        print_and_save("\nSquared-error (posterior-median vs. truth)", fh)
        print_and_save(sprintf("MST  : %.6f", mse_mst_dist_med), fh)
        print_and_save(sprintf("RMST : %.6f", mse_rmst_dist_med), fh)
        print_and_save(sprintf("WMST : %.6f", mse_wmst_dist_med), fh)
        
        print_and_save("\n=== [Prior: Jeffreys(PC/t)] Posterior Predictive MSE ===", fh)
        print_and_save(sprintf("MSE(MST) : %.6f", mse_mst), fh)
        print_and_save(sprintf("MSE(RMST): %.6f", mse_rmst), fh)
        print_and_save(sprintf("MSE(WMST): %.6f", mse_wmst), fh)
        
        print_and_save("\n=== Prediction Interval (95%) and Coverage ===", fh)
        print_and_save(sprintf("Test data size: %d", n_test_data_for_coverage), fh)
        print_and_save(sprintf("Bayes Posterior Predictive Interval: [%.6f, %.6f]", bayes_pi_lower, bayes_pi_upper), fh)
        print_and_save(sprintf("Bayes Posterior Predictive Coverage : %.6f", bayes_cov), fh)
        print_and_save(sprintf("MLE Predictive Interval            : [%.6f, %.6f]", mle_pi_lower, mle_pi_upper), fh)
        print_and_save(sprintf("MLE  Predictive Coverage           : %.6f", tail(mle_coverage_list,1)), fh)
        
        # 事後予測の平均/MSE（既存）
        bayes_pred_mean <- mean(T_post_pred)
        bayes_pred_mse  <- mean( (bayes_pred_mean - T_test)^2 )
        bayes_pred_mean_list <- c(bayes_pred_mean_list, bayes_pred_mean)
        bayes_pred_mse_list  <- c(bayes_pred_mse_list,  bayes_pred_mse)
        print_and_save("\n=== Bayes Posterior Predictive Mean and MSE ===", fh)
        print_and_save(sprintf("Posterior Predictive Mean : %.6f", bayes_pred_mean), fh)
        print_and_save(sprintf("Predictive MSE vs Test Data: %.6f", bayes_pred_mse), fh)
        
        print_and_save("\n=== MLE Predictive Mean and MSE ===", fh)
        print_and_save(sprintf("MLE Predictive Mean         : %.6f", tail(mle_pred_mean_list,1)), fh)
        print_and_save(sprintf("Predictive MSE vs Test Data : %.6f", tail(mle_pred_mse_list,1)), fh)
        
      }, finally = {
        try(close(fh), silent = TRUE)
      })
    } # runs
    
    # 箱ひげ図（既存）
    bp_dir <- file.path(out_dir, "boxplots")
    dir.create(bp_dir, showWarnings = FALSE)
    png(file.path(bp_dir, "alpha_post_est.png"), width=600, height=400)
    boxplot(list(`J-mean`=alpha_mean_vals, `J-med`=alpha_med_vals),
            ylab="estimate", main="alpha posterior estimates")
    abline(h=pp$alpha_true, lty=2)
    dev.off()
    png(file.path(bp_dir, "lambda_post_est.png"), width=600, height=400)
    boxplot(list(`J-mean`=lambda_mean_vals, `J-med`=lambda_med_vals),
            ylab="estimate", main="lambda posterior estimates")
    abline(h=pp$lambda_true, lty=2)
    dev.off()
    
    # 5数要約と平均（既存）
    # 5数要約と平均（既存） ---- Bayes 側（predictive MSE）
    mst_5num_dist <- five_num_summary(mse_mst_dist_list)
    rmst_5num_dist <- five_num_summary(mse_rmst_dist_list)
    wmst_5num_dist <- five_num_summary(mse_wmst_dist_list)
    
    mst_5num_dist_med <- five_num_summary(mse_mst_dist_med_list)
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
    
    # --- MLE 集計（既存） ---
    mst_mle_5num <- five_num_summary(mse_mst_mle_list)
    rmst_mle_5num <- five_num_summary(mse_rmst_mle_list)
    wmst_mle_5num <- five_num_summary(mse_wmst_mle_list)
    
    avg_mst_mle <- mean(mse_mst_mle_list, na.rm=TRUE)
    avg_rmst_mle <- mean(mse_rmst_mle_list, na.rm=TRUE)
    avg_wmst_mle <- mean(mse_wmst_mle_list, na.rm=TRUE)
    
    avg_alpha_mse_mle <- mean(mse_alpha_mle_list, na.rm=TRUE)
    avg_lambda_mse_mle <- mean(mse_lambda_mle_list, na.rm=TRUE)
    
    # Coverage 平均
    avg_bayes_cov <- mean(bayes_coverage_list, na.rm=TRUE)
    avg_mle_cov   <- mean(mle_coverage_list,   na.rm=TRUE)
    
    # ========= ここから置き換え =========
    N_total <- runs
    
    # 有効フラグ（有限）--- 指標ごと
    bayes_ok_mst  <- is.finite(mse_mst_list)
    bayes_ok_rmst <- is.finite(mse_rmst_list)
    bayes_ok_wmst <- is.finite(mse_wmst_list)
    mle_ok_mst    <- is.finite(mse_mst_mle_list)
    mle_ok_rmst   <- is.finite(mse_rmst_mle_list)
    mle_ok_wmst   <- is.finite(mse_wmst_mle_list)
    
    # 件数（平均に使った run 数）--- 単独集計（既存の意味を踏襲）
    n_bayes_mst  <- sum(bayes_ok_mst)
    n_bayes_rmst <- sum(bayes_ok_rmst)
    n_bayes_wmst <- sum(bayes_ok_wmst)
    n_mle_mst    <- sum(mle_ok_mst)
    n_mle_rmst   <- sum(mle_ok_rmst)
    n_mle_wmst   <- sum(mle_ok_wmst)
    
    # Coverage 件数
    n_bayes_cov <- sum(is.finite(bayes_coverage_list))
    n_mle_cov   <- sum(is.finite(mle_coverage_list))
    
    # ---------- 共通集合（“相手が NaN の run を除外した場合”） ----------
    # ---------- 共通集合（“相手が NaN の run を除外した場合”） ----------
    # 1) 「MLE が有効」の run に限定して Bayes を評価（かつ Bayes も有限）
    mask_mst_mle_valid   <- mle_ok_mst  & bayes_ok_mst
    mask_rmst_mle_valid  <- mle_ok_rmst & bayes_ok_rmst
    mask_wmst_mle_valid  <- mle_ok_wmst & bayes_ok_wmst
    
    n_bayes_mst_on_mle_valid  <- sum(mask_mst_mle_valid)
    n_bayes_rmst_on_mle_valid <- sum(mask_rmst_mle_valid)
    n_bayes_wmst_on_mle_valid <- sum(mask_wmst_mle_valid)
    
    avg_bayes_mst_on_mle_valid  <- if (n_bayes_mst_on_mle_valid  > 0) mean(mse_mst_list [mask_mst_mle_valid ],  na.rm=TRUE) else NA_real_
    avg_bayes_rmst_on_mle_valid <- if (n_bayes_rmst_on_mle_valid > 0) mean(mse_rmst_list[mask_rmst_mle_valid],  na.rm=TRUE) else NA_real_
    avg_bayes_wmst_on_mle_valid <- if (n_bayes_wmst_on_mle_valid > 0) mean(mse_wmst_list[mask_wmst_mle_valid],  na.rm=TRUE) else NA_real_
    
    # 2) 「Bayes が有効」の run に限定して MLE を評価（かつ MLE も有限）
    mask_mst_bayes_valid   <- bayes_ok_mst  & mle_ok_mst
    mask_rmst_bayes_valid  <- bayes_ok_rmst & mle_ok_rmst
    mask_wmst_bayes_valid  <- bayes_ok_wmst & mle_ok_wmst
    
    n_mle_mst_on_bayes_valid  <- sum(mask_mst_bayes_valid)
    n_mle_rmst_on_bayes_valid <- sum(mask_rmst_bayes_valid)
    n_mle_wmst_on_bayes_valid <- sum(mask_wmst_bayes_valid)
    
    avg_mle_mst_on_bayes_valid  <- if (n_mle_mst_on_bayes_valid  > 0) mean(mse_mst_mle_list [mask_mst_bayes_valid ],  na.rm=TRUE) else NA_real_
    avg_mle_rmst_on_bayes_valid <- if (n_mle_rmst_on_bayes_valid > 0) mean(mse_rmst_mle_list[mask_rmst_bayes_valid],  na.rm=TRUE) else NA_real_
    avg_mle_wmst_on_bayes_valid <- if (n_mle_wmst_on_bayes_valid > 0) mean(mse_wmst_mle_list[mask_wmst_bayes_valid],  na.rm=TRUE) else NA_real_
    
    # ========= 最終集計ファイルに追記：件数と共通集合 =========
    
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
        sprintf("Average MSE(MST)  : %.6f  [used runs: %d/%d]", avg_mst_mle,  n_mle_mst,  N_total),
        sprintf("Average MSE(RMST) : %.6f  [used runs: %d/%d]", avg_rmst_mle, n_mle_rmst, N_total),
        sprintf("Average MSE(WMST) : %.6f  [used runs: %d/%d]", avg_wmst_mle, n_mle_wmst, N_total),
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
        sprintf("Bayes Posterior Predictive Coverage : %.6f  [used runs: %d/%d]", avg_bayes_cov, n_bayes_cov, N_total),
        sprintf("MLE  Predictive Coverage            : %.6f  [used runs: %d/%d]", avg_mle_cov,   n_mle_cov,   N_total),
        "",
        "=== Matched-set Averages ===",
        sprintf("[Bayes | MLE-valid]  MSE(MST)  : %.6f  [runs: %d]", avg_bayes_mst_on_mle_valid,  n_bayes_mst_on_mle_valid),
        sprintf("[Bayes | MLE-valid]  MSE(RMST) : %.6f  [runs: %d]", avg_bayes_rmst_on_mle_valid, n_bayes_rmst_on_mle_valid),
        sprintf("[Bayes | MLE-valid]  MSE(WMST) : %.6f  [runs: %d]", avg_bayes_wmst_on_mle_valid, n_bayes_wmst_on_mle_valid),
        sprintf("[MLE   | Bayes-valid] MSE(MST) : %.6f  [runs: %d]", avg_mle_mst_on_bayes_valid,  n_mle_mst_on_bayes_valid),
        sprintf("[MLE   | Bayes-valid] MSE(RMST): %.6f  [runs: %d]", avg_mle_rmst_on_bayes_valid, n_mle_rmst_on_bayes_valid),
        sprintf("[MLE   | Bayes-valid] MSE(WMST): %.6f  [runs: %d]", avg_mle_wmst_on_bayes_valid, n_mle_wmst_on_bayes_valid)
        
      )
      writeLines(lines, ff)
    }, finally = {
      try(close(ff), silent = TRUE)
    })
    
  }
}

# 終了時 parallel クラスターは未使用
