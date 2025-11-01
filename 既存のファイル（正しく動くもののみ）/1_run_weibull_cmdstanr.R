# ---- run_weibull_cmdstan.R ----
# 再現元：7_Weibull_PCprior&HalfT_PDFChange.py（構造・命名・計算手順を忠実再現）
# 乱数は一致しませんが、処理・出力仕様は一致させています。
# Source: :contentReference[oaicite:6]{index=6}

library(cmdstanr)
library(posterior)
library(parallel)
library(ggplot2)
library(matrixStats)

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
    full_observation = "strong_event_control" # 既定値はPython実装と同一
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
    
    # 強制厳密観測
    delta[forced] <- 1; L[forced] <- T_true[forced]; R[forced] <- T_true[forced]
    
    # 通常処理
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
  
  # 通常モード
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
  # 階段近似のための実証的S(t)
  sorted_t <- sort(T_post)
  m <- length(sorted_t)
  surv_emp <- (m - seq_len(m))/m
  ext_t <- c(0, sorted_t, tail(sorted_t,1)+1)
  ext_s <- c(1.0, surv_emp, 0.0)
  # 台形法
  MST_emp <- sum( (ext_s[-1] + ext_s[-length(ext_s)])/2 * diff(ext_t) )
  # 区間積分
  empirical_integral <- function(tval, sval, lo, up) {
    if (up <= lo) return(0)
    # R側はステップ（右連続）近似：単純区分求積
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

# ---------- 1) 設定（Pythonのmainを踏襲） ----------
base_dir <- "C:\\Users\\0ne09\\OneDrive\\デスクトップ\\研究\\Rプログラム\\2025.10.14\\Results_PC_theta=5.0&HalfT_1e-15_seed0_PDFch"
param_list <- list(
  list(alpha_true=1.1962143884028782, lambda_true=0.025842332872468617, tau=24, tau1=0.5754, tau2=24)
  # 他の設定を足すならここに追加
)
n_values <- c(20) #テストで300にする。元々20。
K_values <- c(18)
l_values <- c(2.0)
p_exact_values <- c(0.5)
p_dropout_candidates <- list(c(0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.1,0.2))
runs <- 100L

# Stanモデルの準備
stan_file <- file.path(dirname(sys.frame(1)$ofile %||% "."), "weibull_interval_jeffreys.stan")
mod <- cmdstan_model(stan_file)

# Windows並列（PSOCK）
n_cores <- min(detectCores(), 14L)
# cl <- makeCluster(n_cores)  # ← 未使用のため一時停止（接続警告の原因回避）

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
    
    # 収集用（Pythonと同名）
    accum_mst <- 0; accum_rmst <- 0; accum_wmst <- 0
    mse_mst_list <- c(); mse_rmst_list <- c(); mse_wmst_list <- c()
    
    accum_mst_dist <- 0; accum_rmst_dist <- 0; accum_wmst_dist <- 0
    mse_mst_dist_list <- c(); mse_rmst_dist_list <- c(); mse_wmst_dist_list <- c()
    
    accum_mst_dist_med <- 0; accum_rmst_dist_med <- 0; accum_wmst_dist_med <- 0
    mse_mst_dist_med_list <- c(); mse_rmst_dist_med_list <- c(); mse_wmst_dist_med_list <- c()
    
    alpha_mean_vals <- c(); alpha_med_vals <- c()
    lambda_mean_vals <- c(); lambda_med_vals <- c()
    
    # coverage
    n_test_data_for_coverage <- 100L
    bayes_coverage_list <- c(); mle_coverage_list <- c() # MLEカバレッジは後で（必要なら）移植
    bayes_pred_mean_list <- c(); bayes_pred_mse_list <- c()
    mle_pred_mean_list <- c(); mle_pred_mse_list <- c()
    
    # --- 各 run ---
    for (run_number in seq_len(runs)) {
      set.seed(run_number)  # 再現性（Pythonと同じseed=0固定ではないがrun基準で固定）
      
      dd <- generate_weibull_interval_censored_data(
        n_val, pp$alpha_true, pp$lambda_true, K, l, p_drop, p_ex,
        full_observation = "None"  # Pythonの同行に合わせる
      )
      delta <- dd$delta; L_i <- dd$L; R_i <- dd$R; T_true <- dd$T_true
      
      save_sample_data(out_dir, run_number, delta, L_i, R_i, T_true)
      T_test <- generate_test_data_weibull(pp$alpha_true, pp$lambda_true, n_test_data_for_coverage)
      
      # Stanデータ
      stan_data <- list(
        N = n_val,
        delta = as.integer(delta),
        L = as.vector(L_i),
        R = as.vector(R_i),
        tau = pp$tau,
        tau1 = pp$tau1,
        tau2 = pp$tau2,
        theta_alpha = 5.0,      # Python実装と同じ
        integ_steps = 400       # 数値積分の細かさ（精度・速度のトレードオフ）
      )
      init_fun <- function() list(alpha = 1.5, lambda_r = 0.03) #初期値を与えている。
      
      fit <- mod$sample(
        data = stan_data,
        chains = 4, parallel_chains = min(4, n_cores),
        iter_warmup = 1000, iter_sampling = 1000, refresh = 0,
        adapt_delta = 0.99, max_treedepth = 12,
        init = init_fun
      )
      
      dr <- as_draws_df(fit$draws())
      
      # 事後パラメータ列
      alpha_s <- dr$alpha; lambda_s <- dr$lambda_r
      
      # 直接メトリクス
      mm <- metrics_from_param_samples(alpha_s, lambda_s, pp$tau, pp$tau1, pp$tau2)
      MST_sum <- mm$MST_sum; RMST_sum <- mm$RMST_sum; WMST_sum <- mm$WMST_sum
      
      # posterior-mean 二乗誤差
      mse_mst_dist <- (MST_sum$mean  - MST_true)^2
      mse_rmst_dist <- (RMST_sum$mean - RMST_true)^2
      mse_wmst_dist <- (WMST_sum$mean - WMST_true)^2
      mse_mst_dist_list <- c(mse_mst_dist_list, mse_mst_dist)
      mse_rmst_dist_list <- c(mse_rmst_dist_list, mse_rmst_dist)
      mse_wmst_dist_list <- c(mse_wmst_dist_list, mse_wmst_dist)
      accum_mst_dist <- accum_mst_dist + mse_mst_dist
      accum_rmst_dist <- accum_rmst_dist + mse_rmst_dist
      accum_wmst_dist <- accum_wmst_dist + mse_wmst_dist
      
      # posterior-median 二乗誤差
      mse_mst_dist_med  <- (MST_sum$median  - MST_true)^2
      mse_rmst_dist_med <- (RMST_sum$median - RMST_true)^2
      mse_wmst_dist_med <- (WMST_sum$median - WMST_true)^2
      mse_mst_dist_med_list <- c(mse_mst_dist_med_list, mse_mst_dist_med)
      mse_rmst_dist_med_list <- c(mse_rmst_dist_med_list, mse_rmst_dist_med)
      mse_wmst_dist_med_list <- c(mse_wmst_dist_med_list, mse_wmst_dist_med)
      accum_mst_dist_med <- accum_mst_dist_med + mse_mst_dist_med
      accum_rmst_dist_med <- accum_rmst_dist_med + mse_rmst_dist_med
      accum_wmst_dist_med <- accum_wmst_dist_med + mse_wmst_dist_med
      
      # 事後予測（StanのT_new列でも可・ここではPython同様に再サンプリング）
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
      
      # Posterior Predictive MSE（階段近似）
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
      
      # 事後パラメータ要約
      a_mean <- mean(alpha_s); a_med <- median(alpha_s)
      l_mean <- mean(lambda_s); l_med <- median(lambda_s)
      alpha_mean_vals <- c(alpha_mean_vals, a_mean); alpha_med_vals <- c(alpha_med_vals, a_med)
      lambda_mean_vals <- c(lambda_mean_vals, l_mean); lambda_med_vals <- c(lambda_med_vals, l_med)
      
      # --- per-run の結果ファイル ---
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
        
        # 事後予測の平均/MSE（Python同等の指標）
        bayes_pred_mean <- mean(T_post_pred)
        bayes_pred_mse  <- mean( (bayes_pred_mean - T_test)^2 )
        bayes_pred_mean_list <- c(bayes_pred_mean_list, bayes_pred_mean)
        bayes_pred_mse_list  <- c(bayes_pred_mse_list,  bayes_pred_mse)
        print_and_save("\n=== Bayes Posterior Predictive Mean and MSE ===", fh)
        print_and_save(sprintf("Posterior Predictive Mean : %.6f", bayes_pred_mean), fh)
        print_and_save(sprintf("Predictive MSE vs Test Data: %.6f", bayes_pred_mse), fh)
      }, finally = {
        try(close(fh), silent = TRUE)
      })
    } # runs
    
    # 箱ひげ図（Pythonの save_boxplot と同様）
    bp_dir <- file.path(out_dir, "boxplots")
    dir.create(bp_dir, showWarnings = FALSE)
    
    # alpha/lambda の事後平均/中央値推定値（trueライン付き）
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
    
    # Jeffreys posterior-mean/median のMSE分布 5数要約
    mst_5num_dist <- five_num_summary(mse_mst_dist_list)
    rmst_5num_dist <- five_num_summary(mse_rmst_dist_list)
    wmst_5num_dist <- five_num_summary(mse_wmst_dist_list)
    
    mst_5num_dist_med <- five_num_summary(mse_mst_dist_med_list)
    rmst_5num_dist_med <- five_num_summary(mse_rmst_dist_med_list)
    wmst_5num_dist_med <- five_num_summary(mse_wmst_dist_med_list)
    
    avg_mst <- accum_mst / runs
    avg_rmst <- accum_rmst / runs
    avg_wmst <- accum_wmst / runs
    
    avg_mst_dist <- accum_mst_dist / runs
    avg_rmst_dist <- accum_rmst_dist / runs
    avg_wmst_dist <- accum_wmst_dist / runs
    
    avg_mst_dist_med <- accum_mst_dist_med / runs
    avg_rmst_dist_med <- accum_rmst_dist_med / runs
    avg_wmst_dist_med <- accum_wmst_dist_med / runs
    
    # 最終集計ファイル
    final_file <- file.path(out_dir, "final_average_MSE.txt")
    ff <- file(final_file, "w", encoding="UTF-8")
    tryCatch({
      msg <- sprintf(
        paste0(
          "=== Average of MSE over %d runs ===\n",
          "Weibull: alpha_true=%s, lambda_true=%s\n",
          "n=%d, K=%d, l=%s, p_exact=%s, p_drop=%s\n",
          "tau=%s, tau1=%s, tau2=%s\n\n",
          "=== Jeffreys MSE ===\n",
          "Average MSE(MST)  : %.6f\n",
          "Average MSE(RMST) : %.6f\n",
          "Average MSE(WMST) : %.6f\n",
          "--- Five-number summary (Jeffreys) ---\n",
          "MST  -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f\n",
          "RMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f\n",
          "WMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f\n\n",
          "=== Jeffreys posterior-mean MSE (direct metrics) ===\n",
          "Average MSE(MST)  : %.6f\n",
          "Average MSE(RMST) : %.6f\n",
          "Average MSE(WMST) : %.6f\n",
          "--- Five-number summary (posterior-mean) ---\n",
          "MST  -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f\n",
          "RMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f\n",
          "WMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f\n\n",
          "=== Jeffreys posterior-median MSE (direct metrics) ===\n",
          "Average MSE(MST)  : %.6f\n",
          "Average MSE(RMST) : %.6f\n",
          "Average MSE(WMST) : %.6f\n",
          "--- Five-number summary (posterior-median) ---\n",
          "MST  -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f\n",
          "RMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f\n",
          "WMST -> min=%.6f, 25%%=%.6f, median=%.6f, 75%%=%.6f, max=%.6f\n\n",
          "=== Average Prediction Interval Coverage (95%%) over %d runs ===\n",
          "Bayes Posterior Predictive Coverage : %.6f\n"
        ),
        runs, pp$alpha_true, pp$lambda_true,
        n_val, K, l, p_ex, paste(p_drop, collapse=","), pp$tau, pp$tau1, pp$tau2,
        avg_mst, avg_rmst, avg_wmst,
        mst_5num_dist[1], mst_5num_dist[2], mst_5num_dist[3], mst_5num_dist[4], mst_5num_dist[5],
        rmst_5num_dist[1], rmst_5num_dist[2], rmst_5num_dist[3], rmst_5num_dist[4], rmst_5num_dist[5],
        wmst_5num_dist[1], wmst_5num_dist[2], wmst_5num_dist[3], wmst_5num_dist[4], wmst_5num_dist[5],
        avg_mst_dist, avg_rmst_dist, avg_wmst_dist,
        five_num_summary(mse_mst_dist_list)[1], five_num_summary(mse_mst_dist_list)[2], five_num_summary(mse_mst_dist_list)[3], five_num_summary(mse_mst_dist_list)[4], five_num_summary(mse_mst_dist_list)[5],
        five_num_summary(mse_rmst_dist_list)[1], five_num_summary(mse_rmst_dist_list)[2], five_num_summary(mse_rmst_dist_list)[3], five_num_summary(mse_rmst_dist_list)[4], five_num_summary(mse_rmst_dist_list)[5],
        five_num_summary(mse_wmst_dist_list)[1], five_num_summary(mse_wmst_dist_list)[2], five_num_summary(mse_wmst_dist_list)[3], five_num_summary(mse_wmst_dist_list)[4], five_num_summary(mse_wmst_dist_list)[5],
        avg_mst_dist_med, avg_rmst_dist_med, avg_wmst_dist_med,
        five_num_summary(mse_mst_dist_med_list)[1], five_num_summary(mse_mst_dist_med_list)[2], five_num_summary(mse_mst_dist_med_list)[3], five_num_summary(mse_mst_dist_med_list)[4], five_num_summary(mse_mst_dist_med_list)[5],
        five_num_summary(mse_rmst_dist_med_list)[1], five_num_summary(mse_rmst_dist_med_list)[2], five_num_summary(mse_rmst_dist_med_list)[3], five_num_summary(mse_rmst_dist_med_list)[4], five_num_summary(mse_rmst_dist_med_list)[5],
        five_num_summary(mse_wmst_dist_med_list)[1], five_num_summary(mse_wmst_dist_med_list)[2], five_num_summary(mse_wmst_dist_med_list)[3], five_num_summary(mse_wmst_dist_med_list)[4], five_num_summary(mse_wmst_dist_med_list)[5],
        runs, mean(bayes_coverage_list, na.rm=TRUE)
      )
      writeLines(msg, ff)
    }, finally = {
      try(close(ff), silent = TRUE)
    })
  }
}

# 終了時：stopCluster(cl)
# try(stopCluster(cl), silent = TRUE)
