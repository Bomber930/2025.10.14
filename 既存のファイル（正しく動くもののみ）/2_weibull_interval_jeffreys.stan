functions {
  // --- Weibull (alpha, lambda_rate) ---
  // S(t) = exp( - lambda * t^alpha ),  t>0;  S(t)=1 for t<=0
  real weibull_surv(real t, real alpha, real lambda_r) {
    if (t <= 0) return 1.0;
    return exp( - lambda_r * pow(t, alpha) );
  }

  // log f(t) for exact observation
  real weibull_logpdf_exact(real t, real alpha, real lambda_r) {
    // f(t) = alpha * lambda * t^(alpha-1) * exp(-lambda * t^alpha)
    // (= alpha + log(lambda) + (alpha-1)log t - lambda t^alpha )
    if (t <= 0) return negative_infinity();
    return log(alpha) + log(lambda_r) + (alpha - 1) * log(t) - lambda_r * pow(t, alpha);
  }

  // ---------- PC prior for alpha (from user's Python code) ----------
  // NOTE: user's code calls this "Jeffreys" but implements a PC-style prior.
  //   log pi(alpha) = log(theta) - theta * d + log|d d/dalpha| - log(d),
  //   where d = sqrt(2*KLD2(alpha)), KLD2 as in their implementation.
  real kld2_alpha(real alpha) {
    real EULER_GAMMA = 0.5772156649015328606065;
    real g = tgamma(1.0 / alpha);
    return ( EULER_GAMMA - alpha * (1 + EULER_GAMMA) + g + alpha * log(alpha) ) / alpha;
  }
  real kld2_prime_alpha(real alpha) {
    real EULER_GAMMA = 0.5772156649015328606065;
    real g   = tgamma(1.0 / alpha);
    real psi = digamma(1.0 / alpha);
    real num = ( EULER_GAMMA - alpha * (1 + EULER_GAMMA) + g + alpha * log(alpha) );
    real d_g = - g * psi / square(alpha);
    real d_num = -(1 + EULER_GAMMA) + d_g + (log(alpha) + 1.0);
    return (alpha * d_num - num) / square(alpha);
  }
  real log_pc_prior_alpha(real alpha, real theta) {
    if (alpha <= 1e-15) return negative_infinity();
    {
      real kld = kld2_alpha(alpha);
      if (is_nan(kld) || is_inf(kld) || kld <= 0) return negative_infinity();
      real d = sqrt(2.0 * kld);
      real kld_d1 = kld2_prime_alpha(alpha);
      if (is_nan(kld_d1) || is_inf(kld_d1) || kld_d1 == 0) return negative_infinity();
      return log(theta) - theta * d + log(abs(kld_d1)) - log(d);
    }
  }

  // For RMST/WMST numerical integral in generated quantities (simple Riemann)
  real surv_integral(real alpha, real lambda_r, real lo, real up, int steps) {
    if (up <= lo) return 0;
    real h = (up - lo) / steps;
    real acc = 0;
    for (s in 1:steps) {
      real tmid = lo + (s - 0.5) * h;
      acc += weibull_surv(tmid, alpha, lambda_r);
    }
    return acc * h;
  }
}

data {
  int<lower=1> N;
  array[N] int<lower=0, upper=1> delta;  // 1: exact, 0: interval/right
  vector<lower=0>[N] L;
  vector<lower=0>[N] R;                  // right-censor if very large (e.g., 1e20)

  // truth & settings (for metrics output parity with Python)
  real<lower=0> tau;
  real<lower=0> tau1;
  real<lower=0> tau2;

  // prior hyper for alpha's PC prior (theta=5 in user's code)
  real<lower=0> theta_alpha;

  // steps for numeric integration in generated quantities
  int<lower=10> integ_steps;
}

parameters {
  real<lower=1e-15> alpha;
  real<lower=1e-15> lambda_r;   // rate parameter
}

model {
  // ----- Priors (exactly mirroring user's Python) -----
  // alpha: PC prior log-density added directly
  target += log_pc_prior_alpha(alpha, theta_alpha);

  // lambda: user's Python uses "2 * t.logpdf(l, df=4, 0, 1)"  (heavy-tailed)
  // we reproduce the same by adding twice the student_t log density:
  target += 2 * student_t_lpdf(lambda_r | 4, 0, 1);

  // ----- Likelihood -----
  for (i in 1:N) {
    if (delta[i] == 1) {
      target += weibull_logpdf_exact(L[i], alpha, lambda_r); // T = L = R
    } else {
      // interval/right: log( S(L) - S(R) )
      real SL = weibull_surv(L[i], alpha, lambda_r);
      real SR = weibull_surv(R[i], alpha, lambda_r);
      target += log( fmax(SL - SR, 1e-300) ); // guard
    }
  }
}

generated quantities {
  // Posterior predictive T_new  (one draw per iteration; R side will resample as in Python)
  real<lower=0> T_new;
  {
    // inverse CDF method: U~U(0,1), T = (lambda^(-1/alpha)) * (-log U)^(1/alpha)
    real U = uniform_rng(0, 1);
    T_new = pow(lambda_r, -1.0/alpha) * pow(-log(U), 1.0/alpha);
  }

  // Metrics at current draw
  real MST_draw;   // E[T] = lambda^(-1/alpha) * Gamma(1+1/alpha)
  real RMST_draw;
  real WMST_draw;
  {
    MST_draw = pow(lambda_r, -1.0/alpha) * tgamma(1 + 1.0/alpha);
    RMST_draw = surv_integral(alpha, lambda_r, 0, tau , integ_steps);
    WMST_draw = surv_integral(alpha, lambda_r, tau1, tau2, integ_steps);
  }
}
