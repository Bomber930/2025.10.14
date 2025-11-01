functions {
  // Weibull rate parameterization: S(t) = exp(-lambda * t^alpha)
  real weibull_surv(real t, real alpha, real lambda_r) {
    if (t <= 0) return 1.0;
    return exp( - lambda_r * pow(t, alpha) );
  }

  real weibull_logpdf_exact(real t, real alpha, real lambda_r) {
    if (t <= 0) return negative_infinity();
    return log(alpha) + log(lambda_r) + (alpha - 1) * log(t) - lambda_r * pow(t, alpha);
  }

  // ---- PC prior for alpha (same as Python) ----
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
    if (alpha <= 1e-8) return negative_infinity();
    {
      real kld = kld2_alpha(alpha);
      if (is_nan(kld) || is_inf(kld) || kld <= 0) return negative_infinity();
      real d = sqrt(2.0 * kld);
      real kld_d1 = kld2_prime_alpha(alpha);
      if (is_nan(kld_d1) || is_inf(kld_d1) || kld_d1 == 0) return negative_infinity();
      return log(theta) - theta * d + log(abs(kld_d1)) - log(d);
    }
  }
}

data {
  int<lower=1> N;
  array[N] int<lower=0, upper=1> delta;  // 1: exact, 0: interval/right
  vector<lower=0>[N] L;
  vector<lower=0>[N] R;

  real<lower=0> tau;
  real<lower=0> tau1;
  real<lower=0> tau2;

  real<lower=0> theta_alpha;
}

parameters {
  real<lower=1e-8> alpha;
  real<lower=1e-8> lambda_r;
}

model {
  // Priors
  target += log_pc_prior_alpha(alpha, theta_alpha);
  target += 2 * student_t_lpdf(lambda_r | 4, 0, 1);

  // Likelihood
  for (i in 1:N) {
    if (delta[i] == 1) {
      target += weibull_logpdf_exact(L[i], alpha, lambda_r);
    } else {
      real SL = weibull_surv(L[i], alpha, lambda_r);
      real SR = weibull_surv(R[i], alpha, lambda_r);
      target += log( fmax(SL - SR, 1e-300) );
    }
  }
}

generated quantities {
  // One posterior predictive draw of T
  real<lower=0> T_new;
  {
    real U = uniform_rng(0, 1);
    T_new = pow(lambda_r, -1.0/alpha) * pow(-log(U), 1.0/alpha);
  }

  // Metrics at current draw: MST only (closed form).
  real MST_draw;
  {
    MST_draw = pow(lambda_r, -1.0/alpha) * tgamma(1 + 1.0/alpha);
  }
}
