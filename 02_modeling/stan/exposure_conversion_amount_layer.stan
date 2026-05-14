// =======================================================
// exposure_conversion_amount_3layer.stan
// (Fixed) Row-major alignment + remove duplicate sigma_A in GQ
// =======================================================

data {
  int<lower=1> T;
  int<lower=1> S;
  int<lower=1> m;

  array[T, S] int<lower=0> E;
  array[T, S] int<lower=0> Y;

  // Moran basis
  matrix[S, m] M;

  // Q_M = L_QM * L_QM' (lower cholesky), SPD assumed (jitter outside if needed)
  matrix[m, m] L_QM;

  // covariates (long format: n=(t-1)*S+s, i.e., row-major by (t,s))
  int<lower=1> pE;
  int<lower=1> pC;
  int<lower=1> pA;
  matrix[T*S, pE] X;
  matrix[T*S, pC] Z;
  matrix[T*S, pA] W;

  // Amount observed subset (ragged)
  int<lower=0> N_A;                          // number of observed mean-amount cells
  array[N_A] int<lower=1, upper=T*S> idx_A;  // long index n=(t-1)*S+s (row-major)
  vector<lower=0>[N_A] Abar_obs;             // mean amount (positive), only when Y>0 (and observed)
  // array[N_A] int<lower=1> Y_for_A;           // NEW: corresponding Y count for each Abar_obs
  
  // hyper: tau priors (rate parameterization)
  real<lower=0> a_tauE;
  real<lower=0> b_tauE;
  real<lower=0> a_tauC;
  real<lower=0> b_tauC;
  real<lower=0> a_tauA;
  real<lower=0> b_tauA;

  // AR(1) phi priors (truncated by parameter bounds)
  real<lower=0> sigma_phiE;
  real<lower=0> sigma_phiC;
  real<lower=0> sigma_phiA;

  // kappa prior (exposure dispersion)
  real mu_kappaE;
  real<lower=0> sigma_kappaE;

  // beta priors
  vector[pE] mu_betaE;
  matrix[pE, pE] L_Sigma_betaE;

  vector[pC] mu_betaC;
  matrix[pC, pC] L_Sigma_betaC;

  vector[pA] mu_betaA;
  matrix[pA, pA] L_Sigma_betaA;

  // amount noise precision prior: tau0A = 1/sigma_A^2
  real<lower=0> a0A;
  real<lower=0> b0A;
}

transformed data {
  int N = T * S;
  array[N] int E_vec;
  array[N] int Y_vec;

  // Row-major: (t=1..T, s=1..S) => n=(t-1)*S+s
  {
    int n = 1;
    for (t in 1:T) {
      for (s in 1:S) {
        E_vec[n] = E[t, s];
        Y_vec[n] = Y[t, s];
        n += 1;
      }
    }
  }
}

parameters {
  vector[T*S] vA_raw;        // iid shock (non-centered)
  real<lower=0> tau_vA;      // precision of iid shock
  real<lower=2> nu_A;   // Student-t df for amount layer (log-scale)

  // regression
  vector[pE] beta_E;
  vector[pC] beta_C;
  vector[pA] beta_A;

  // NB dispersion
  real<lower=0> kappa_E;

  // state precisions
  real<lower=0> tau_E;
  real<lower=0> tau_C;
  real<lower=0> tau_A;

  // AR(1) parameters
  real<lower=-1, upper=1> phi_E;
  real<lower=-1, upper=1> phi_C;
  real<lower=-1, upper=1> phi_A;

  // amount noise precision tau0A = 1/sigma_A^2
  real<lower=0> tau0A;

  // non-centered latent shocks: z_t ~ N(0, I_m)
  matrix[T, m] zE;
  matrix[T, m] zC;
  matrix[T, m] zA;
}

transformed parameters {
  // innovations eta_t and states delta_t (both T x m)
  matrix[T, m] eta_E;
  matrix[T, m] eta_C;
  matrix[T, m] eta_A;

  matrix[T, m] delta_E;
  matrix[T, m] delta_C;
  matrix[T, m] delta_A;

  // spatial fields (T x S)
  matrix[T, S] u_E;
  matrix[T, S] u_C;
  matrix[T, S] u_A;

  // linear predictors (vectorized; row-major aligned)
  vector[T*S] eta_lin_E;
  vector[T*S] eta_lin_C;
  vector[T*S] mu_lin_A;

  // amount sd
  real<lower=0> sigma_A;
  sigma_A = inv_sqrt(tau0A);

  // --- build innovations from z via (tau Q_M)^{-1/2} ---
  // If Q_M = L L', then Q_M^{-1/2} * z = L^{-1} z
  for (t in 1:T) {
    vector[m] tmpE = mdivide_left_tri_low(L_QM, (zE[t])');
    vector[m] tmpC = mdivide_left_tri_low(L_QM, (zC[t])');
    vector[m] tmpA = mdivide_left_tri_low(L_QM, (zA[t])');
    eta_E[t] = (tmpE / sqrt(tau_E))';
    eta_C[t] = (tmpC / sqrt(tau_C))';
    eta_A[t] = (tmpA / sqrt(tau_A))';
  }

  // --- AR(1) recursion with initial term included: delta_1 = eta_1 ---
  delta_E[1] = eta_E[1];
  delta_C[1] = eta_C[1];
  delta_A[1] = eta_A[1];
  for (t in 2:T) {
    delta_E[t] = phi_E * delta_E[t-1] + eta_E[t];
    delta_C[t] = phi_C * delta_C[t-1] + eta_C[t];
    delta_A[t] = phi_A * delta_A[t-1] + eta_A[t];
  }

  // --- map to spatial fields: u_t = M * delta_t ---
  u_E = delta_E * M';
  u_C = delta_C * M';
  u_A = delta_A * M';

  // ---------------------------------------------------
  // IMPORTANT FIX:
  // E_vec/Y_vec and X/Z/W long are row-major (t then s).
  // Stan's to_vector(matrix) is column-major, so transpose
  // before to_vector to match row-major.
  // ---------------------------------------------------
  eta_lin_E = X * beta_E + to_vector(u_E');
  eta_lin_C = Z * beta_C + to_vector(u_C');
  // mu_lin_A  = W * beta_A + to_vector(u_A');
  
  //test
  vector[T*S] vA;
  vA = vA_raw / sqrt(tau_vA);
  mu_lin_A  = W * beta_A + to_vector(u_A') + vA;   // <= 기존에 + vA만 추가
}

model {
  to_vector(vA_raw) ~ normal(0, 1);

  // 과적합 OK면 tau_vA를 작게(=sigma_v 크게) 허용하도록 prior를 매우 느슨하게
  tau_vA ~ gamma(0.2, 0.2);   // 평균 1, heavy-tail (sigma_v 커질 수 있음)
  // 더 과감하게:
  // tau_vA ~ gamma(0.3, 0.3);

  nu_A ~ gamma(2, 0.5);   // mean 20, tail 허용
  // -----------------------
  // Priors
  // -----------------------
  tau_E ~ gamma(a_tauE, b_tauE);
  tau_C ~ gamma(a_tauC, b_tauC);
  tau_A ~ gamma(a_tauA, b_tauA);

  // truncated to (-1,1) by parameter bounds
  phi_E ~ normal(0, sigma_phiE);
  phi_C ~ normal(0, sigma_phiC);
  phi_A ~ normal(0, sigma_phiA);

  kappa_E ~ lognormal(mu_kappaE, sigma_kappaE);

  beta_E ~ multi_normal_cholesky(mu_betaE, L_Sigma_betaE);
  beta_C ~ multi_normal_cholesky(mu_betaC, L_Sigma_betaC);
  beta_A ~ multi_normal_cholesky(mu_betaA, L_Sigma_betaA);

  // amount noise precision prior (sigma_A^2 = 1/tau0A)
  tau0A ~ gamma(a0A, b0A);

  // non-centered shocks
  to_vector(zE) ~ normal(0, 1);
  to_vector(zC) ~ normal(0, 1);
  to_vector(zA) ~ normal(0, 1);

  // -----------------------
  // Likelihood
  // -----------------------
  for (n in 1:(T*S)) {
    E_vec[n] ~ neg_binomial_2_log(eta_lin_E[n], kappa_E);
    Y_vec[n] ~ binomial_logit(E_vec[n], eta_lin_C[n]);
  }

  // Amount likelihood only where observed
  // if (N_A > 0) {
  //   for (i in 1:N_A) {
  //     int n = idx_A[i];
  //     Abar_obs[i] ~ lognormal(mu_lin_A[n], sigma_A);
  //   }
  // }
  // if (N_A > 0) {
  //   for (i in 1:N_A) {
  //     int n = idx_A[i];
  //     Abar_obs[i] ~ lognormal(mu_lin_A[n], sigma_A / sqrt(Y_for_A[i]));
  //   }
  // }
  // if (N_A > 0) {
  //   for (i in 1:N_A) {
  //     int n = idx_A[i];
  //     int y = max(1, Y_vec[n]);                 // 대응 결제건수
  //     target += student_t_lpdf(log(Abar_obs[i]) | nu_A,
  //                              mu_lin_A[n],
  //                              sigma_A / sqrt(y));
  //   }
  // }
  if (N_A > 0) {
    for (i in 1:N_A) {
      int n = idx_A[i];
      int y = max(1, Y_vec[n]);
      target += student_t_lpdf(log(Abar_obs[i]) | nu_A,
                              log(y) + mu_lin_A[n],
                              sigma_A);
    }
  }

}



generated quantities {
  vector[T*S] lambda = exp(eta_lin_E);
  vector[T*S] p      = inv_logit(eta_lin_C);

  // NOTE: sigma_A already exists in transformed parameters; do NOT redeclare here.

  vector[T*S] log_lik_E;
  vector[T*S] log_lik_Y;
  vector[N_A] log_lik_A;

  for (n in 1:(T*S)) {
    log_lik_E[n] = neg_binomial_2_log_lpmf(E_vec[n] | eta_lin_E[n], kappa_E);
    log_lik_Y[n] = binomial_logit_lpmf(Y_vec[n] | E_vec[n], eta_lin_C[n]);
  }

  // if (N_A > 0) {
  //   for (i in 1:N_A) {
  //     int n = idx_A[i];
  //     log_lik_A[i] = lognormal_lpdf(Abar_obs[i] | mu_lin_A[n], sigma_A);
  //   }
  // }
  // if (N_A > 0) {
  //   for (i in 1:N_A) {
  //     int n = idx_A[i];
  //     log_lik_A[i] = lognormal_lpdf(Abar_obs[i] | mu_lin_A[n], sigma_A / sqrt(Y_for_A[i]));
  //   }
  // }
  // if (N_A > 0) {
  //   for (i in 1:N_A) {
  //     int n = idx_A[i];
  //     int y = max(1, Y_vec[n]);
  //     log_lik_A[i] = student_t_lpdf(log(Abar_obs[i]) | nu_A,
  //                                   mu_lin_A[n],
  //                                   sigma_A / sqrt(y));
  //   }
  // }
  if (N_A > 0) {
    for (i in 1:N_A) {
      int n = idx_A[i];
      int y = max(1, Y_vec[n]);
      //log_lik_A[i] = normal_lpdf(log(Abar_obs[i]) | log(y) + mu_lin_A[n], sigma_A);
      // 또는:
      // log_lik_A[i] = lognormal_lpdf(Abar_obs[i] | log(y) + mu_lin_A[n], sigma_A);
      log_lik_A[i] = student_t_lpdf(log(Abar_obs[i]) | nu_A, log(y) + mu_lin_A[n], sigma_A);
    }
  }

}
