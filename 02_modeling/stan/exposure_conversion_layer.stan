data {
  int<lower=1> T;
  int<lower=1> S;
  int<lower=1> m;

  array[T, S] int<lower=0> E;
  array[T, S] int<lower=0> Y;

  matrix[S, m] M;

  // Q_M = L_QM * L_QM' (lower cholesky), SPD assumed (jitter outside if needed)
  matrix[m, m] L_QM;

  int<lower=1> pE;
  int<lower=1> pC;
  matrix[T*S, pE] X;
  matrix[T*S, pC] Z;

  // hyper
  real<lower=0> a_tauE;
  real<lower=0> b_tauE;   // rate
  real<lower=0> a_tauC;
  real<lower=0> b_tauC;   // rate

  real<lower=0> sigma_phiE;
  real<lower=0> sigma_phiC;

  real mu_kappaE;
  real<lower=0> sigma_kappaE;

  vector[pE] mu_betaE;
  matrix[pE, pE] L_Sigma_betaE;

  vector[pC] mu_betaC;
  matrix[pC, pC] L_Sigma_betaC;
}

transformed data {
  int N = T * S;
  array[N] int E_vec;
  array[N] int Y_vec;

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
  vector[pE] beta_E;
  vector[pC] beta_C;
  real<lower=0> kappa_E;

  real<lower=0> tau_E;
  real<lower=0> tau_C;

  real<lower=-1, upper=1> phi_E;
  real<lower=-1, upper=1> phi_C;

  // non-centered latent shocks: z_t ~ N(0, I_m)
  matrix[T, m] zE;
  matrix[T, m] zC;
}

transformed parameters {
  // innovations eta_t and states delta_t (both T x m)
  matrix[T, m] eta_E;
  matrix[T, m] eta_C;
  matrix[T, m] delta_E;
  matrix[T, m] delta_C;

  // spatial fields (T x S)
  matrix[T, S] u_E;
  matrix[T, S] u_C;

  // linear predictors (vectorized)
  vector[T*S] eta_lin_E;
  vector[T*S] eta_lin_C;

  // --- build innovations from z via (tau Q_M)^{-1/2} ---
  // If Q_M = L L', then Q_M^{-1/2} * z = L^{-1} z
  for (t in 1:T) {
    vector[m] tmpE = mdivide_left_tri_low(L_QM, (zE[t])');  // tmpE = L_QM^{-1} * zE_row'
    vector[m] tmpC = mdivide_left_tri_low(L_QM, (zC[t])');  // tmpC = L_QM^{-1} * zC_row'
    eta_E[t] = (tmpE / sqrt(tau_E))';                       // row_vector[m]
    eta_C[t] = (tmpC / sqrt(tau_C))';
  }

  // --- AR(1) recursion with initial term included: delta_1 = eta_1 ---
  delta_E[1] = eta_E[1];
  delta_C[1] = eta_C[1];
  for (t in 2:T) {
    delta_E[t] = phi_E * delta_E[t-1] + eta_E[t];
    delta_C[t] = phi_C * delta_C[t-1] + eta_C[t];
  }

  // --- map to spatial fields: u_t = M * delta_t ---
  // delta (T x m), M' (m x S) => u (T x S)
  u_E = delta_E * M';
  u_C = delta_C * M';

  // vectorize and add covariates
  eta_lin_E = X * beta_E + to_vector(u_E);
  eta_lin_C = Z * beta_C + to_vector(u_C);
}

model {
  // -----------------------
  // Priors
  // -----------------------
  tau_E ~ gamma(a_tauE, b_tauE);
  tau_C ~ gamma(a_tauC, b_tauC);

  // truncated normal on (-1,1): same note as before (unnormalized vs normalized)
  phi_E ~ normal(0, sigma_phiE);
  phi_C ~ normal(0, sigma_phiC);
  // exact normalization (optional):
  // target += -log_diff_exp(normal_lcdf(1 | 0, sigma_phiE), normal_lcdf(-1 | 0, sigma_phiE));
  // target += -log_diff_exp(normal_lcdf(1 | 0, sigma_phiC), normal_lcdf(-1 | 0, sigma_phiC));

  kappa_E ~ lognormal(mu_kappaE, sigma_kappaE);

  beta_E ~ multi_normal_cholesky(mu_betaE, L_Sigma_betaE);
  beta_C ~ multi_normal_cholesky(mu_betaC, L_Sigma_betaC);

  // non-centered shocks
  to_vector(zE) ~ normal(0, 1);
  to_vector(zC) ~ normal(0, 1);

  // -----------------------
  // Likelihood
  // -----------------------
  for (n in 1:(T*S)) {
    E_vec[n] ~ neg_binomial_2_log(eta_lin_E[n], kappa_E);
    Y_vec[n] ~ binomial_logit(E_vec[n], eta_lin_C[n]);
  }
}

generated quantities {
  vector[T*S] lambda = exp(eta_lin_E);
  vector[T*S] p      = inv_logit(eta_lin_C);

  vector[T*S] log_lik_E;
  vector[T*S] log_lik_Y;

  for (n in 1:(T*S)) {
    log_lik_E[n] = neg_binomial_2_log_lpmf(E_vec[n] | eta_lin_E[n], kappa_E);
    log_lik_Y[n] = binomial_logit_lpmf(Y_vec[n] | E_vec[n], eta_lin_C[n]);
  }
}
