// =======================================================
// total_field_only.stan
// -------------------------------------------------------
// Total-field model: directly models TOTAL payment amount
// (no decomposition into count * unit amount).
//
// Row-major indexing convention:
//   n = (t-1)*S + s,  t=1..T, s=1..S
//
// Observation model (ragged subset):
//   log(Atot_obs[i]) ~ Student-t(nu_T, eta_lin[idx_A[i]], sigma_T)
// where eta_lin[n] = W[n]*beta_T + u_T(t,s) + v_T[n].
// =======================================================

data {
  int<lower=1> T;
  int<lower=1> S;
  int<lower=1> m;

  // Moran basis
  matrix[S, m] M;

  // Q_M = L_QM * L_QM' (Cholesky factor of SPD precision-like matrix)
  matrix[m, m] L_QM;

  // Covariates in long format (row-major by (t,s))
  int<lower=1> pT;
  matrix[T*S, pT] W;

  // Observed total amount subset (ragged)
  int<lower=0> N_A;
  array[N_A] int<lower=1, upper=T*S> idx_A;
  vector<lower=0>[N_A] Atot_obs;

  // Priors: state precision
  real<lower=0> a_tauT;
  real<lower=0> b_tauT;

  // AR(1) coefficient prior sd (phi_T constrained to (-1,1))
  real<lower=0> sigma_phiT;

  // regression prior
  vector[pT] mu_betaT;
  matrix[pT, pT] L_Sigma_betaT;

  // observation noise precision prior: tau0T = 1/sigma_T^2
  real<lower=0> a0T;
  real<lower=0> b0T;
}

parameters {
  // iid cell shock (optional)
  vector[T*S] vT_raw;
  real<lower=0> tau_vT;

  // heavy-tail for log total likelihood
  real<lower=2> nu_T;

  // regression
  vector[pT] beta_T;

  // state precision
  real<lower=0> tau_T;

  // AR(1) coefficient
  real<lower=-1, upper=1> phi_T;

  // observation noise precision
  real<lower=0> tau0T;

  // non-centered Moran-basis shocks
  matrix[T, m] zT;
}

transformed parameters {
  matrix[T, m] eta_T;
  matrix[T, m] delta_T;

  matrix[T, S] u_T;
  vector[T*S] eta_lin;

  real<lower=0> sigma_T;
  sigma_T = inv_sqrt(tau0T);

  vector[T*S] vT;
  vT = vT_raw / sqrt(tau_vT);

  // innovations: (tau_T * Q_M)^(-1/2) z
  for (t in 1:T) {
    vector[m] tmp = mdivide_left_tri_low(L_QM, (zT[t])');
    eta_T[t] = (tmp / sqrt(tau_T))';
  }

  // AR(1)
  delta_T[1] = eta_T[1];
  for (t in 2:T) {
    delta_T[t] = phi_T * delta_T[t-1] + eta_T[t];
  }

  // Map to spatial fields
  u_T = delta_T * M';

  // IMPORTANT: to_vector(matrix) is column-major.
  // We transpose u_T to align with row-major (t then s).
  eta_lin = W * beta_T + to_vector(u_T') + vT;
}

model {
  // Priors
  to_vector(vT_raw) ~ normal(0, 1);
  tau_vT ~ gamma(0.2, 0.2);

  nu_T ~ gamma(2, 0.5);

  tau_T ~ gamma(a_tauT, b_tauT);
  phi_T ~ normal(0, sigma_phiT);  // truncated by bounds (-1,1)

  beta_T ~ multi_normal_cholesky(mu_betaT, L_Sigma_betaT);

  tau0T ~ gamma(a0T, b0T);

  to_vector(zT) ~ normal(0, 1);

  // Likelihood (observed subset)
  if (N_A > 0) {
    for (i in 1:N_A) {
      int n = idx_A[i];
      target += student_t_lpdf(
        log(Atot_obs[i]) |
        nu_T,
        eta_lin[n],
        sigma_T
      );
    }
  }
}

generated quantities {
  // latent mean of total amount on natural scale
  vector[T*S] muT = exp(eta_lin);

  vector[N_A] log_lik_T;
  if (N_A > 0) {
    for (i in 1:N_A) {
      int n = idx_A[i];
      log_lik_T[i] = student_t_lpdf(log(Atot_obs[i]) | nu_T, eta_lin[n], sigma_T);
    }
  }
}
