// =======================================================
// amount_layer_only.stan
// -------------------------------------------------------
// Amount layer separated from the 3-layer funnel model.
// Keeps the same row-major indexing convention:
//   n = (t-1)*S + s,  t=1..T, s=1..S
// and the same Moran-basis AR(1) state evolution.
//
// Observation model (same as your latest 3-layer file):
//   log(Abar_obs[i]) ~ Student-t(
//        nu_A,
//        log( max(1, Y_vec[n]) ) + mu_lin_A[n],
//        sigma_A
//   )
// where n = idx_A[i].
// =======================================================

data {
  int<lower=1> T;
  int<lower=1> S;
  int<lower=1> m;

  // Given payment counts (used as offset inside amount likelihood)
  array[T, S] int<lower=0> Y;

  // Moran basis
  matrix[S, m] M;

  // Q_M = L_QM * L_QM' (Cholesky factor of SPD precision-like matrix)
  matrix[m, m] L_QM;

  // Amount covariates in long format (row-major by (t,s))
  int<lower=1> pA;
  matrix[T*S, pA] W;

  // Observed Abar subset (ragged)
  int<lower=0> N_A;
  array[N_A] int<lower=1, upper=T*S> idx_A;
  vector<lower=0>[N_A] Abar_obs;

  // Priors
  // state precision tau_A (gamma rate parameterization)
  real<lower=0> a_tauA;
  real<lower=0> b_tauA;

  // AR(1) coefficient prior sd (phi_A constrained to (-1,1))
  real<lower=0> sigma_phiA;

  // regression prior
  vector[pA] mu_betaA;
  matrix[pA, pA] L_Sigma_betaA;

  // observation noise precision prior: tau0A = 1/sigma_A^2
  real<lower=0> a0A;
  real<lower=0> b0A;
}

transformed data {
  int N = T * S;
  array[N] int Y_vec;

  // Row-major vectorization of Y
  {
    int n = 1;
    for (t in 1:T) {
      for (s in 1:S) {
        Y_vec[n] = Y[t, s];
        n += 1;
      }
    }
  }
}

parameters {
  // extra iid cell shock (optional; kept to match your latest file)
  vector[T*S] vA_raw;
  real<lower=0> tau_vA;

  // heavy-tail for amount likelihood on log-scale
  real<lower=2> nu_A;

  // regression
  vector[pA] beta_A;

  // state precision
  real<lower=0> tau_A;

  // AR(1) coefficient
  real<lower=-1, upper=1> phi_A;

  // observation noise precision
  real<lower=0> tau0A;

  // non-centered Moran-basis shocks
  matrix[T, m] zA;
}

transformed parameters {
  // innovations and states (T x m)
  matrix[T, m] eta_A;
  matrix[T, m] delta_A;

  // spatial fields (T x S)
  matrix[T, S] u_A;

  // row-major aligned mean on log scale (length T*S)
  vector[T*S] mu_lin_A;

  // observation sd
  real<lower=0> sigma_A;
  sigma_A = inv_sqrt(tau0A);

  // iid shock on long index
  vector[T*S] vA;
  vA = vA_raw / sqrt(tau_vA);

  // Build innovations from z via (tau_A * Q_M)^{-1/2}
  for (t in 1:T) {
    vector[m] tmpA = mdivide_left_tri_low(L_QM, (zA[t])');
    eta_A[t] = (tmpA / sqrt(tau_A))';
  }

  // AR(1) recursion with delta_1 = eta_1
  delta_A[1] = eta_A[1];
  for (t in 2:T) {
    delta_A[t] = phi_A * delta_A[t-1] + eta_A[t];
  }

  // Map to spatial fields
  u_A = delta_A * M';

  // IMPORTANT: to_vector(matrix) is column-major.
  // We transpose u_A to align with row-major (t then s).
  mu_lin_A = W * beta_A + to_vector(u_A') + vA;
}

model {
  // -----------------------
  // Priors
  // -----------------------
  to_vector(vA_raw) ~ normal(0, 1);
  tau_vA ~ gamma(0.2, 0.2);     // heavy-tail, allows large iid shock

  nu_A ~ gamma(2, 0.5);         // mean 4, relatively heavy tail (adjust if needed)

  tau_A ~ gamma(a_tauA, b_tauA);
  phi_A ~ normal(0, sigma_phiA);  // truncated by bounds (-1,1)

  beta_A ~ multi_normal_cholesky(mu_betaA, L_Sigma_betaA);

  tau0A ~ gamma(a0A, b0A);

  to_vector(zA) ~ normal(0, 1);

  // -----------------------
  // Likelihood (observed subset)
  // -----------------------
  if (N_A > 0) {
    for (i in 1:N_A) {
      int n = idx_A[i];
      int y = max(1, Y_vec[n]);
      target += student_t_lpdf(
        log(Abar_obs[i]) |
        nu_A,
        log(y) + mu_lin_A[n],
        sigma_A
      );
    }
  }
}

generated quantities {
  // latent mean of amount-per-payment (on natural scale)
  vector[T*S] muA = exp(mu_lin_A);

  vector[N_A] log_lik_A;
  if (N_A > 0) {
    for (i in 1:N_A) {
      int n = idx_A[i];
      int y = max(1, Y_vec[n]);
      log_lik_A[i] = student_t_lpdf(log(Abar_obs[i]) | nu_A, log(y) + mu_lin_A[n], sigma_A);
    }
  }
}
