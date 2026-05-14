data {
  int<lower=1> T;              // time
  int<lower=1> S;              // cells
  int<lower=1> m;              // Moran basis dim

  array[T, S] int<lower=0> Y;  // counts (NEW ARRAY SYNTAX)

  matrix[S, m] M;              // Moran basis
  matrix[m, m] L_QMinv;        // Cholesky of QM^{-1} (lower)

  // priors
  real<lower=0> a_tau;
  real<lower=0> b_tau;

  real<lower=0> sigma_phi;     // phi prior sd (trunc to (-1,1))
  real mu_log_kappa;
  real<lower=0> sd_log_kappa;
}

parameters {
  vector[m] delta0;            // delta_1

  matrix[T-1, m] z;            // iid N(0,1) innovations (non-centered)

  real<lower=-1, upper=1> phi; // AR(1) coef
  real<lower=0> tau_u;         // precision
  real log_kappa;              // log(kappa)
}

transformed parameters {
  real<lower=0> kappa = exp(log_kappa);

  matrix[T, m] delta;
  matrix[T, S] U;

  matrix[m, m] L = (1 / sqrt(tau_u)) * L_QMinv;

  // delta[1]
  delta[1] = delta0';

  // delta[t] = phi*delta[t-1] + L * z[t-1]'
  for (t in 2:T) {
    vector[m] eta_t = L * (to_vector(z[t-1]) );
    vector[m] dprev = to_vector(delta[t-1]);
    vector[m] dcur  = phi * dprev + eta_t;
    delta[t] = dcur';
  }

  // U[t,] = (M * delta_t)'
  for (t in 1:T) {
    U[t] = (M * to_vector(delta[t]))';
  }
}

model {
  // priors
  tau_u ~ gamma(a_tau, b_tau);

  // truncated normal prior on phi, with normalization adjustment
  target += normal_lpdf(phi | 0, sigma_phi)
            - log_diff_exp(normal_lcdf(1 | 0, sigma_phi),
                           normal_lcdf(-1 | 0, sigma_phi));

  log_kappa ~ normal(mu_log_kappa, sd_log_kappa);

  // delta0 prior (same covariance as innovations)
  delta0 ~ multi_normal_cholesky(rep_vector(0, m), (1/sqrt(tau_u)) * L_QMinv);

  // innovations
  to_vector(z) ~ std_normal();

  // likelihood
  for (t in 1:T) {
    for (s in 1:S) {
      Y[t, s] ~ neg_binomial_2(exp(U[t, s]), kappa);
    }
  }
}
