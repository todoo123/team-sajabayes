// [[Rcpp::depends(RcppArmadillo, RcppEigen)]]
#include <RcppArmadillo.h>
#include <RcppEigen.h>
#include <Eigen/Sparse>
#include <Eigen/Cholesky>
using namespace Rcpp;

// ---------------------------
// Utilities
// ---------------------------

// log NB pmf with mean mu and shape kappa (NB2): Var = mu + mu^2/kappa
// P(Y=y) = Gamma(y+kappa)/(Gamma(kappa) y!) * (kappa/(kappa+mu))^kappa * (mu/(kappa+mu))^y
inline double log_nb_mu_scalar(int y, double mu, double kappa) {
  // guard
  if (mu <= 0.0 || kappa <= 0.0) return R_NegInf;
  return R::lgammafn(y + kappa) - R::lgammafn(kappa) - R::lgammafn(y + 1.0)
    + kappa * (std::log(kappa) - std::log(kappa + mu))
    + (double)y * (std::log(mu) - std::log(kappa + mu));
}

inline double log_sum_exp(const std::vector<double>& v) {
  double m = v[0];
  for (size_t i = 1; i < v.size(); ++i) if (v[i] > m) m = v[i];
  double s = 0.0;
  for (double x : v) s += std::exp(x - m);
  return m + std::log(s);
}

// prior mass (unnormalized): proportional to exp(-dist2/(2 sigma2))
inline void logpi0_vec(const std::vector<double>& dist2, double sigma2, std::vector<double>& out_lp) {
  const double inv2s = -0.5 / sigma2;
  const size_t n = dist2.size();
  out_lp.resize(n);
  for (size_t i = 0; i < n; ++i) out_lp[i] = inv2s * dist2[i];
}

// power iteration to approximate lambda_max of A = D^{-1/2} W D^{-1/2}
// W in dgCMatrix, d = rowSums(W) (assumed positive)
double approx_lambda_max_Dm12_W_Dm12(const S4& WdgC,
                                     const arma::vec& d,
                                     int maxit = 200,
                                     double tol = 1e-8) {
  IntegerVector p = WdgC.slot("p");
  IntegerVector i = WdgC.slot("i");
  NumericVector x = WdgC.slot("x");
  IntegerVector Dim = WdgC.slot("Dim");
  const int S = Dim[0];
  
  arma::vec v(S, arma::fill::randu);
  v /= arma::norm(v, 2);
  
  double lam_old = 0.0;
  
  // compute y = A v via sparse traversal: y = D^{-1/2} W D^{-1/2} v
  // i.e. for each nonzero W_{r,c}: add (W_{r,c}/sqrt(d_r d_c)) * v_c into y_r
  arma::vec y(S);
  
  for (int it = 0; it < maxit; ++it) {
    y.zeros();
    
    for (int col = 0; col < S; ++col) {
      int start = p[col], end = p[col + 1];
      double vc = v[col] / std::sqrt(d[col]);
      for (int idx = start; idx < end; ++idx) {
        int row = i[idx];
        double w = x[idx];
        y[row] += (w / std::sqrt(d[row])) * vc;
      }
    }
    
    double lam = arma::dot(v, y); // Rayleigh quotient
    double yn = arma::norm(y, 2);
    if (yn == 0.0) break;
    v = y / yn;
    
    if (std::abs(lam - lam_old) < tol * (1.0 + std::abs(lam_old))) return lam;
    lam_old = lam;
  }
  return lam_old;
}

// build Eigen sparse Q = D - rho W
Eigen::SparseMatrix<double> make_Qrho_eigen(const S4& WdgC,
                                            const arma::vec& d,
                                            double rho) {
  IntegerVector p = WdgC.slot("p");
  IntegerVector ii = WdgC.slot("i");
  NumericVector xx = WdgC.slot("x");
  IntegerVector Dim = WdgC.slot("Dim");
  const int S = Dim[0];
  
  std::vector<Eigen::Triplet<double>> trip;
  trip.reserve((size_t)xx.size() + (size_t)S);
  
  // diagonal D
  for (int s = 0; s < S; ++s) trip.emplace_back(s, s, d[s]);
  
  // -rho * W
  for (int col = 0; col < S; ++col) {
    int start = p[col], end = p[col + 1];
    for (int idx = start; idx < end; ++idx) {
      int row = ii[idx];
      double w = xx[idx];
      trip.emplace_back(row, col, -rho * w);
    }
  }
  
  Eigen::SparseMatrix<double> Q(S, S);
  Q.setFromTriplets(trip.begin(), trip.end());
  Q.makeCompressed();
  return Q;
}

// SPD check + logdet via SimplicialLDLT (for SPD matrices, D positive)
bool spd_logdet_ldlt(const Eigen::SparseMatrix<double>& Q, double& logdet_out) {
  Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> ldlt;
  ldlt.compute(Q);
  if (ldlt.info() != Eigen::Success) return false;
  
  // For SPD, diagonal D entries should be > 0
  const auto& D = ldlt.vectorD();
  double s = 0.0;
  for (int k = 0; k < D.size(); ++k) {
    if (!(D[k] > 0.0)) return false;
    s += std::log(D[k]);
  }
  logdet_out = s;
  return true;
}

// quadform u^T Q u = sum d_s u_s^2 - rho * u^T W u  (computed directly)
// using WdgC traversal
double quadform_Qrho_u(const S4& WdgC,
                       const arma::vec& d,
                       const arma::vec& u,
                       double rho) {
  IntegerVector p = WdgC.slot("p");
  IntegerVector ii = WdgC.slot("i");
  NumericVector xx = WdgC.slot("x");
  IntegerVector Dim = WdgC.slot("Dim");
  const int S = Dim[0];
  
  double partD = arma::dot(d, arma::square(u));
  
  // compute u^T W u by sparse traversal (column-wise):
  // sum_{row,col} u_row * W_{row,col} * u_col
  double uWu = 0.0;
  for (int col = 0; col < S; ++col) {
    int start = p[col], end = p[col + 1];
    double uc = u[col];
    for (int idx = start; idx < end; ++idx) {
      int row = ii[idx];
      uWu += u[row] * xx[idx] * uc;
    }
  }
  return partD - rho * uWu;
}

// sample index from log-weights (unnormalized), returns 0..(n-1)
int sample_from_logw(const std::vector<double>& logw) {
  double m = logw[0];
  for (size_t j = 1; j < logw.size(); ++j) if (logw[j] > m) m = logw[j];
  double sumw = 0.0;
  std::vector<double> w(logw.size());
  for (size_t j = 0; j < logw.size(); ++j) {
    w[j] = std::exp(logw[j] - m);
    sumw += w[j];
  }
  double u = R::runif(0.0, sumw);
  double c = 0.0;
  for (size_t j = 0; j < w.size(); ++j) {
    c += w[j];
    if (u <= c) return (int)j;
  }
  return (int)w.size() - 1;
}

// ---------------------------
// Main exported function
// ---------------------------

// [[Rcpp::export]]
List fit_nb_car_hybrid_learnable_cpp(
    const arma::mat& X,         
    S4 W,                       
    IntegerVector hard_cells,   
    List cand_list,             
    List dist2_list,            
    double mu_log_kappa,
    const arma::vec& dt,
    const arma::vec& dd,
    Nullable<IntegerVector> y_true_for_diag = R_NilValue,
    int n_iter = 6000, int burn = 2000, int thin = 10,
    double Sigma_beta = 100.0,
    double a_tau = 2.0, double b_tau = 2.0,
    double sd_log_kappa = 0.1,
    double a_rho = 8.0, double b_rho = 2.0,
    double sd_alpha = 2.0, double sd_a = 2.0, double sd_b = 2.0,
    double s_beta = 0.05,
    double su = 0.06,
    double s_rho = 0.10,
    double s_kappa = 0.08,
    NumericVector s_ab = NumericVector::create(0.05,0.05,0.05),
    int rho_every = 1,
    int ab_every = 1,
    int seed = 20260110,
    int verbose_every = 250
) {
  RNGScope scope;
  Environment base("package:base");
  Function set_seed = base["set.seed"];
  set_seed(seed);
  
  // coerce to dgCMatrix if needed: user should pass dgCMatrix already
  if (!W.is("dgCMatrix")) stop("W must be a dgCMatrix (Matrix package sparse).");
  
  const int S = X.n_rows;
  const int p = X.n_cols;
  
  // row sums d
  arma::vec d(S, arma::fill::zeros);
  {
    IntegerVector pp = W.slot("p");
    IntegerVector ii = W.slot("i");
    NumericVector xx = W.slot("x");
    for (int col = 0; col < S; ++col) {
      int start = pp[col], end = pp[col + 1];
      for (int idx = start; idx < end; ++idx) {
        int row = ii[idx];
        d[row] += xx[idx];
      }
    }
  }
  
  // rho_max
  double lam_max = approx_lambda_max_Dm12_W_Dm12(W, d, 300, 1e-9);
  if (!(lam_max > 0.0)) stop("Failed to compute lambda_max; check W and d.");
  double rho_max = 1.0 / lam_max;
  
  // neighbors + weights lists
  std::vector< std::vector<int> > neighbors(S);
  std::vector< std::vector<double> > wvals(S);
  {
    IntegerVector pp = W.slot("p");
    IntegerVector ii = W.slot("i");
    NumericVector xx = W.slot("x");
    for (int col = 0; col < S; ++col) {
      int start = pp[col], end = pp[col + 1];
      for (int idx = start; idx < end; ++idx) {
        int row = ii[idx];
        // in the R code: neighbors[[s]] <- which(W[s,] != 0)
        // Here we build row-wise adjacency: add col into neighbors[row]
        neighbors[row].push_back(col);
        wvals[row].push_back(xx[idx]);
      }
    }
  }
  
  // init params
  arma::vec beta(p, arma::fill::zeros);
  arma::vec u(S, arma::fill::zeros);
  
  double tau = 1.0;
  double rho = std::min(0.95, 0.99 * rho_max);
  // double psi = R::qlogis(rho / rho_max);
  // double psi = ::qlogis(rho / rho_max, 0.0, 1.0, 1, 0);
  double r0 = rho / rho_max;
  if (r0 <= 0.0 || r0 >= 1.0) stop("rho/rho_max must be in (0,1).");
  double psi = std::log(r0) - std::log(1.0 - r0);
  double kappa = std::exp(mu_log_kappa);
  
  double alpha = 0.0, a = 0.0, b = 0.0;
  
  // SPD check initial Q
  {
    auto Q0 = make_Qrho_eigen(W, d, rho);
    double logdet0;
    if (!spd_logdet_ldlt(Q0, logdet0)) stop("Initial rho makes Qrho not SPD; reduce rho.");
  }
  
  // init Y
  arma::ivec Y(S, arma::fill::zeros);
  for (int h : hard_cells) {
    int s = h - 1;
    if (s < 0 || s >= S) stop("hard_cells out of range.");
    Y[s] += 1;
  }
  
  const int K_lat = cand_list.size();
  arma::ivec C_lat(K_lat, arma::fill::zeros);
  
  // initial assignments based on trajectory prior only
  for (int k = 0; k < K_lat; ++k) {
    IntegerVector candR = cand_list[k];
    NumericVector dist2R = dist2_list[k];
    const int nc = candR.size();
    
    std::vector<int> cand(nc);
    std::vector<double> dist2(nc);
    for (int j = 0; j < nc; ++j) {
      cand[j] = candR[j] - 1; // 0-based
      dist2[j] = dist2R[j];
      if (cand[j] < 0 || cand[j] >= S) stop("cand_list contains out-of-range index.");
    }
    
    double sigma2k = std::exp(alpha + a * dt[k] + b * dd[k]);
    
    std::vector<double> lp;
    logpi0_vec(dist2, sigma2k, lp);
    
    // sample from exp(lp)
    int jj = sample_from_logw(lp);
    int chosen = cand[jj];
    C_lat[k] = chosen;
    Y[chosen] += 1;
  }
  
  // detect intercept column: exactly all ones (within eps)
  int intercept_col = -1;
  for (int j = 0; j < p; ++j) {
    bool all1 = true;
    for (int s = 0; s < S; ++s) {
      if (std::abs(X(s, j) - 1.0) > 1e-12) { all1 = false; break; }
    }
    if (all1) { intercept_col = j; break; }
  }
  
  auto center_u_beta = [&]() {
    double cbar = arma::mean(u);
    if (std::abs(cbar) < 1e-12) return;
    u -= cbar;
    if (intercept_col >= 0) beta[intercept_col] += cbar;
  };
  
  // log priors
  auto log_prior_beta = [&](const arma::vec& bv) {
    double s = 0.0;
    double sd = std::sqrt(Sigma_beta);
    for (int j = 0; j < p; ++j) s += R::dnorm(bv[j], 0.0, sd, 1);
    return s;
  };
  auto log_prior_tau = [&](double tv) {
    return R::dgamma(tv, a_tau, 1.0 / b_tau, 1); // R::dgamma uses scale, so scale=1/rate
  };
  auto log_prior_kappa = [&](double kv) {
    return R::dlnorm(kv, mu_log_kappa, sd_log_kappa, 1);
  };
  auto log_prior_rho = [&](double rho_val) {
    double r = rho_val / rho_max;
    if (r <= 0.0 || r >= 1.0) return R_NegInf;
    // Beta density on r, plus -log(rho_max)
    return R::dbeta(r, a_rho, b_rho, 1) - std::log(rho_max);
  };
  auto log_prior_ab = [&](double alpha_, double a_, double b_) {
    return R::dnorm(alpha_, 0.0, sd_alpha, 1) +
      R::dnorm(a_, 0.0, sd_a, 1) +
      R::dnorm(b_, 0.0, sd_b, 1);
  };
  
  // ll_all
  auto ll_all = [&](const arma::vec& beta_, const arma::vec& u_, double kappa_, const arma::ivec& Y_) {
    arma::vec eta = X * beta_ + u_;
    double ll = 0.0;
    for (int s = 0; s < S; ++s) {
      double mu = std::exp(eta[s]);
      ll += log_nb_mu_scalar(Y_[s], mu, kappa_);
    }
    return ll;
  };
  
  double ll = ll_all(beta, u, kappa, Y);
  
  // Keep size
  int keep = (n_iter - burn) / thin;
  arma::mat beta_keep(keep, p, arma::fill::value(arma::datum::nan));
  arma::vec tau_keep(keep, arma::fill::value(arma::datum::nan));
  arma::vec rho_keep(keep, arma::fill::value(arma::datum::nan));
  arma::vec kappa_keep(keep, arma::fill::value(arma::datum::nan));
  arma::vec alpha_keep(keep, arma::fill::value(arma::datum::nan));
  arma::vec a_keep(keep, arma::fill::value(arma::datum::nan));
  arma::vec b_keep(keep, arma::fill::value(arma::datum::nan));
  
  arma::imat C_keep(keep, K_lat, arma::fill::zeros);
  arma::imat Y_keep(keep, S,     arma::fill::zeros);
  
  arma::mat u_keep(keep, S, arma::fill::value(arma::datum::nan));
  
  
  // acceptance counters
  double acc_beta = 0, acc_u = 0, acc_rho = 0, acc_kappa = 0, acc_ab = 0;
  double acc_assign_moves = 0;
  
  // current Q logdet and quadform
  double logdet_Qrho = NA_REAL;
  {
    auto Q = make_Qrho_eigen(W, d, rho);
    if (!spd_logdet_ldlt(Q, logdet_Qrho)) stop("Initial Q SPD check failed unexpectedly.");
  }
  double qu = quadform_Qrho_u(W, d, u, rho);
  
  // cache xb, eta, mu
  arma::vec xb = X * beta;
  arma::vec eta = xb + u;
  arma::vec mu(S);
  for (int s = 0; s < S; ++s) mu[s] = std::exp(eta[s]);
  
  // delta_qu_one(s, u_new): using row-wise neighbors & weights, like your R code
  auto delta_qu_one = [&](int s, double u_new) {
    double u_old = u[s];
    double du = u_new - u_old;
    if (du == 0.0) return 0.0;
    
    double sum_Qsr_ur = 0.0;
    auto& nbr = neighbors[s];
    auto& wv  = wvals[s];
    for (size_t idx = 0; idx < nbr.size(); ++idx) {
      int r = nbr[idx];
      sum_Qsr_ur += (-rho * wv[idx]) * u[r];
    }
    return (u_new*u_new - u_old*u_old) * d[s] + 2.0 * du * sum_Qsr_ur;
  };
  
  int bsave = 0;
  
  IntegerVector y_true;
  bool do_diag = false;
  if (y_true_for_diag.isNotNull()) {
    y_true = IntegerVector(y_true_for_diag);
    if (y_true.size() != S) stop("y_true_for_diag must have length S.");
    do_diag = true;
  }
  
  for (int iter = 1; iter <= n_iter; ++iter) {
    
    // ------------------------------------------------------------
    // (A) Update latent assignments
    // ------------------------------------------------------------
    int moved = 0;
    
    for (int k = 0; k < K_lat; ++k) {
      int cur = C_lat[k];
      Y[cur] -= 1;
      
      IntegerVector candR = cand_list[k];
      NumericVector dist2R = dist2_list[k];
      const int nc = candR.size();
      
      std::vector<int> cand(nc);
      std::vector<double> dist2(nc);
      for (int j = 0; j < nc; ++j) {
        cand[j] = candR[j] - 1;
        dist2[j] = dist2R[j];
      }
      
      double sigma2k = std::exp(alpha + a * dt[k] + b * dd[k]);
      std::vector<double> lp0;
      logpi0_vec(dist2, sigma2k, lp0);
      
      std::vector<double> logw(nc);
      for (int j = 0; j < nc; ++j) {
        int s = cand[j];
        // NB increment
        double inc = log_nb_mu_scalar(Y[s] + 1, mu[s], kappa) - log_nb_mu_scalar(Y[s], mu[s], kappa);
        logw[j] = lp0[j] + inc;
      }
      
      int jj = sample_from_logw(logw);
      int nw = cand[jj];
      C_lat[k] = nw;
      Y[nw] += 1;
      if (nw != cur) moved++;
    }
    acc_assign_moves += moved;
    
    ll = ll_all(beta, u, kappa, Y);
    
    // ------------------------------------------------------------
    // (B) Update beta (RW-MH)
    // ------------------------------------------------------------
    arma::vec beta_prop = beta;
    for (int j = 0; j < p; ++j) beta_prop[j] += R::rnorm(0.0, s_beta);
    
    double ll_prop = ll_all(beta_prop, u, kappa, Y);
    double loga = (ll_prop - ll) + (log_prior_beta(beta_prop) - log_prior_beta(beta));
    if (std::log(R::runif(0.0, 1.0)) < loga) {
      beta = beta_prop;
      ll = ll_prop;
      acc_beta += 1.0;
      
      xb = X * beta;
      eta = xb + u;
      for (int s = 0; s < S; ++s) mu[s] = std::exp(eta[s]);
    }
    
    // ------------------------------------------------------------
    // (C) Update u (coordinate-wise MH)
    // ------------------------------------------------------------
    for (int s = 0; s < S; ++s) {
      double u_new = u[s] + R::rnorm(0.0, su);
      
      double mu_old = mu[s];
      double mu_new = std::exp(xb[s] + u_new);
      
      double d_ll = log_nb_mu_scalar(Y[s], mu_new, kappa) - log_nb_mu_scalar(Y[s], mu_old, kappa);
      double d_qu = delta_qu_one(s, u_new);
      
      double loga_u = d_ll - 0.5 * tau * d_qu;
      if (std::log(R::runif(0.0, 1.0)) < loga_u) {
        u[s] = u_new;
        mu[s] = mu_new;
        acc_u += 1.0;
      }
    }
    
    // refresh qu
    qu = quadform_Qrho_u(W, d, u, rho);
    
    // ------------------------------------------------------------
    // (C.5) Center u and shift intercept in beta
    // ------------------------------------------------------------
    center_u_beta();
    
    xb = X * beta;
    eta = xb + u;
    for (int s = 0; s < S; ++s) mu[s] = std::exp(eta[s]);
    
    qu = quadform_Qrho_u(W, d, u, rho);
    
    // ------------------------------------------------------------
    // (D) Update tau (Gibbs)
    // ------------------------------------------------------------
    // rgamma in R: shape, scale. We want rate=b_tau+0.5*qu => scale=1/rate
    tau = R::rgamma(a_tau + S / 2.0, 1.0 / (b_tau + 0.5 * qu));
    
    // ------------------------------------------------------------
    // (E) Update rho (MH on psi), every rho_every
    // ------------------------------------------------------------
    if (rho_every > 0 && (iter % rho_every == 0)) {
      double psi_prop = psi + R::rnorm(0.0, s_rho);
      // double r_prop = R::plogis(psi_prop, 0.0, 1.0, 0, 0); // plogis(x,loc,scale,lower_tail,log_p)
      // double r_prop = ::plogis(psi_prop, 0.0, 1.0, 1, 0);
      double r_prop = 1.0 / (1.0 + std::exp(-psi_prop));
      double rho_prop = rho_max * r_prop;
      
      auto Q_prop = make_Qrho_eigen(W, d, rho_prop);
      double logdet_prop;
      bool ok = spd_logdet_ldlt(Q_prop, logdet_prop);
      
      if (ok) {
        double qu_prop = quadform_Qrho_u(W, d, u, rho_prop);
        
        double d_car = 0.5 * (logdet_prop - logdet_Qrho) - 0.5 * tau * (qu_prop - qu);
        double d_pr  = log_prior_rho(rho_prop) - log_prior_rho(rho);
        
        double r_cur = rho / rho_max;
        
        // Jacobian for psi -> rho  (same as your R code)
        double logJ_prop = std::log(rho_max) + std::log(r_prop) + std::log(1.0 - r_prop);
        double logJ_cur  = std::log(rho_max) + std::log(r_cur)  + std::log(1.0 - r_cur);
        
        double loga_rho = d_car + d_pr + (logJ_prop - logJ_cur);
        
        if (std::log(R::runif(0.0, 1.0)) < loga_rho) {
          rho = rho_prop;
          psi = psi_prop;
          logdet_Qrho = logdet_prop;
          qu = qu_prop;
          acc_rho += 1.0;
        }
      }
    }
    
    // ------------------------------------------------------------
    // (F) Update kappa (MH on log-scale)
    // ------------------------------------------------------------
    double xi = std::log(kappa);
    double xi_prop = xi + R::rnorm(0.0, s_kappa);
    double kappa_prop = std::exp(xi_prop);
    
    // ll under kappa_prop
    double ll_prop_k = 0.0;
    for (int s = 0; s < S; ++s) ll_prop_k += log_nb_mu_scalar(Y[s], mu[s], kappa_prop);
    
    double loga_k = (ll_prop_k - ll) +
      (log_prior_kappa(kappa_prop) - log_prior_kappa(kappa)) +
      (xi_prop - xi);
    
    if (std::log(R::runif(0.0, 1.0)) < loga_k) {
      kappa = kappa_prop;
      ll = ll_prop_k;
      acc_kappa += 1.0;
    }
    
    // ------------------------------------------------------------
    // (G) Update (alpha,a,b) every ab_every
    // ------------------------------------------------------------
    if (ab_every > 0 && (iter % ab_every == 0)) {
      double alpha_p = alpha + R::rnorm(0.0, s_ab[0]);
      double a_p     = a     + R::rnorm(0.0, s_ab[1]);
      double b_p     = b     + R::rnorm(0.0, s_ab[2]);
      
      double d_pr = log_prior_ab(alpha_p, a_p, b_p) - log_prior_ab(alpha, a, b);
      
      double d_sum = 0.0;
      
      for (int k = 0; k < K_lat; ++k) {
        IntegerVector candR = cand_list[k];
        NumericVector dist2R = dist2_list[k];
        const int nc = candR.size();
        
        std::vector<int> cand(nc);
        std::vector<double> dist2(nc);
        for (int j = 0; j < nc; ++j) {
          cand[j] = candR[j] - 1;
          dist2[j] = dist2R[j];
        }
        
        int chosen = C_lat[k];
        
        // find chosen index
        int jmatch = -1;
        for (int j = 0; j < nc; ++j) {
          if (cand[j] == chosen) { jmatch = j; break; }
        }
        if (jmatch < 0) stop("C_lat[k] not in cand_list[k]; internal inconsistency.");
        
        double sigma2_old = std::exp(alpha + a * dt[k] + b * dd[k]);
        double sigma2_new = std::exp(alpha_p + a_p * dt[k] + b_p * dd[k]);
        
        std::vector<double> lp_old, lp_new;
        logpi0_vec(dist2, sigma2_old, lp_old);
        logpi0_vec(dist2, sigma2_new, lp_new);
        
        double lse_old = log_sum_exp(lp_old);
        double lse_new = log_sum_exp(lp_new);
        
        double logpi_old = lp_old[jmatch] - lse_old;
        double logpi_new = lp_new[jmatch] - lse_new;
        
        d_sum += (logpi_new - logpi_old);
      }
      
      double loga_ab = d_sum + d_pr;
      if (std::log(R::runif(0.0, 1.0)) < loga_ab) {
        alpha = alpha_p; a = a_p; b = b_p;
        acc_ab += 1.0;
      }
    }
    
    // ------------------------------------------------------------
    // Save
    // ------------------------------------------------------------
    if (iter > burn && ((iter - burn) % thin == 0)) {
      beta_keep.row(bsave)  = beta.t();
      tau_keep[bsave]       = tau;
      rho_keep[bsave]       = rho;
      kappa_keep[bsave]     = kappa;
      alpha_keep[bsave]     = alpha;
      a_keep[bsave]         = a;
      b_keep[bsave]         = b;
      for (int k = 0; k < K_lat; ++k) C_keep(bsave, k) = C_lat[k] + 1; // back to 1-based
      for (int s = 0; s < S; ++s) Y_keep(bsave, s) = Y[s];
      u_keep.row(bsave) = u.t();
      bsave++;
    }
    
    // ------------------------------------------------------------
    // Diagnostics
    // ------------------------------------------------------------
    if (verbose_every > 0 && (iter % verbose_every == 0)) {
      double acc_u_rate   = acc_u / ( (double)iter * (double)S );
      double acc_rho_rate = acc_rho / std::max(1.0, std::floor((double)iter / (double)rho_every));
      double acc_ab_rate  = acc_ab / (double)iter;
      
      double beta1 = (p > 0) ? beta[0] : NA_REAL;
      
      Rcpp::Rcout
      << "iter=" << iter
      << " | beta=" << beta1
      << " rho=" << rho
      << " tau=" << tau
      << " kappa=" << kappa
      << " | alpha=" << alpha
      << " a=" << a
      << " b=" << b
      << " | acc(u)=" << acc_u_rate
      << " acc(rho)=" << acc_rho_rate
      << " acc(ab)=" << acc_ab_rate;
      
      if (do_diag) {
        double meanY = 0.0, meanT = 0.0;
        for (int s = 0; s < S; ++s) { meanY += Y[s]; meanT += y_true[s]; }
        meanY /= S; meanT /= S;
        
        double num = 0.0, denY = 0.0, denT = 0.0;
        double l1 = 0.0;
        for (int s = 0; s < S; ++s) {
          double dy  = Y[s] - meanY;
          double dtv = y_true[s] - meanT;
          num += dy * dtv;
          denY += dy * dy;
          denT += dtv * dtv;
          l1 += std::abs(Y[s] - y_true[s]);
        }
        double corv = (denY > 0 && denT > 0) ? (num / std::sqrt(denY * denT)) : NA_REAL;
        
        Rcpp::Rcout << " | cor(Y,y_true)=" << corv << " L1=" << l1;
      }
      
      Rcpp::Rcout << "\n";
    }
  }
  List acc_rate = List::create(
    _["beta"]  = acc_beta / (double)n_iter,
    _["u"]     = acc_u / ((double)n_iter * (double)S),
    _["rho"]   = acc_rho / std::max(1.0, std::floor((double)n_iter / (double)rho_every)),
    _["kappa"] = acc_kappa / (double)n_iter,
    _["ab"]    = acc_ab / (double)n_iter
  );
  
  return List::create(
    _["beta"]  = beta_keep,
    _["tau"]   = tau_keep,
    _["rho"]   = rho_keep,
    _["kappa"] = kappa_keep,
    _["alpha"] = alpha_keep,
    _["a"]     = a_keep,
    _["b"]     = b_keep,
    _["acc"]   = List::create(
      _["beta"] = acc_beta,
      _["u"] = acc_u,
      _["rho"] = acc_rho,
      _["kappa"] = acc_kappa,
      _["assign_moves"] = acc_assign_moves,
      _["ab"] = acc_ab
    ),
    _["C_lat"] = C_keep,
    _["Y"]     = Y_keep,
    _["u"]     = u_keep,
    _["meta"]  = List::create(
      _["rho_max"] = rho_max,
      _["acc_rate"] = acc_rate
    )
  );
}  



