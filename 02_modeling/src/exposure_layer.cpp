// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>

// ---------- helpers ----------
inline double loglik_nb_row(const arma::rowvec& y_row,
                            const arma::rowvec& u_row,
                            double kappa) {
  // sum_s dnbinom(y, size=kappa, mu=exp(u), log=TRUE)
  const int S = y_row.n_elem;
  double ll = 0.0;
  for (int s = 0; s < S; ++s) {
    const double mu = std::exp(u_row[s]);
    ll += R::dnbinom_mu(y_row[s], kappa, mu, /*give_log=*/1);
  }
  return ll;
}

inline double loglik_nb_all(const arma::mat& Y,
                            const arma::mat& U,
                            double kappa) {
  const int Tn = Y.n_rows;
  double ll = 0.0;
  for (int t = 0; t < Tn; ++t) {
    ll += loglik_nb_row(Y.row(t), U.row(t), kappa);
  }
  return ll;
}

inline double quad_QM(const arma::mat& QM, const arma::rowvec& eta_row) {
  // eta_row: 1 x m
  // return eta * QM * eta'
  // compute as (QM * eta') dot eta'
  arma::vec eta = eta_row.t();
  arma::vec tmp = QM * eta;
  return arma::dot(eta, tmp);
}

inline double log_prior_phi_truncnorm(double phi, double sigma_phi) {
  if (std::abs(phi) >= 1.0) return -arma::datum::inf;
  // dnorm(phi;0,sigma) - log(P(-1<phi<1))
  const double lp = R::dnorm(phi, 0.0, sigma_phi, /*give_log=*/1);
  const double Z  = R::pnorm( 1.0, 0.0, sigma_phi, /*lower_tail=*/1, /*log_p=*/0)
    - R::pnorm(-1.0, 0.0, sigma_phi, /*lower_tail=*/1, /*log_p=*/0);
  return lp - std::log(Z);
}

inline double log_prior_kappa_lognormal_no_jac(double kappa,
                                               double mu_log_kappa,
                                               double sd_log_kappa) {
  // user R code: dnorm(log(kappa), ...) ; jacobian handled in MH step
  if (kappa <= 0.0) return -arma::datum::inf;
  return R::dnorm(std::log(kappa), mu_log_kappa, sd_log_kappa, /*give_log=*/1);
}

// ---------- main ----------
// [[Rcpp::export]]
Rcpp::List exposure_layer_cpp(
    Rcpp::NumericMatrix Y_r,
    Rcpp::NumericMatrix M_r,
    SEXP W_in,
    int n_iter = 5000,
    int burn = 1000,
    int thin = 5,
    double a_tau = 1.0,
    double b_tau = 0.1,
    double sigma_phi = 0.5,
    double mu_log_kappa = 0.0,
    double sd_log_kappa = 1.0,
    Rcpp::Nullable<double> s_delta = R_NilValue,
    double s_phi = 0.15,
    double s_kappa = 0.15,
    double jitter = 1e-6,
    bool verbose = true
) {
  // ---- map inputs ----
  arma::mat Y(Y_r.begin(), Y_r.nrow(), Y_r.ncol(), /*copy_aux_mem=*/false);
  arma::mat M(M_r.begin(), M_r.nrow(), M_r.ncol(), /*copy_aux_mem=*/false);
  
  const int Tn = Y.n_rows;
  const int S  = Y.n_cols;
  if ((int)M.n_rows != S) Rcpp::stop("Dimension mismatch: nrow(M) must equal ncol(Y)=S.");
  const int m = M.n_cols;
  
  double s_delta_val;
  if (s_delta.isNotNull()) {
    s_delta_val = Rcpp::as<double>(s_delta);
  } else {
    s_delta_val = 2.38 / std::sqrt((double)m);
  }
  
  // ---- build Q and QM ----
  arma::mat QM(m, m, arma::fill::zeros);
  
  // support dense matrix or dgCMatrix
  if (Rf_isMatrix(W_in)) {
    // dense numeric matrix
    Rcpp::NumericMatrix W_r(W_in);
    if (W_r.nrow() != S || W_r.ncol() != S) Rcpp::stop("W must be S x S.");
    arma::mat W(W_r.begin(), S, S, /*copy_aux_mem=*/false);
    
    arma::vec Dw = arma::sum(W, 1);       // row sums (S x 1)
    arma::mat Q  = arma::diagmat(Dw) - W; // S x S
    
    QM = M.t() * Q * M; // m x m
  } else if (Rcpp::is<Rcpp::S4>(W_in)) {
    Rcpp::S4 Ws(W_in);
    if (!Ws.inherits("dgCMatrix")) {
      Rcpp::stop("W must be a base matrix or a Matrix::dgCMatrix.");
    }
    arma::sp_mat W = Rcpp::as<arma::sp_mat>(Ws);
    if ((int)W.n_rows != S || (int)W.n_cols != S) Rcpp::stop("W must be S x S.");
    
    arma::vec ones(S, arma::fill::ones);
    arma::vec Dw = W * ones; // sparse matvec
    
    // Q = diag(Dw) - W (sparse)
    arma::sp_mat Q(S, S);
    Q.diag() = Dw;
    Q -= W;
    
    // QM = M' Q M  (dense)
    QM = M.t() * arma::mat(Q * M);
  } else {
    Rcpp::stop("W must be a base matrix or a Matrix::dgCMatrix.");
  }
  
  // jitter for numerical SPD
  QM.diag() += jitter;
  
  // chol(QM) (upper by default in Armadillo: QM = R.t()*R)
  arma::mat Rchol;
  bool ok = arma::chol(Rchol, QM); // Rchol is upper triangular
  if (!ok) {
    Rcpp::stop("Q_M is not SPD even after jitter. Check M construction / jitter size.");
  }
  
  // diag(QM^{-1}) from chol: if QM = R'R, then QM^{-1} = R^{-1} (R^{-1})'
  // We want diag(QM^{-1}) = rowSums((R^{-1})^2) when using upper-triangular R.
  arma::mat I = arma::eye(m, m);
  arma::mat Rinv = arma::solve(arma::trimatu(Rchol), I); // R^{-1}
  arma::vec diag_QMinv(m, arma::fill::zeros);
  for (int j = 0; j < m; ++j) {
    diag_QMinv[j] = arma::dot(Rinv.row(j), Rinv.row(j)); // sum_k Rinv[j,k]^2
  }
  arma::vec prop_sd_delta = s_delta_val * arma::sqrt(diag_QMinv); // length m
  
  // ---- init params ----
  double phi   = 0.5;
  double tau_u = 1.0;
  double kappa = 10.0;
  
  arma::mat delta(Tn, m, arma::fill::zeros);
  arma::mat U(Tn, S, arma::fill::zeros);
  // U[t, ] = (M * delta[t, ]')'
  // delta is 0 => U already 0
  
  // ---- storage ----
  const int B = (n_iter > burn) ? ( (n_iter - burn) / thin ) : 0;
  Rcpp::NumericVector out_delta((double)B * Tn * m);
  out_delta.attr("dim") = Rcpp::IntegerVector::create(B, Tn, m);
  Rcpp::NumericVector out_phi(B), out_tau_u(B), out_kappa(B);
  
  // acceptance counters
  double acc_delta = 0, prop_delta_ct = 0;
  double acc_phi   = 0, prop_phi_ct   = 0;
  double acc_kappa = 0, prop_kappa_ct = 0;
  
  int saved = 0;
  
  // precompute progress stride
  int stride = std::max(1, n_iter / 10);
  
  // ---- MCMC ----
  for (int iter = 1; iter <= n_iter; ++iter) {
    
    // (A) Update delta time-wise
    for (int t = 0; t < Tn; ++t) {
      prop_delta_ct += 1.0;
      
      // eps ~ N(0, diag(prop_sd_delta^2))
      arma::rowvec eps(m);
      for (int j = 0; j < m; ++j) {
        eps[j] = R::rnorm(0.0, prop_sd_delta[j]);
      }
      
      arma::rowvec delta_old = delta.row(t);
      arma::rowvec delta_new = delta_old + eps;
      
      arma::rowvec u_old = U.row(t);
      arma::rowvec du    = (M * eps.t()).t(); // 1 x S
      arma::rowvec u_new = u_old + du;
      
      // likelihood diff at time t
      const double ll_old = loglik_nb_row(Y.row(t), u_old, kappa);
      const double ll_new = loglik_nb_row(Y.row(t), u_new, kappa);
      const double d_ll   = ll_new - ll_old;
      
      // prior diff: eta_t and eta_{t+1}
      arma::rowvec eta_t_old(m), eta_t_new(m);
      if (t == 0) {
        eta_t_old = delta_old;
        eta_t_new = delta_new;
      } else {
        eta_t_old = delta_old - phi * delta.row(t - 1);
        eta_t_new = delta_new - phi * delta.row(t - 1);
      }
      
      double d_prior = -0.5 * tau_u * (quad_QM(QM, eta_t_new) - quad_QM(QM, eta_t_old));
      
      if (t < Tn - 1) {
        arma::rowvec eta_tp1_old = delta.row(t + 1) - phi * delta_old;
        arma::rowvec eta_tp1_new = delta.row(t + 1) - phi * delta_new;
        d_prior += -0.5 * tau_u * (quad_QM(QM, eta_tp1_new) - quad_QM(QM, eta_tp1_old));
      }
      
      const double log_alpha = d_ll + d_prior;
      
      if (std::log(R::runif(0.0, 1.0)) < log_alpha) {
        delta.row(t) = delta_new;
        U.row(t)     = u_new;
        acc_delta   += 1.0;
      }
    }
    
    // (B) Update tau_u (Gibbs)
    double S_eta = 0.0;
    S_eta += quad_QM(QM, delta.row(0));
    if (Tn >= 2) {
      for (int t = 1; t < Tn; ++t) {
        arma::rowvec eta = delta.row(t) - phi * delta.row(t - 1);
        S_eta += quad_QM(QM, eta);
      }
    }
    const double shape_post = a_tau + ( (double)Tn * (double)m ) / 2.0;
    const double rate_post  = b_tau + 0.5 * S_eta;
    tau_u = R::rgamma(shape_post, 1.0 / rate_post); // R::rgamma(shape, scale)
    
    // (C) Update phi (MH on psi=atanh(phi))
    prop_phi_ct += 1.0;
    const double psi     = std::atanh(phi);
    const double psi_new = psi + R::rnorm(0.0, s_phi);
    const double phi_new = std::tanh(psi_new);
    
    double Sold = 0.0, Snew = 0.0;
    if (Tn >= 2) {
      for (int t = 1; t < Tn; ++t) {
        arma::rowvec eta_old = delta.row(t) - phi     * delta.row(t - 1);
        arma::rowvec eta_new = delta.row(t) - phi_new * delta.row(t - 1);
        Sold += quad_QM(QM, eta_old);
        Snew += quad_QM(QM, eta_new);
      }
    }
    const double d_state = -0.5 * tau_u * (Snew - Sold);
    
    const double d_phi_prior = log_prior_phi_truncnorm(phi_new, sigma_phi)
      - log_prior_phi_truncnorm(phi,     sigma_phi);
    
    // Jacobian for psi->phi : log(1-phi^2)
    const double d_jac = std::log(1.0 - phi_new * phi_new) - std::log(1.0 - phi * phi);
    
    const double log_alpha_phi = d_state + d_phi_prior + d_jac;
    
    if (std::log(R::runif(0.0, 1.0)) < log_alpha_phi) {
      phi = phi_new;
      acc_phi += 1.0;
    }
    
    // (D) Update kappa (MH on xi=log(kappa))
    prop_kappa_ct += 1.0;
    const double xi     = std::log(kappa);
    const double xi_new = xi + R::rnorm(0.0, s_kappa);
    const double kappa_new = std::exp(xi_new);
    
    const double ll_old_all = loglik_nb_all(Y, U, kappa);
    const double ll_new_all = loglik_nb_all(Y, U, kappa_new);
    const double d_ll_k = ll_new_all - ll_old_all;
    
    const double d_k_prior = log_prior_kappa_lognormal_no_jac(kappa_new, mu_log_kappa, sd_log_kappa)
      - log_prior_kappa_lognormal_no_jac(kappa,     mu_log_kappa, sd_log_kappa);
    
    // Jacobian for xi proposal target: + (xi_new - xi)
    const double d_jac_k = (xi_new - xi);
    
    const double log_alpha_k = d_ll_k + d_k_prior + d_jac_k;
    
    if (std::log(R::runif(0.0, 1.0)) < log_alpha_k) {
      kappa = kappa_new;
      acc_kappa += 1.0;
    }
    
    // (E) Save
    if (iter > burn && ((iter - burn) % thin == 0)) {
      if (saved < B) {
        // out_delta[saved, t, j] with column-major layout:
        // index = saved + B*t + B*Tn*j  (for dim = c(B, Tn, m))
        for (int t = 0; t < Tn; ++t) {
          for (int j = 0; j < m; ++j) {
            const int idx = saved + B * t + B * Tn * j;
            out_delta[idx] = delta(t, j);
          }
        }
        out_phi[saved]   = phi;
        out_tau_u[saved] = tau_u;
        out_kappa[saved] = kappa;
        saved += 1;
      }
    }
    
    // progress
    if (verbose && (iter % stride == 0)) {
      Rcpp::Rcout
      << "iter " << iter << "/" << n_iter
      << " | acc(delta)=" << (acc_delta / std::max(1.0, prop_delta_ct))
      << " acc(phi)="     << (acc_phi   / std::max(1.0, prop_phi_ct))
      << " acc(kappa)="   << (acc_kappa / std::max(1.0, prop_kappa_ct))
      << " | phi=" << phi << " tau=" << tau_u << " kappa=" << kappa
      << "\n";
    }
    Rcpp::checkUserInterrupt();
  }
  
  return Rcpp::List::create(
    Rcpp::Named("samples") = Rcpp::List::create(
      Rcpp::Named("delta") = out_delta, // dim: B x T x m
      Rcpp::Named("phi")   = out_phi,
      Rcpp::Named("tau_u") = out_tau_u,
      Rcpp::Named("kappa") = out_kappa
    ),
    Rcpp::Named("accept") = Rcpp::List::create(
      Rcpp::Named("delta") = acc_delta / std::max(1.0, prop_delta_ct),
      Rcpp::Named("phi")   = acc_phi   / std::max(1.0, prop_phi_ct),
      Rcpp::Named("kappa") = acc_kappa / std::max(1.0, prop_kappa_ct)
    ),
    Rcpp::Named("cache") = Rcpp::List::create(
      Rcpp::Named("QM") = QM,
      Rcpp::Named("diag_QMinv") = diag_QMinv,
      Rcpp::Named("final_delta") = delta,
      Rcpp::Named("final_U") = U
    ),
    Rcpp::Named("dims") = Rcpp::List::create(
      Rcpp::Named("T") = Tn,
      Rcpp::Named("S") = S,
      Rcpp::Named("m") = m,
      Rcpp::Named("B") = B
    )
  );
}
