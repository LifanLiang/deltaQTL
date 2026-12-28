// =============================================================================
// delta_kernels.cpp -- RcppArmadillo kernels for deltaQTL
//
//   reml_nll_cpp            closed-form REML objective for the null lock
//   reml_fit_cpp            same, also returning the GLS nuisance estimate
//   reml_diag_obj_grad_cpp  objective + ANALYTIC gradient, diagonal Sigma
//   screen_cpp              cis screen: moment GEMMs + per-SNP Schur solve
//   permute_cpp             permutation loop with SNP-independent parts cached
//
// Stage 1 is not here: it runs on glmGamPoi (R/stage1.R).
//
// NOTATION (matches R/nulllock.R and R/screen.R).
//   Theta : K1 x D          V : K1 x K1 x D         Zmat : D x q
//   X_d   : K1 x nb, where X_d(k, m) = Zmat(d, cov_idx[m]) if coord_idx[m] == k
//           else 0.  This is t(kronecker(z_d, I_K1)[keep, ]) from .Xd_list(),
//           expressed through two index vectors so `keep` never has to be
//           materialised as a matrix.
//   So     A = sum_d X_d' W_d X_d  has A(m,n) = sum_d z_dm z_dn W_d(k_m, k_n)
//   and    c = sum_d X_d' W_d Theta_d.
// Index vectors are 1-BASED on entry (built in R) and converted on use.
// =============================================================================

// (RcppArmadillo is supplied via LinkingTo in DESCRIPTION)
#include <RcppArmadillo.h>
using namespace Rcpp;
using namespace arma;

static const double LOG2PI = std::log(2.0 * M_PI);


// -----------------------------------------------------------------------------
// helper: symmetric inverse with a graceful failure flag
// -----------------------------------------------------------------------------
static bool sym_inv(const mat& S, mat& out, double& logdet) {
  mat R;
  if (!chol(R, symmatu(S))) return false;
  logdet = 2.0 * accu(log(R.diag()));
  mat Rinv;
  if (!inv(Rinv, trimatu(R))) return false;
  out = Rinv * Rinv.t();
  return true;
}



// =============================================================================
// NULL LOCK : closed-form restricted likelihood
//
// The model is GAUSSIAN in Theta, so the fixed effects b can be profiled out
// exactly. There is no need for AD or a Laplace integral:
//
//   W_d = (Sigma + V_d)^{-1}
//   A   = sum_d X_d' W_d X_d,    c = sum_d X_d' W_d Theta_d,    bhat = A^{-1} c
//   r_d = Theta_d - X_d bhat
//   -2 logL_R = sum_d log|Sigma + V_d| + log|A| + sum_d r_d' W_d r_d
//               + (D*K1 - nb) log(2 pi)
//
// The returned value is HALVED and includes the 2*pi constant so that it equals
// the RTMB objective of the original reference implementation, so nll values
// (and LRTs) remain comparable with earlier runs.
// =============================================================================
// [[Rcpp::export]]
double reml_nll_cpp(const arma::mat& Sigma, const arma::mat& Theta,
                    const arma::cube& V, const arma::mat& Zmat,
                    const arma::uvec& cov_idx, const arma::uvec& coord_idx) {

  const uword K1 = Theta.n_rows, D = Theta.n_cols, nb = cov_idx.n_elem;
  mat A(nb, nb, fill::zeros);
  vec c(nb, fill::zeros);
  double logdetSV = 0.0;

  std::vector<mat> Wst(D);
  mat U(K1, D);

  for (uword d = 0; d < D; ++d) {
    mat W; double ld;
    if (!sym_inv(Sigma + V.slice(d), W, ld)) return datum::inf;
    logdetSV += ld;
    Wst[d] = W;
    vec u = W * Theta.col(d);
    U.col(d) = u;
    for (uword m = 0; m < nb; ++m) {
      const double zm = Zmat(d, cov_idx[m] - 1);
      const uword  km = coord_idx[m] - 1;
      c[m] += zm * u[km];
      for (uword j = 0; j <= m; ++j)
        A(m, j) += zm * Zmat(d, cov_idx[j] - 1) * W(km, coord_idx[j] - 1);
    }
  }
  A = symmatl(A);

  mat Ainv; double logdetA;
  if (!sym_inv(A, Ainv, logdetA)) return datum::inf;
  vec bhat = Ainv * c;

  double quad = 0.0;
  for (uword d = 0; d < D; ++d) {
    vec mu(K1, fill::zeros);
    for (uword m = 0; m < nb; ++m)
      mu[coord_idx[m] - 1] += Zmat(d, cov_idx[m] - 1) * bhat[m];
    vec r = Theta.col(d) - mu;
    quad += as_scalar(r.t() * Wst[d] * r);
  }

  const double n_eff = (double)(D * K1) - (double)nb;
  return 0.5 * (logdetSV + logdetA + quad + n_eff * LOG2PI);
}

// Same computation, returning bhat as well (for reporting omega etc.).
// [[Rcpp::export]]
List reml_fit_cpp(const arma::mat& Sigma, const arma::mat& Theta,
                  const arma::cube& V, const arma::mat& Zmat,
                  const arma::uvec& cov_idx, const arma::uvec& coord_idx) {
  const uword K1 = Theta.n_rows, D = Theta.n_cols, nb = cov_idx.n_elem;
  mat A(nb, nb, fill::zeros); vec c(nb, fill::zeros);
  double logdetSV = 0.0;
  std::vector<mat> Wst(D);
  for (uword d = 0; d < D; ++d) {
    mat W; double ld;
    if (!sym_inv(Sigma + V.slice(d), W, ld))
      return List::create(_["ok"] = false);
    logdetSV += ld; Wst[d] = W;
    vec u = W * Theta.col(d);
    for (uword m = 0; m < nb; ++m) {
      const double zm = Zmat(d, cov_idx[m] - 1);
      const uword  km = coord_idx[m] - 1;
      c[m] += zm * u[km];
      for (uword j = 0; j <= m; ++j)
        A(m, j) += zm * Zmat(d, cov_idx[j] - 1) * W(km, coord_idx[j] - 1);
    }
  }
  A = symmatl(A);
  mat Ainv; double logdetA;
  if (!sym_inv(A, Ainv, logdetA)) return List::create(_["ok"] = false);
  vec bhat = Ainv * c;
  double quad = 0.0;
  for (uword d = 0; d < D; ++d) {
    vec mu(K1, fill::zeros);
    for (uword m = 0; m < nb; ++m)
      mu[coord_idx[m] - 1] += Zmat(d, cov_idx[m] - 1) * bhat[m];
    vec r = Theta.col(d) - mu;
    quad += as_scalar(r.t() * Wst[d] * r);
  }
  const double n_eff = (double)(D * K1) - (double)nb;
  return List::create(
    _["ok"] = true,
    _["nll"] = 0.5 * (logdetSV + logdetA + quad + n_eff * LOG2PI),
    _["b"] = bhat, _["bcov"] = Ainv);
}



// -----------------------------------------------------------------------------
// Analytic REML objective + gradient, DIAGONAL Sigma only.
//
// theta = log of the K1 variances, so Sigma = diag(exp(theta)) and
// dSigma/dtheta_k = c_k * E_kk with c_k = exp(theta_k), a rank-one derivative.
// The standard REML derivative is
//
//   d(-2 logL_R)/dtheta_k = sum_d tr(W_d G_k)
//                         - sum_d (W_d r_d)' G_k (W_d r_d)
//                         - tr(A^{-1} sum_d X_d' W_d G_k W_d X_d)
//
// which for a rank-one G_k collapses to
//
//   c_k * [ sum_d W_d(k,k) - sum_d u_d(k)^2 - tr(A^{-1} B_k) ]
//
// with u_d = W_d r_d and B_k(m,n) = sum_d z_dm z_dn W_d(k_m,k) W_d(k,k_n).
// Exact gradients remove the finite-difference failure near the variance floor,
// which is where nlminb was stopping early.
// -----------------------------------------------------------------------------
// [[Rcpp::export]]
List reml_diag_obj_grad_cpp(const arma::vec& theta, const arma::mat& Theta,
                            const arma::cube& V, const arma::mat& Zmat,
                            const arma::uvec& cov_idx, const arma::uvec& coord_idx) {

  const uword K1 = Theta.n_rows, D = Theta.n_cols, nb = cov_idx.n_elem;
  const vec cvar = exp(theta);
  const mat Sigma = diagmat(cvar);

  mat A(nb, nb, fill::zeros); vec cvec(nb, fill::zeros);
  double logdetSV = 0.0;
  std::vector<mat> Wst(D);

  for (uword d = 0; d < D; ++d) {
    mat W; double ld;
    if (!sym_inv(Sigma + V.slice(d), W, ld))
      return List::create(_["ok"] = false, _["value"] = datum::inf);
    logdetSV += ld; Wst[d] = W;
    vec u = W * Theta.col(d);
    for (uword m = 0; m < nb; ++m) {
      const double zm = Zmat(d, cov_idx[m] - 1);
      const uword  km = coord_idx[m] - 1;
      cvec[m] += zm * u[km];
      for (uword j = 0; j <= m; ++j)
        A(m, j) += zm * Zmat(d, cov_idx[j] - 1) * W(km, coord_idx[j] - 1);
    }
  }
  A = symmatl(A);
  mat Ainv; double logdetA;
  if (!sym_inv(A, Ainv, logdetA))
    return List::create(_["ok"] = false, _["value"] = datum::inf);
  const vec bhat = Ainv * cvec;

  // second pass: residual quadratic form and the three gradient accumulators
  double quad = 0.0;
  vec trW(K1, fill::zeros), su2(K1, fill::zeros);
  cube B(nb, nb, K1, fill::zeros);

  for (uword d = 0; d < D; ++d) {
    const mat& W = Wst[d];
    vec mu(K1, fill::zeros);
    for (uword m = 0; m < nb; ++m)
      mu[coord_idx[m] - 1] += Zmat(d, cov_idx[m] - 1) * bhat[m];
    const vec r = Theta.col(d) - mu;
    const vec u = W * r;
    quad += dot(r, u);
    for (uword k = 0; k < K1; ++k) { trW[k] += W(k, k); su2[k] += u[k] * u[k]; }
    for (uword m = 0; m < nb; ++m) {
      const double zm = Zmat(d, cov_idx[m] - 1);
      const uword  km = coord_idx[m] - 1;
      for (uword j = 0; j <= m; ++j) {
        const double zz = zm * Zmat(d, cov_idx[j] - 1);
        const uword  kj = coord_idx[j] - 1;
        for (uword k = 0; k < K1; ++k)
          B(m, j, k) += zz * W(km, k) * W(k, kj);
      }
    }
  }

  vec g(K1);
  for (uword k = 0; k < K1; ++k) {
    mat Bk = symmatl(B.slice(k));
    g[k] = 0.5 * cvar[k] * (trW[k] - su2[k] - accu(Ainv % Bk));
  }

  const double n_eff = (double)(D * K1) - (double)nb;
  return List::create(_["ok"] = true,
                      _["value"] = 0.5 * (logdetSV + logdetA + quad + n_eff * LOG2PI),
                      _["grad"] = g);
}

// =============================================================================
// STAGE 2 : cis screen
//
// Everything except the three GEMMs is
// SNP-independent; the per-SNP work is a Schur complement and one K1 x K1 solve.
// =============================================================================
// [[Rcpp::export]]
List screen_cpp(const arma::mat& Theta, const arma::cube& W, const arma::mat& Zmat,
                const arma::uvec& cov_idx, const arma::uvec& coord_idx,
                const arma::mat& Gmat) {

  const uword K1 = Theta.n_rows, D = Theta.n_cols, nb = cov_idx.n_elem;
  const uword S = Gmat.n_cols, K2 = K1 * K1;

  mat Wflat(D, K2), M(D, nb * K1), U(D, K1);
  mat Sbb(nb, nb, fill::zeros); vec tb(nb, fill::zeros);

  for (uword d = 0; d < D; ++d) {
    const mat& Wd = W.slice(d);
    Wflat.row(d) = vectorise(Wd).t();
    vec u = Wd * Theta.col(d);
    U.row(d) = u.t();
    // M.row(d) holds vec( X_d' W_d ), an nb x K1 block in column-major order
    for (uword k = 0; k < K1; ++k)
      for (uword m = 0; m < nb; ++m)
        M(d, k * nb + m) = Zmat(d, cov_idx[m] - 1) * Wd(coord_idx[m] - 1, k);
    for (uword m = 0; m < nb; ++m) {
      const double zm = Zmat(d, cov_idx[m] - 1);
      const uword  km = coord_idx[m] - 1;
      tb[m] += zm * u[km];
      for (uword j = 0; j <= m; ++j)
        Sbb(m, j) += zm * Zmat(d, cov_idx[j] - 1) * Wd(km, coord_idx[j] - 1);
    }
  }
  Sbb = symmatl(Sbb);
  mat Sbb_inv; double ldA;
  if (!sym_inv(Sbb, Sbb_inv, ldA)) stop("S_bb singular: nuisance design rank deficient.");
  vec Sbb_inv_tb = Sbb_inv * tb;

  mat Mall   = Gmat.t() * M;                      // S x (nb*K1)
  mat Sggall = (Gmat % Gmat).t() * Wflat;         // S x K2
  mat tgall  = Gmat.t() * U;                      // S x K1

  mat beta(K1, S); beta.fill(datum::nan);
  mat se(K1, S);   se.fill(datum::nan);
  vec chisq(S);    chisq.fill(datum::nan);
  // DYNAMIC test: Wald on coordinates 2..K1 only (0-based 1..K1-1), i.e. the
  // context slopes, with the main-effect coordinate estimated jointly as a
  // nuisance. Coordinate 1 is the intercept (Stage 1 puts the all-ones column
  // first), so this is the test of gamma = 0 with beta free.
  vec dyn(S);      dyn.fill(datum::nan);

  for (uword s = 0; s < S; ++s) {
    mat Sbg  = reshape(Mall.row(s), nb, K1);
    mat Prec = reshape(Sggall.row(s), K1, K1);
    Prec -= Sbg.t() * (Sbb_inv * Sbg);
    Prec = 0.5 * (Prec + Prec.t());
    mat Vb; double ld;
    if (!sym_inv(Prec, Vb, ld)) continue;
    vec dv = Vb.diag();
    if (!dv.is_finite() || dv.min() <= 0.0) continue;
    vec bh = Vb * (tgall.row(s).t() - Sbg.t() * Sbb_inv_tb);
    beta.col(s) = bh;
    se.col(s)   = sqrt(dv);
    chisq[s]    = as_scalar(bh.t() * Prec * bh);
    if (K1 >= 2) {
      mat Vs = Vb.submat(1, 1, K1 - 1, K1 - 1); mat Vsi; double ld2;
      if (sym_inv(Vs, Vsi, ld2)) {
        vec bs = bh.subvec(1, K1 - 1);
        dyn[s] = as_scalar(bs.t() * Vsi * bs);
      }
    }
  }
  return List::create(_["beta"] = beta, _["se"] = se, _["chisq"] = chisq,
                      _["dyn"] = dyn);
}


// =============================================================================
// PERMUTATION
//
// The SNP-independent blocks (Wflat, M, U, Sbb, tb) depend only on W_d, Zmat and
// Theta, none of which a genotype permutation touches, so they are built ONCE
// and only the three GEMMs and the per-SNP solve are repeated.
//
// perms : nperm x D integer matrix of 1-based donor orderings, generated in R so
//         the run is reproducible from a seed.
// probe : 1-based SNP index per replicate, kept for an independent KS test.
//
// Returns rejection COUNTS per coordinate (K1 rows) plus the joint test (last
// row), for each alpha and replicate, and the p-values at the probe SNP.
// =============================================================================
// [[Rcpp::export]]
List permute_cpp(const arma::mat& Theta, const arma::cube& W, const arma::mat& Zmat,
                 const arma::uvec& cov_idx, const arma::uvec& coord_idx,
                 const arma::mat& Gmat, const arma::umat& perms,
                 const arma::vec& alphas, const arma::uvec& probe) {

  const uword K1 = Theta.n_rows, D = Theta.n_cols, nb = cov_idx.n_elem;
  const uword S = Gmat.n_cols, K2 = K1 * K1;
  const uword B = perms.n_rows, nA = alphas.n_elem;

  mat Wflat(D, K2), M(D, nb * K1), U(D, K1);
  mat Sbb(nb, nb, fill::zeros); vec tb(nb, fill::zeros);
  for (uword d = 0; d < D; ++d) {
    const mat& Wd = W.slice(d);
    Wflat.row(d) = vectorise(Wd).t();
    vec u = Wd * Theta.col(d);
    U.row(d) = u.t();
    for (uword k = 0; k < K1; ++k)
      for (uword m = 0; m < nb; ++m)
        M(d, k * nb + m) = Zmat(d, cov_idx[m] - 1) * Wd(coord_idx[m] - 1, k);
    for (uword m = 0; m < nb; ++m) {
      const double zm = Zmat(d, cov_idx[m] - 1);
      const uword  km = coord_idx[m] - 1;
      tb[m] += zm * u[km];
      for (uword j = 0; j <= m; ++j)
        Sbb(m, j) += zm * Zmat(d, cov_idx[j] - 1) * Wd(km, coord_idx[j] - 1);
    }
  }
  Sbb = symmatl(Sbb);
  mat Sbb_inv; double ldA;
  if (!sym_inv(Sbb, Sbb_inv, ldA)) stop("S_bb singular: nuisance design rank deficient.");
  vec Sbb_inv_tb = Sbb_inv * tb;

  cube rej(K1 + 1, nA, B, fill::zeros);
  mat  pone(K1 + 1, B); pone.fill(datum::nan);
  umat ntest(K1 + 1, B, fill::zeros);
  // per-replicate MINIMUM p over the SNPs tested, per coordinate and joint:
  // the null distribution for a FastQTL-style gene-level permutation p-value
  mat  minp(K1 + 1, B); minp.fill(1.0);
  vec  minp_dyn(B); minp_dyn.fill(1.0);

  mat Gp(D, S);
  for (uword b = 0; b < B; ++b) {
    for (uword d = 0; d < D; ++d) Gp.row(d) = Gmat.row(perms(b, d) - 1);

    mat Mall   = Gp.t() * M;
    mat Sggall = (Gp % Gp).t() * Wflat;
    mat tgall  = Gp.t() * U;

    for (uword s = 0; s < S; ++s) {
      mat Sbg  = reshape(Mall.row(s), nb, K1);
      mat Prec = reshape(Sggall.row(s), K1, K1);
      Prec -= Sbg.t() * (Sbb_inv * Sbg);
      Prec = 0.5 * (Prec + Prec.t());
      mat Vb; double ld;
      if (!sym_inv(Prec, Vb, ld)) continue;
      vec dv = Vb.diag();
      if (!dv.is_finite() || dv.min() <= 0.0) continue;
      vec bh = Vb * (tgall.row(s).t() - Sbg.t() * Sbb_inv_tb);

      double cs = as_scalar(bh.t() * Prec * bh);
      double pj = R::pchisq(cs, (double)K1, 0, 0);

      for (uword k = 0; k < K1; ++k) {
        double z = bh[k] / std::sqrt(dv[k]);
        double pk = 2.0 * R::pnorm(-std::fabs(z), 0.0, 1.0, 1, 0);
        for (uword a = 0; a < nA; ++a) if (pk < alphas[a]) rej(k, a, b) += 1.0;
        ntest(k, b) += 1;
        if (pk < minp(k, b)) minp(k, b) = pk;
        if (s == probe[b] - 1) pone(k, b) = pk;
      }
      for (uword a = 0; a < nA; ++a) if (pj < alphas[a]) rej(K1, a, b) += 1.0;
      ntest(K1, b) += 1;
      if (pj < minp(K1, b)) minp(K1, b) = pj;
      if (K1 >= 2) {
        mat Vs = Vb.submat(1, 1, K1 - 1, K1 - 1); mat Vsi; double ld2;
        if (sym_inv(Vs, Vsi, ld2)) {
          vec bs = bh.subvec(1, K1 - 1);
          double pdn = R::pchisq(as_scalar(bs.t() * Vsi * bs), (double)(K1 - 1), 0, 0);
          if (pdn < minp_dyn[b]) minp_dyn[b] = pdn;
        }
      }
      if (s == probe[b] - 1) pone(K1, b) = pj;
    }
  }
  return List::create(_["rej"] = rej, _["ntest"] = ntest, _["p_probe"] = pone,
                      _["min_p"] = minp, _["min_p_dyn"] = minp_dyn);
}
