// BayesActigraphy.cpp
// C++ (Rcpp) versions of the most expensive parts of the sampler: the censored Gaussian
// active likelihoods, the resting Poisson-mixture likelihood and the resting allocations.
// R's own C routines (R::dnorm, R::dpois, revsort, unif_rand) are used, so the random draws
// follow R's random-number stream.

#include <Rcpp.h>
#include <R_ext/Utils.h>   // revsort (the sort used inside R's sample.int with prob)
#include <cmath>
#include <map>
#include <vector>
using namespace Rcpp;

// logsumexp: m + log(sum(exp(x - m))), returning m when m is not finite.
// (R's sum() accumulates in long double; so does this.)
static double logsumexp_c(const std::vector<double>& x) {
  double m = R_NegInf;
  for (double v : x) if (v > m) m = v;
  if (!R_FINITE(m)) return m;
  long double s = 0;
  for (double v : x) s += std::exp(v - m);
  return m + std::log((double) s);
}

static double sum_ld(const std::vector<double>& x) {
  long double s = 0;
  for (double v : x) s += v;
  return (double) s;
}

// ---- Censored Gaussian active likelihood, exponential kernel ----
// Latent x ~ N(mu, sigma2 Sigma) with exponential kernel and no nugget, i.e. a stationary
// AR(1) with rho = exp(-1/l); y = max(x, 0). Forward recursion: positive minutes give exact
// normal transition densities; through a run of zeros the latent value is integrated over
// (-Inf, 0] on a grid of grid_n points, dense near 0 (x = -L u^2, trapezoid rule in u).
// The grid transition matrix K[i, j] = dnorm(grid[i]; mu + rho (grid[j] - mu), sdc) is kept
// between calls while (mu, sigma2, l, grid_n) is unchanged; stored column-major.
static std::vector<double> K_cache;
static double K_mu = NA_REAL, K_sigma2 = NA_REAL, K_l = NA_REAL;
static int K_n = -1;

static double censored_ll_ptr(const double* y, int n, double mu, double sigma2, double l, int grid_n) {
  if (n == 0) return 0.0;
  if (sigma2 <= 0 || l <= 0) return R_NegInf;
  for (int i = 0; i < n; i++) if (y[i] < 0) return R_NegInf;
  double rho = std::exp(-1.0 / l);
  double sd0 = std::sqrt(sigma2);
  double sdc = std::sqrt(sigma2 * (1 - rho * rho));
  if (!R_FINITE(sdc) || !(sdc > 0)) return R_NegInf;
  bool anyzero = false;
  for (int i = 0; i < n; i++) if (y[i] <= 0) { anyzero = true; break; }
  if (!anyzero) {
    double ll = R::dnorm(y[0], mu, sd0, 1);
    if (n > 1) {
      long double s = 0;
      for (int i = 1; i < n; i++) s += R::dnorm(y[i], mu + rho * (y[i - 1] - mu), sdc, 1);
      ll = ll + (double) s;
    }
    return ll;
  }
  // Grid on (-Inf, 0], dense near 0: x = -L u^2, u = seq(0, 1, length.out = grid_n)
  // (as R's seq computes it), trapezoid weights in u.
  double L = 10 * sd0 - std::min(mu, 0.0);
  std::vector<double> u(grid_n), grid(grid_n), w(grid_n), logw(grid_n);
  double by = 1.0 / (grid_n - 1);
  for (int i = 0; i < grid_n; i++) u[i] = (i == grid_n - 1) ? 1.0 : i * by;
  double du = u[1] - u[0];
  for (int i = 0; i < grid_n; i++) { grid[i] = -L * (u[i] * u[i]); w[i] = 2 * L * u[i] * du; }
  w[grid_n - 1] = w[grid_n - 1] / 2;
  for (int i = 0; i < grid_n; i++) logw[i] = std::log(w[i]);
  bool haveK = (K_n == grid_n && K_mu == mu && K_sigma2 == sigma2 && K_l == l);

  std::vector<double> msg(grid_n), tmp(grid_n), lv(grid_n);
  double ll = 0, last = NA_REAL, msg_log = 0;
  int a = 0;
  while (a < n) {
    bool zr = y[a] <= 0;
    int b = a;
    while (b + 1 < n && ((y[b + 1] <= 0) == zr)) b++;
    if (!zr) {                                   // run of positive minutes
      if (a == 0) {
        ll = ll + R::dnorm(y[0], mu, sd0, 1);
      } else {                                   // enters from a zero run
        for (int i = 0; i < grid_n; i++)
          lv[i] = std::log(msg[i]) + R::dnorm(y[a], mu + rho * (grid[i] - mu), sdc, 1) + logw[i];
        ll = ll + msg_log + logsumexp_c(lv);
      }
      if (b > a) {
        long double s = 0;
        for (int t = a + 1; t <= b; t++) s += R::dnorm(y[t], mu + rho * (y[t - 1] - mu), sdc, 1);
        ll = ll + (double) s;
      }
      last = y[b];
    } else {                                     // run of zeros: integrate over (-Inf, 0]
      for (int i = 0; i < grid_n; i++)
        lv[i] = (a == 0) ? R::dnorm(grid[i], mu, sd0, 1) : R::dnorm(grid[i], mu + rho * (last - mu), sdc, 1);
      msg_log = R_NegInf;
      for (int i = 0; i < grid_n; i++) if (lv[i] > msg_log) msg_log = lv[i];
      for (int i = 0; i < grid_n; i++) msg[i] = std::exp(lv[i] - msg_log);
      if (b > a) {
        if (!haveK) {
          K_cache.assign((size_t) grid_n * grid_n, 0.0);
          for (int j = 0; j < grid_n; j++) {
            double mj = mu + rho * (grid[j] - mu);
            double* Kj = &K_cache[(size_t) j * grid_n];
            for (int i = 0; i < grid_n; i++) Kj[i] = R::dnorm(grid[i], mj, sdc, 0);
          }
          K_mu = mu; K_sigma2 = sigma2; K_l = l; K_n = grid_n;
          haveK = true;
        }
        for (int t = a + 1; t <= b; t++) {
          for (int i = 0; i < grid_n; i++) tmp[i] = msg[i] * w[i];
          double cst = sum_ld(tmp);
          if (!R_FINITE(cst) || !(cst > 0)) return R_NegInf;
          msg_log = msg_log + std::log(cst);
          for (int j = 0; j < grid_n; j++) tmp[j] = msg[j] * w[j] / cst;
          std::fill(msg.begin(), msg.end(), 0.0);
          for (int j = 0; j < grid_n; j++) {         // msg = K %*% tmp
            double tj = tmp[j];
            if (tj == 0) continue;
            const double* Kj = &K_cache[(size_t) j * grid_n];
            for (int i = 0; i < grid_n; i++) msg[i] += Kj[i] * tj;
          }
        }
      }
      if (b == n - 1) {
        for (int i = 0; i < grid_n; i++) tmp[i] = msg[i] * w[i];
        ll = ll + msg_log + std::log(sum_ld(tmp));
      }
    }
    a = b + 1;
  }
  if (!R_FINITE(ll)) return R_NegInf;
  return ll;
}

// [[Rcpp::export]]
double cpp_censored_exp_loglik(NumericVector yseg, double mu, double sigma2, double l, int grid_n) {
  return censored_ll_ptr(yseg.begin(), yseg.size(), mu, sigma2, l, grid_n);
}

// Sum over the active intervals (s[j], s[j+1]] of the segmentation; interval j (1-based)
// has state start_state if j is odd, else the other.
// [[Rcpp::export]]
double cpp_all_active_exp_loglik(NumericVector y, IntegerVector s, int start_state,
                                      double mu, double sigma2, double l, int grid_n) {
  double ans = 0;
  for (int j = 1; j < s.size(); j++) {
    int st = ((j - 1) % 2 == 0) ? start_state : 3 - start_state;
    if (st == 1) ans = ans + censored_ll_ptr(y.begin() + s[j - 1], s[j] - s[j - 1], mu, sigma2, l, grid_n);
  }
  return ans;
}

// ---- Censored Gaussian active likelihood, Matern 3/2 kernel ----
// The Matern 3/2 process is Markov in (level, slope): for z = (x - mu) / sigma and
// lam = sqrt(3) / l, (z, z')_{t+1} = A (z, z')_t + e_t, e_t ~ N(0, Q), with
// A = exp(-lam) [[1 + lam, 1], [-lam^2, 1 - lam]], P_inf = diag(1, lam^2), Q = P_inf - A P_inf A'.
// A forward filter carries a normal belief for (z_t, z'_t): a positive minute observes z_t
// exactly; a zero minute contributes P(z_t <= -mu / sigma), and the truncated belief is
// replaced by the normal with the same mean and covariance (Gaussian approximation; exact
// when the interval has no zeros).
static double censored_m32_ll_ptr(const double* y, int n, double mu, double sigma2, double l) {
  if (n == 0) return 0.0;
  if (sigma2 <= 0 || l <= 0) return R_NegInf;
  for (int i = 0; i < n; i++) if (y[i] < 0) return R_NegInf;
  double sd0 = std::sqrt(sigma2), lam = std::sqrt(3.0) / l, e = std::exp(-lam);
  double A11 = e * (1 + lam), A12 = e, A21 = -e * lam * lam, A22 = e * (1 - lam);
  double I11 = 1.0, I22 = lam * lam;                        // P_inf = diag(1, lam^2)
  // Q = P_inf - A P_inf A'
  double Q11 = I11 - (A11 * A11 * I11 + A12 * A12 * I22);
  double Q12 = -(A11 * A21 * I11 + A12 * A22 * I22);
  double Q22 = I22 - (A21 * A21 * I11 + A22 * A22 * I22);
  double cth = -mu / sd0;
  double m1 = 0, m2 = 0, P11 = I11, P12 = 0, P22 = I22;
  long double ll = 0;
  for (int t = 0; t < n; t++) {
    if (t > 0) {
      double n1 = A11 * m1 + A12 * m2, n2 = A21 * m1 + A22 * m2;
      // A P A' + Q
      double B11 = A11 * P11 + A12 * P12, B12 = A11 * P12 + A12 * P22;
      double B21 = A21 * P11 + A22 * P12, B22 = A21 * P12 + A22 * P22;
      double N11 = B11 * A11 + B12 * A12 + Q11, N12 = B11 * A21 + B12 * A22 + Q12, N22 = B21 * A21 + B22 * A22 + Q22;
      m1 = n1; m2 = n2; P11 = N11; P12 = N12; P22 = N22;
    }
    double s2 = P11;
    if (!(s2 > 0)) return R_NegInf;
    double b = P12 / s2;
    if (y[t] > 0) {
      double u = (y[t] - mu) / sd0;
      ll += R::dnorm(y[t], mu + sd0 * m1, sd0 * std::sqrt(s2), 1);
      m2 = m2 + b * (u - m1); m1 = u;
      P22 = P22 - b * P12; P11 = 0; P12 = 0;
    } else {
      double s1 = std::sqrt(s2), a = (cth - m1) / s1;
      double lF = R::pnorm(a, 0.0, 1.0, 1, 1);
      ll += lF;
      double r = std::exp(R::dnorm(a, 0.0, 1.0, 1) - lF);
      double Ez = m1 - s1 * r;
      double Vz = s2 * (1 - a * r - r * r);
      if (Vz < 1e-12 * s2) Vz = 1e-12 * s2;
      m2 = m2 + b * (Ez - m1); m1 = Ez;
      P22 = P22 - b * b * s2 + b * b * Vz; P12 = b * Vz; P11 = Vz;
    }
  }
  double out = (double) ll;
  if (!R_FINITE(out)) return R_NegInf;
  return out;
}

// [[Rcpp::export]]
double cpp_censored_m32_loglik(NumericVector yseg, double mu, double sigma2, double l) {
  return censored_m32_ll_ptr(yseg.begin(), yseg.size(), mu, sigma2, l);
}

// [[Rcpp::export]]
double cpp_all_active_m32_loglik(NumericVector y, IntegerVector s, int start_state, double mu, double sigma2, double l) {
  double ans = 0;
  for (int j = 1; j < s.size(); j++) {
    int st = ((j - 1) % 2 == 0) ? start_state : 3 - start_state;
    if (st == 1) ans = ans + censored_m32_ll_ptr(y.begin() + s[j - 1], s[j] - s[j - 1], mu, sigma2, l);
  }
  return ans;
}

// ---- Resting state (Poisson mixture) ----
// Sum over minutes of logsumexp(log Pi + dpois(round(y), Lambda, log)); the per-value term is
// computed once per distinct value in the segment.
// [[Rcpp::export]]
double cpp_rest_loglik(NumericVector yseg, NumericVector Pi, NumericVector Lambda) {
  int Km = Pi.size();
  std::vector<double> logPi(Km), lp(Km);
  for (int k = 0; k < Km; k++) logPi[k] = std::log(Pi[k]);
  std::map<double, double> cache;
  double out = 0;
  for (int i = 0; i < yseg.size(); i++) {
    double v = std::nearbyint(yseg[i]);         // R's round(): half to even, like nearbyint
    auto it = cache.find(v);
    if (it == cache.end()) {
      for (int k = 0; k < Km; k++) lp[k] = logPi[k] + R::dpois(v, Lambda[k], 1);
      it = cache.emplace(v, logsumexp_c(lp)).first;
    }
    out = out + it->second;
  }
  return out;
}

// For each resting minute ii in idx, draw its mixture component with probabilities
// proportional to Pi * dpois(y_count[ii], Lambda), exactly as sample.int(K, 1, prob = p) does
// in R (normalise by the sum, sort decreasing with revsort, invert one unif_rand() along the
// cumulative sum), so the draws follow R's random-number stream. The sorted probability
// vector is computed once per distinct count.
// [[Rcpp::export]]
IntegerVector cpp_sample_allocations(NumericVector y_count, IntegerVector idx,
                                          NumericVector Pi, NumericVector Lambda, IntegerVector z) {
  IntegerVector out = clone(z);
  int Km = Pi.size();
  std::vector<double> logPi(Km), lp(Km);
  for (int k = 0; k < Km; k++) logPi[k] = std::log(Pi[k]);
  std::map<double, std::pair<std::vector<double>, std::vector<int> > > cache;
  for (int r = 0; r < idx.size(); r++) {
    int ii = idx[r] - 1;
    double yv = y_count[ii];
    auto it = cache.find(yv);
    if (it == cache.end()) {
      double m = R_NegInf;
      for (int k = 0; k < Km; k++) { lp[k] = logPi[k] + R::dpois(yv, Lambda[k], 1); if (lp[k] > m) m = lp[k]; }
      if (!R_FINITE(m)) stop("All categorical log-probabilities are non-finite");
      std::vector<double> p(Km);
      std::vector<int> perm(Km);
      double sum = 0;                            // R's FixupProb: plain double sum of p > 0
      for (int k = 0; k < Km; k++) { p[k] = std::exp(lp[k] - m); if (p[k] > 0) sum += p[k]; }
      for (int k = 0; k < Km; k++) { p[k] /= sum; perm[k] = k + 1; }
      revsort(p.data(), perm.data(), Km);
      it = cache.emplace(yv, std::make_pair(p, perm)).first;
    }
    const std::vector<double>& p = it->second.first;
    const std::vector<int>& perm = it->second.second;
    double rT = unif_rand(), mass = 0;           // R's ProbSampleNoReplace, one draw
    int j;
    for (j = 0; j < Km - 1; j++) { mass += p[j]; if (rT <= mass) break; }
    out[ii] = perm[j];
  }
  return out;
}
