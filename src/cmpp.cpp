// Direct parametric models of two cumulative incidence functions (Jeong and Fine 2006, 2007).
//
//   F_k(t; z) = 1 - {1 + alpha_k w}^(-1 / alpha_k),   w = tau_k exp(z' beta_k) {exp(rho_k t) - 1} / rho_k
//
// (Jeong and Fine 2007, generalized odds rate model with Gompertz baseline). alpha = 1: proportional odds; alpha -> 0:
// proportional subdistribution hazards, F = 1 - exp(-w); without covariates this is the model of Jeong and Fine (2006).
// Log-likelihood: sum over the subjects of log f_k(t) for an event of type k and of log{1 - F_1(t) - F_2(t)} for a censored
// one. Gradient and Hessian are exact: second-order forward differentiation in the four quantities (alpha, tau, rho, eta).
#include <cmath>
#include <vector>

#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>

namespace {

constexpr int NV = 4;                                 // alpha, tau, rho, eta
inline int at(int i, int j) { return i >= j ? i * (i + 1) / 2 + j : j * (j + 1) / 2 + i; }

template <bool H>                                     // H: with second derivatives
struct Jet {                                          // value, gradient, lower triangle of the Hessian
  double v = 0.0, g[NV] = {0.0}, h[NV * (NV + 1) / 2] = {0.0};
};
template <bool H> Jet<H> variable(double v, int i) { Jet<H> a; a.v = v; a.g[i] = 1.0; return a; }
template <bool H> Jet<H> operator+(Jet<H> a, const Jet<H>& b) {
  a.v += b.v;
  for (int i = 0; i < NV; ++i) a.g[i] += b.g[i];
  if (H) for (int i = 0; i < NV * (NV + 1) / 2; ++i) a.h[i] += b.h[i];
  return a;
}
template <bool H> Jet<H> operator*(double c, Jet<H> a) {
  a.v *= c;
  for (double& x : a.g) x *= c;
  if (H) for (double& x : a.h) x *= c;
  return a;
}
template <bool H> Jet<H> operator-(const Jet<H>& a, const Jet<H>& b) { return a + (-1.0) * b; }
template <bool H> Jet<H> operator*(const Jet<H>& a, const Jet<H>& b) {
  Jet<H> c;
  c.v = a.v * b.v;
  for (int i = 0; i < NV; ++i) c.g[i] = a.v * b.g[i] + b.v * a.g[i];
  if (H) for (int i = 0; i < NV; ++i)
    for (int j = 0; j <= i; ++j) c.h[at(i, j)] = a.v * b.h[at(i, j)] + b.v * a.h[at(i, j)] + a.g[i] * b.g[j] + a.g[j] * b.g[i];
  return c;
}
template <bool H> Jet<H> chain(const Jet<H>& a, double f, double f1, double f2) {   // f(a) from f, f' and f'' at a.v
  Jet<H> c;
  c.v = f;
  for (int i = 0; i < NV; ++i) c.g[i] = f1 * a.g[i];
  if (H) for (int i = 0; i < NV; ++i)
    for (int j = 0; j <= i; ++j) c.h[at(i, j)] = f1 * a.h[at(i, j)] + f2 * a.g[i] * a.g[j];
  return c;
}
template <bool H> Jet<H> jexp(const Jet<H>& a) { const double e = std::exp(a.v); return chain(a, e, e, e); }

// {exp(x) - 1} / x, by its power series near 0
template <bool H> Jet<H> expm1_ratio(const Jet<H>& a) {
  const double x = a.v;
  if (std::fabs(x) < 0.2) {
    double f = 0.0, f1 = 0.0, f2 = 0.0, c = 1.0;            // c = 1 / (n + 1)!
    double pw[16]; pw[0] = 1.0;
    for (int n = 1; n < 16; ++n) pw[n] = pw[n - 1] * x;
    for (int n = 0; n < 16; ++n) {
      c /= n + 1;
      f += c * pw[n];
      if (n >= 1) f1 += n * c * pw[n - 1];
      if (n >= 2) f2 += n * (n - 1) * c * pw[n - 2];
    }
    return chain(a, f, f1, f2);
  }
  const double e = std::exp(x), f = std::expm1(x) / x, f1 = (e - f) / x;
  return chain(a, f, f1, (e - 2.0 * f1) / x);
}
// log(1 + y) / y, by its power series near 0
template <bool H> Jet<H> log1p_ratio(const Jet<H>& a) {
  const double y = a.v;
  if (std::fabs(y) < 0.1) {
    double f = 0.0, f1 = 0.0, f2 = 0.0, pw[20];
    pw[0] = 1.0;
    for (int n = 1; n < 20; ++n) pw[n] = pw[n - 1] * y;
    for (int n = 0; n < 20; ++n) {
      const double c = (n % 2 ? -1.0 : 1.0) / (n + 1);
      f += c * pw[n];
      if (n >= 1) f1 += n * c * pw[n - 1];
      if (n >= 2) f2 += n * (n - 1) * c * pw[n - 2];
    }
    return chain(a, f, f1, f2);
  }
  const double q = 1.0 / (1.0 + y), f = std::log1p(y) / y, f1 = (q - f) / y;
  return chain(a, f, f1, (-q * q - 2.0 * f1) / y);
}

template <bool H> struct Cause { Jet<H> lambda, log_f; bool ok; };               // lambda = -log(1 - F)
template <bool H> Cause<H> cause_at(double alpha, double tau, double rho, double eta, double t) {
  Cause<H> r;
  r.ok = alpha >= 0.0 && tau > 0.0;
  if (!r.ok) return r;
  const Jet<H> a = variable<H>(alpha, 0), u = variable<H>(tau, 1), b = variable<H>(rho, 2), e = variable<H>(eta, 3);
  const Jet<H> w = jexp(e) * u * (t * expm1_ratio(t * b)), y = a * w;
  r.lambda = w * log1p_ratio(y);
  const double q = 1.0 / (1.0 + y.v);
  r.log_f = chain(u, std::log(tau), 1.0 / tau, -1.0 / (tau * tau)) + e + t * b - chain(y, std::log1p(y.v), q, -q * q) - r.lambda;
  r.ok = std::isfinite(r.lambda.v) && std::isfinite(r.log_f.v);
  return r;
}

}  // namespace

// theta: for each cause (alpha,) tau, rho, beta; model 0: alpha free, 1: alpha = 1, 2: alpha = 0.
// Value: list(log-likelihood, gradient, Hessian (NA without H), number of subjects with F_1 + F_2 >= 1 at their time)
template <bool H>
static SEXP loglik(SEXP theta, SEXP time, SEXP cause, SEXP X, SEXP model) {
  const int n = Rf_length(time), m = Rf_asInteger(model), p = n > 0 ? Rf_length(X) / n : 0;
  const int q = (m == 0 ? 3 : 2), per = q + p, P = 2 * per;
  if (Rf_length(theta) != P) Rf_error("the parameter vector must have %d values, not %d", P, Rf_length(theta));
  const double *th = REAL(theta), *t = REAL(time), *x = REAL(X);
  const int* cs = INTEGER(cause);
  SEXP out = PROTECT(Rf_allocVector(VECSXP, 4)), g = PROTECT(Rf_allocVector(REALSXP, P)), hh = PROTECT(Rf_allocMatrix(REALSXP, P, P));
  double *G = REAL(g), *HH = REAL(hh), ll = 0.0;
  for (int i = 0; i < P; ++i) G[i] = 0.0;
  for (int i = 0; i < P * P; ++i) HH[i] = 0.0;
  int over = 0;
  bool ok = true;
  for (int i = 0; i < n; ++i) {
    Cause<H> c[2];
    for (int k = 0; k < 2; ++k) {
      const double* a = th + k * per;
      double eta = 0.0;
      for (int j = 0; j < p; ++j) eta += a[q + j] * x[i + static_cast<R_xlen_t>(j) * n];
      c[k] = m == 0 ? cause_at<H>(a[0], a[1], a[2], eta, t[i]) : cause_at<H>(m == 1 ? 1.0 : 0.0, a[0], a[1], eta, t[i]);
      ok = ok && c[k].ok;
    }
    if (!ok) break;
    const double S = 1.0 + std::expm1(-c[0].lambda.v) + std::expm1(-c[1].lambda.v);
    if (!(S > 0.0)) ++over;
    double lg[2 * NV] = {0.0}, lh[2 * NV][2 * NV] = {{0.0}};     // derivatives in the local quantities of both causes
    if (cs[i] > 0) {
      const int k = cs[i] - 1;
      const Jet<H>& f = c[k].log_f;
      ll += f.v;
      for (int u = 0; u < NV; ++u) {
        lg[k * NV + u] = f.g[u];
        if (H) for (int v = 0; v < NV; ++v) lh[k * NV + u][k * NV + v] = f.h[at(u, v)];
      }
    } else {
      if (!(S > 0.0)) { ok = false; break; }
      ll += std::log(S);
      for (int k = 0; k < 2; ++k) {
        const double e = std::exp(-c[k].lambda.v);
        const Jet<H> s = chain(c[k].lambda, e, -e, e);
        for (int u = 0; u < NV; ++u) {
          lg[k * NV + u] = s.g[u] / S;
          if (H) for (int v = 0; v < NV; ++v) lh[k * NV + u][k * NV + v] = s.h[at(u, v)] / S;
        }
      }
      if (H) for (int u = 0; u < 2 * NV; ++u) for (int v = 0; v < 2 * NV; ++v) lh[u][v] -= lg[u] * lg[v];
    }
    // to the parameters: eta stands for p coefficients
    auto each = [&](int u, auto&& f) {
      const int k = u / NV, r = u % NV, from = k * per;
      if (r == 3) { for (int j = 0; j < p; ++j) f(from + q + j, x[i + static_cast<R_xlen_t>(j) * n]); }
      else if (m == 0) f(from + r, 1.0);
      else if (r > 0) f(from + r - 1, 1.0);
    };
    for (int u = 0; u < 2 * NV; ++u) {
      if (lg[u] != 0.0) each(u, [&](int a, double za) { G[a] += lg[u] * za; });
      if (H) for (int v = 0; v < 2 * NV; ++v)
        if (lh[u][v] != 0.0) each(u, [&](int a, double za) { each(v, [&](int b, double zb) { HH[a + b * P] += lh[u][v] * za * zb; }); });
    }
  }
  if (!ok || !std::isfinite(ll)) {
    ll = R_NegInf;
    for (int i = 0; i < P; ++i) G[i] = NA_REAL;
  }
  if (!H || ll == R_NegInf) for (int i = 0; i < P * P; ++i) HH[i] = NA_REAL;
  SET_VECTOR_ELT(out, 0, Rf_ScalarReal(ll));
  SET_VECTOR_ELT(out, 1, g);
  SET_VECTOR_ELT(out, 2, hh);
  SET_VECTOR_ELT(out, 3, Rf_ScalarInteger(over));
  UNPROTECT(3);
  return out;
}

extern "C" SEXP cmpp_loglik(SEXP theta, SEXP time, SEXP cause, SEXP X, SEXP model, SEXP second) {
  return Rf_asLogical(second) ? loglik<true>(theta, time, cause, X, model) : loglik<false>(theta, time, cause, X, model);
}

// Cumulative incidence, density and lambda = -log(1 - F) with its derivatives in (alpha, tau, rho, eta); one row per time
extern "C" SEXP cmpp_curve(SEXP par, SEXP time) {
  const double *a = REAL(par), *t = REAL(time);
  const int n = Rf_length(time);
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n, 3 + NV));
  double* o = REAL(out);
  for (int i = 0; i < n; ++i) {
    const Cause<false> c = cause_at<false>(a[0], a[1], a[2], a[3], t[i]);
    const R_xlen_t N = n;
    o[i] = c.ok ? -std::expm1(-c.lambda.v) : NA_REAL;
    o[i + N] = c.ok ? std::exp(c.log_f.v) : NA_REAL;
    o[i + 2 * N] = c.ok ? c.lambda.v : NA_REAL;
    for (int u = 0; u < NV; ++u) o[i + (3 + u) * N] = c.ok ? c.lambda.g[u] : NA_REAL;
  }
  UNPROTECT(1);
  return out;
}

// Cumulative incidence (or density) of one risk: one row per linear predictor eta, one column per time; par = (alpha, tau, rho)
extern "C" SEXP cmpp_risk(SEXP par, SEXP eta, SEXP time, SEXP density) {
  const double *a = REAL(par), *e = REAL(eta), *t = REAL(time);
  const int n = Rf_length(eta), m = Rf_length(time);
  const bool f = Rf_asLogical(density) != 0;
  SEXP out = PROTECT(Rf_allocMatrix(REALSXP, n, m));
  double* o = REAL(out);
  for (int j = 0; j < m; ++j)
    for (int i = 0; i < n; ++i) {
      const Cause<false> c = cause_at<false>(a[0], a[1], a[2], e[i], t[j]);
      o[i + static_cast<R_xlen_t>(j) * n] = !c.ok ? NA_REAL : f ? std::exp(c.log_f.v) : -std::expm1(-c.lambda.v);
    }
  UNPROTECT(1);
  return out;
}

static const R_CallMethodDef calls[] = {
  {"cmpp_loglik", (DL_FUNC) &cmpp_loglik, 6}, {"cmpp_curve", (DL_FUNC) &cmpp_curve, 2}, {"cmpp_risk", (DL_FUNC) &cmpp_risk, 4},
  {nullptr, nullptr, 0}};

extern "C" void R_init_cmpp(DllInfo* dll) {
  R_registerRoutines(dll, nullptr, calls, nullptr, nullptr);
  R_useDynamicSymbols(dll, FALSE);
  R_forceSymbols(dll, TRUE);
}
