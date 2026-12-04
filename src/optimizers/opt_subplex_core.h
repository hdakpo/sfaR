#ifndef FRONTIER_OPT_SUBPLEX_CORE_HPP
#define FRONTIER_OPT_SUBPLEX_CORE_HPP

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <numeric>
#include <vector>

namespace frontieropt {
namespace subplex {

// Trace status used for non-terminal, in-progress major-iteration rows.
static constexpr int kTraceInProgress = 999;

struct Options {
  double reltol = 1e-8;
  int maxnfe = 1000;
  bool maximize = false;

  double alpha = 1.0; // reflection coefficient, alpha > 0
  double beta = 0.5;  // contraction coefficient, 0 < beta < 1
  double gamma = 2.0; // expansion coefficient, gamma > 1
  double delta = 0.5; // shrinkage coefficient, 0 < delta < 1
  double psi = 0.25;  // simplex reduction coefficient, 0 < psi < 1
  double omega = 0.1; // step reduction coefficient, 0 < omega < 1

  // Convergence uses a mixed absolute/relative step criterion:
  //   max_i max(|dx_i|, psi * |step_i|)
  //       <= xatol + reltol * max(|x_i|, 1).
  // This is less brittle than a purely relative criterion when parameters are
  // close to zero.
  // The historical Subplex behavior is recovered with
  // xatol = 0.
  double xatol = 0.0;

  // Minimum absolute perturbation used when creating a simplex vertex.
  // This prevents degenerate simplices when user-provided step sizes are too
  // small to change a coordinate in floating-point arithmetic.
  double simplex_min_step = std::sqrt(std::numeric_limits<double>::epsilon());

  // Optional stagnation detector.
  // If stagnation_window > 1, optimization stops when the relative improvement
  // in the best signed objective over the last stagnation_window major
  // iterations is below stagnation_reltol.
  int stagnation_window = 0;
  double stagnation_reltol = 1e-12;

  int nsmin = 0; // default set from n: min(2, n)
  int nsmax = 0; // default set from n: min(5, n)

  bool has_fstop = false;
  double fstop = 0.0;

  double bad_value = 1e100;

  bool keep_trace = false;
  int trace_every = 1;

  std::function<void()> interrupt_callback;
  std::function<void(int outer_iter, int nfe, double value,
                     double step_criterion, int status)>
      trace_callback;
};

struct TraceRow {
  int outer_iter = 0;
  int nfe = 0;
  double value = std::numeric_limits<double>::quiet_NaN();
  double step_criterion = std::numeric_limits<double>::quiet_NaN();
  int status = 0;
};

struct Result {
  std::vector<double> par;
  double value = std::numeric_limits<double>::quiet_NaN();
  double signed_value = std::numeric_limits<double>::quiet_NaN();
  int nfe = 0;
  int outer_iterations = 0;
  int iflag = -2;
  double final_step_criterion = std::numeric_limits<double>::quiet_NaN();
  double final_abs_step = std::numeric_limits<double>::quiet_NaN();
  double final_scaled_step = std::numeric_limits<double>::quiet_NaN();
  bool stagnation_detected = false;
  std::vector<double> final_step;
  std::vector<TraceRow> trace;
};

inline const char *status_message(int iflag) {
  switch (iflag) {
  case -2:
    return "invalid input";
  case -1:
    return "maximum number of function evaluations exceeded";
  case 0:
    return "relative parameter tolerance satisfied";
  case 1:
    return "limit of machine precision reached";
  case 2:
    return "target objective value fstop reached";
  case 3:
    return "objective improvement stagnation detected";
  default:
    return "unknown subplex status";
  }
}

namespace detail {

inline bool is_finite(double x) { return std::isfinite(x); }

inline double euclidean_distance(const std::vector<double> &x,
                                 const std::vector<double> &y) {
  // Stable Euclidean distance.
  // std::hypot avoids overflow/underflow better than a naive sum of squares
  // while keeping the core independent of Eigen.
  const std::size_t n = std::min(x.size(), y.size());
  double out = 0.0;
  for (std::size_t i = 0; i < n; ++i) {
    out = std::hypot(out, x[i] - y[i]);
  }
  return out;
}

inline void order_simplex(const std::vector<double> &fs, int &il, int &is,
                          int &ih) {
  const int npts = static_cast<int>(fs.size());
  il = 0;
  ih = 0;

  // Objective values should already be finite because eval_signed() maps
  // invalid evaluations to bad_value.
  // Keep the ordering robust anyway: NaNs are treated as worst values if they
  // ever leak into the simplex.
  auto less_value = [](double a, double b) {
    if (!std::isfinite(a))
      return false;
    if (!std::isfinite(b))
      return true;
    return a < b;
  };
  auto greater_value = [](double a, double b) {
    if (!std::isfinite(a))
      return true;
    if (!std::isfinite(b))
      return false;
    return a > b;
  };

  for (int j = 1; j < npts; ++j) {
    if (less_value(fs[j], fs[il]))
      il = j;
    if (greater_value(fs[j], fs[ih]))
      ih = j;
  }

  // Nelder-Mead needs the worst (ih) and second-worst (is).
  // If all objective values are tied, il and ih may coincide;
  // choose any different vertex as the second-worst.
  // This is a valid degenerate-simplex ordering and the usual shrink/tolerance
  // logic will handle it.
  is = (ih == 0) ? 1 : 0;
  for (int j = 0; j < npts; ++j) {
    if (j == ih)
      continue;
    if (greater_value(fs[j], fs[is]))
      is = j;
  }
}

inline std::vector<double>
centroid_without(const std::vector<std::vector<double>> &s, int ih, int ns) {
  std::vector<double> c(ns, 0.0);
  for (int j = 0; j < ns + 1; ++j) {
    if (j == ih)
      continue;
    for (int i = 0; i < ns; ++i)
      c[i] += s[j][i];
  }
  for (int i = 0; i < ns; ++i)
    c[i] /= static_cast<double>(ns);
  return c;
}

inline std::vector<double> new_point(int ns, double coef,
                                     const std::vector<double> &xbase,
                                     const std::vector<double> &xold,
                                     bool &small) {
  std::vector<double> xnew(ns);
  bool eqbase = true;
  bool eqold = true;

  for (int i = 0; i < ns; ++i) {
    xnew[i] = xbase[i] + coef * (xbase[i] - xold[i]);
    eqbase = eqbase && (xnew[i] == xbase[i]);
    eqold = eqold && (xnew[i] == xold[i]);
  }
  small = eqbase || eqold;
  return xnew;
}

inline bool start_simplex(int n, const std::vector<double> &x,
                          const std::vector<double> &step, int ns,
                          const std::vector<int> &ips, double simplex_min_step,
                          std::vector<std::vector<double>> &s) {
  // n is kept in the signature to mirror the original SUBPLEX routines and
  // document the ambient dimension;
  // the subspace dimension is ns.
  (void)n;
  s.assign(ns + 1, std::vector<double>(ns, 0.0));

  for (int i = 0; i < ns; ++i)
    s[0][i] = x[ips[i]];

  bool small = false;
  for (int j = 1; j < ns + 1; ++j) {
    s[j] = s[0];
    const int coord = j - 1;
    const int original_index = ips[coord];
    const double old = s[j][coord];

    double h = step[original_index];
    if (!is_finite(h) || h == 0.0) {
      h = simplex_min_step * std::max(std::fabs(x[original_index]), 1.0);
    }

    s[j][coord] = old + h;

    if (s[j][coord] == old) {
      const double fallback = simplex_min_step * std::max(std::fabs(old), 1.0);
      s[j][coord] = old + (h >= 0.0 ? fallback : -fallback);
    }

    if (s[j][coord] == old)
      small = true;
  }
  return small;
}

inline std::vector<int>
sort_decreasing_indices(const std::vector<double> &xkey) {
  const int n = static_cast<int>(xkey.size());
  std::vector<int> ix(n);
  for (int i = 0; i < n; ++i)
    ix[i] = i;
  std::stable_sort(ix.begin(), ix.end(),
                   [&](int a, int b) { return xkey[a] > xkey[b]; });
  return ix;
}

inline std::vector<int> partx(int n, const std::vector<int> &ip,
                              const std::vector<double> &absdx, int nsmin,
                              int nsmax) {
  std::vector<int> nsvals;
  nsvals.reserve(static_cast<std::size_t>((n + nsmin - 1) / nsmin));

  int nused = 0;
  int nleft = n;
  double asleft = std::accumulate(absdx.begin(), absdx.end(), 0.0);

  while (nused < n) {
    double as1 = 0.0;
    for (int i = 0; i < nsmin - 1; ++i) {
      as1 += absdx[ip[nused + i]];
    }

    double gapmax = -1.0;
    double as1max = 0.0;
    // Safe default if no candidate split improves the greedy gap.
    // This should be rare after validate_subspace_sizes(), but keeps the
    // partitioning well-defined for extreme or nearly tied step patterns.
    int best_ns = nsmin;
    const int upper = std::min(nsmax, nleft);

    for (int ns1 = nsmin; ns1 <= upper; ++ns1) {
      as1 += absdx[ip[nused + ns1 - 1]];
      const int ns2 = nleft - ns1;
      if (ns2 > 0) {
        const int needed = ((ns2 - 1) / nsmax + 1) * nsmin;
        if (ns2 >= needed) {
          const double as2 = asleft - as1;
          const double gap =
              as1 / static_cast<double>(ns1) - as2 / static_cast<double>(ns2);
          if (gap > gapmax) {
            gapmax = gap;
            best_ns = ns1;
            as1max = as1;
          }
        }
      } else {
        if (as1 / static_cast<double>(ns1) > gapmax) {
          nsvals.push_back(ns1);
          return nsvals;
        }
      }
    }

    nsvals.push_back(best_ns);
    nused += best_ns;
    nleft = n - nused;
    asleft -= as1max;
  }

  return nsvals;
}

inline double sum_abs(const std::vector<double> &x) {
  double out = 0.0;
  for (std::size_t i = 0; i < x.size(); ++i)
    out += std::fabs(x[i]);
  return out;
}

inline void set_step(int nsubs, const std::vector<double> &deltax,
                     std::vector<double> &step, const Options &opt) {
  double stpfac = opt.psi;
  if (nsubs > 1) {
    const double denom = sum_abs(step);
    if (denom > 0.0) {
      stpfac = sum_abs(deltax) / denom;
      stpfac = std::min(std::max(stpfac, opt.omega), 1.0 / opt.omega);
    }
  }

  for (std::size_t i = 0; i < step.size(); ++i) {
    step[i] *= stpfac;
    if (deltax[i] != 0.0) {
      step[i] = std::copysign(std::fabs(step[i]), deltax[i]);
    } else {
      step[i] = -step[i];
    }
  }
}

class Solver {
public:
  Solver(std::function<double(const std::vector<double> &)> fn, Options opt)
      : fn_(fn), opt_(opt) {}

  Result run(const std::vector<double> &par, const std::vector<double> &scale) {
    Result res;
    res.par = par;
    res.final_step.assign(par.size(), std::numeric_limits<double>::quiet_NaN());

    const int n = static_cast<int>(par.size());
    if (!validate_inputs(n, scale)) {
      res.iflag = -2;
      return res;
    }

    std::vector<double> x = par;
    std::vector<double> step = normalized_scale(scale);
    std::vector<double> absdx(n, 0.0);
    for (int i = 0; i < n; ++i)
      absdx[i] = std::fabs(step[i]);

    int nsmin = opt_.nsmin > 0 ? opt_.nsmin : std::min(2, n);
    int nsmax = opt_.nsmax > 0 ? opt_.nsmax : std::min(5, n);

    if (!validate_subspace_sizes(n, nsmin, nsmax)) {
      res.iflag = -2;
      return res;
    }

    int nfe = 0;
    int outer_iter = 0;
    double signed_fx = eval_signed(x, nfe);
    if (!is_finite(signed_fx))
      signed_fx = opt_.bad_value;

    std::vector<double> best_history;
    if (opt_.stagnation_window > 1)
      best_history.reserve(static_cast<std::size_t>(opt_.stagnation_window));

    double final_criterion = std::numeric_limits<double>::quiet_NaN();
    double final_abs_step = std::numeric_limits<double>::quiet_NaN();
    double final_scaled_step = std::numeric_limits<double>::quiet_NaN();
    int iflag = 0;

    trace(res, outer_iter, nfe, report_value(signed_fx), final_criterion,
          kTraceInProgress);

    while (true) {
      if (opt_.interrupt_callback)
        opt_.interrupt_callback();

      for (int i = 0; i < n; ++i)
        absdx[i] = std::fabs(absdx[i]);

      std::vector<int> ip = sort_decreasing_indices(absdx);
      std::vector<int> nsvals = partx(n, ip, absdx, nsmin, nsmax);
      const int nsubs = static_cast<int>(nsvals.size());

      std::vector<double> xold = x;
      int ip_start = 0;

      for (int isub = 0; isub < nsubs; ++isub) {
        const int ns = nsvals[isub];
        std::vector<int> ips(ip.begin() + ip_start, ip.begin() + ip_start + ns);
        ip_start += ns;

        int sflag = simplx(n, step, ns, ips, x, signed_fx, nfe);
        if (sflag != 0) {
          iflag = sflag;
          res.par = x;
          res.signed_value = signed_fx;
          res.value = report_value(signed_fx);
          res.nfe = nfe;
          res.outer_iterations = outer_iter;
          res.iflag = iflag;
          res.final_step_criterion = final_criterion;
          res.final_abs_step = final_abs_step;
          res.final_scaled_step = final_scaled_step;
          res.final_step = step;
          trace(res, outer_iter, nfe, res.value, final_criterion, iflag);
          return res;
        }
      }

      ++outer_iter;

      std::vector<double> deltax(n, 0.0);
      for (int i = 0; i < n; ++i)
        deltax[i] = x[i] - xold[i];

      final_criterion = 0.0;
      final_abs_step = 0.0;
      final_scaled_step = 0.0;
      bool converged = true;

      for (int i = 0; i < n; ++i) {
        const double denom = std::max(std::fabs(x[i]), 1.0);
        const double raw_step =
            std::max(std::fabs(deltax[i]), std::fabs(step[i]) * opt_.psi);
        const double allowed = opt_.xatol + opt_.reltol * denom;
        const double crit =
            raw_step / std::max(allowed, std::numeric_limits<double>::min());

        if (raw_step > final_abs_step)
          final_abs_step = raw_step;
        if (raw_step / denom > final_scaled_step)
          final_scaled_step = raw_step / denom;
        if (crit > final_criterion)
          final_criterion = crit;
        if (raw_step > allowed)
          converged = false;
      }

      trace(res, outer_iter, nfe, report_value(signed_fx), final_criterion,
            converged ? 0 : kTraceInProgress);

      if (converged) {
        iflag = 0;
        break;
      }

      if (opt_.stagnation_window > 1) {
        best_history.push_back(signed_fx);
        if (static_cast<int>(best_history.size()) > opt_.stagnation_window)
          best_history.erase(best_history.begin());

        if (static_cast<int>(best_history.size()) == opt_.stagnation_window) {
          const double oldest = best_history.front();
          const double newest = best_history.back();
          const double denom = std::max(std::fabs(oldest),
                                        std::numeric_limits<double>::epsilon());
          const double rel_improvement = (oldest - newest) / denom;

          if (rel_improvement >= 0.0 &&
              rel_improvement <= opt_.stagnation_reltol) {
            iflag = 3;
            res.stagnation_detected = true;
            break;
          }
        }
      }

      absdx = deltax;
      set_step(nsubs, deltax, step, opt_);
    }

    res.par = x;
    res.signed_value = signed_fx;
    res.value = report_value(signed_fx);
    res.nfe = nfe;
    res.outer_iterations = outer_iter;
    res.iflag = iflag;
    res.final_step_criterion = final_criterion;
    res.final_abs_step = final_abs_step;
    res.final_scaled_step = final_scaled_step;
    res.final_step = step;
    return res;
  }

private:
  std::function<double(const std::vector<double> &)> fn_;
  Options opt_;

  bool validate_inputs(int n, const std::vector<double> &scale) const {
    if (n < 1)
      return false;
    if (!is_finite(opt_.reltol) || opt_.reltol < 0.0)
      return false;
    if (opt_.maxnfe < 1)
      return false;
    if (!is_finite(opt_.alpha) || opt_.alpha <= 0.0)
      return false;
    if (!is_finite(opt_.beta) || opt_.beta <= 0.0 || opt_.beta >= 1.0)
      return false;
    if (!is_finite(opt_.gamma) || opt_.gamma <= 1.0)
      return false;
    if (!is_finite(opt_.delta) || opt_.delta <= 0.0 || opt_.delta >= 1.0)
      return false;
    if (!is_finite(opt_.psi) || opt_.psi <= 0.0 || opt_.psi >= 1.0)
      return false;
    if (!is_finite(opt_.omega) || opt_.omega <= 0.0 || opt_.omega >= 1.0)
      return false;
    if (!is_finite(opt_.xatol) || opt_.xatol < 0.0)
      return false;
    if (!is_finite(opt_.simplex_min_step) || opt_.simplex_min_step <= 0.0)
      return false;
    if (opt_.stagnation_window < 0)
      return false;
    if (!is_finite(opt_.stagnation_reltol) || opt_.stagnation_reltol < 0.0)
      return false;
    if (!is_finite(opt_.bad_value) || opt_.bad_value <= 0.0)
      return false;
    if (static_cast<int>(scale.size()) != n)
      return false;

    for (int i = 0; i < n; ++i) {
      if (!is_finite(scale[i]) || scale[i] == 0.0)
        return false;
    }
    return true;
  }

  bool validate_subspace_sizes(int n, int nsmin, int nsmax) const {
    if (nsmin < 1 || nsmax < nsmin || n < nsmax)
      return false;
    if (n < ((n - 1) / nsmax + 1) * nsmin)
      return false;
    return true;
  }

  std::vector<double> normalized_scale(const std::vector<double> &scale) const {
    // validate_inputs() requires finite non-zero scales and the R wrapper uses
    // positive parscale values.
    // Preserve the supplied sign-free convention explicitly rather than
    // silently accepting negative scales.
    std::vector<double> out(scale.size());
    for (std::size_t i = 0; i < scale.size(); ++i)
      out[i] = scale[i];
    return out;
  }

  double report_value(double signed_value) const {
    return opt_.maximize ? -signed_value : signed_value;
  }

  double signed_fstop() const {
    return opt_.maximize ? -opt_.fstop : opt_.fstop;
  }

  double eval_signed(std::vector<double> &x, int &nfe) {
    if (opt_.interrupt_callback)
      opt_.interrupt_callback();
    double fx = fn_(x);
    ++nfe;
    if (!is_finite(fx))
      return opt_.bad_value;
    const double sfx = opt_.maximize ? -fx : fx;
    if (!is_finite(sfx))
      return opt_.bad_value;
    return sfx;
  }

  double eval_subspace(int ns, const std::vector<int> &ips,
                       const std::vector<double> &xs, int n,
                       std::vector<double> &x, int &nfe) {
    // x is intentionally updated in place.
    // The original SUBPLEX algorithm uses the full parameter vector as working
    // storage while evaluating subspace simplex vertices;
    // simplx() restores x to the best subspace vertex before returning to the
    // major iteration.
    (void)n;
    for (int i = 0; i < ns; ++i)
      x[ips[i]] = xs[i];
    return eval_signed(x, nfe);
  }

  int simplx(int n, const std::vector<double> &step, int ns,
             const std::vector<int> &ips, std::vector<double> &x,
             double &signed_fx, int &nfe) {
    std::vector<std::vector<double>> s;
    bool small = start_simplex(n, x, step, ns, ips, opt_.simplex_min_step, s);
    if (small)
      return 1;

    const int npts = ns + 1;
    std::vector<double> fs(npts, 0.0);
    fs[0] = signed_fx;
    for (int j = 1; j < npts; ++j) {
      fs[j] = eval_subspace(ns, ips, s[j], n, x, nfe);
    }

    int il = 0, is = 0, ih = 0;
    order_simplex(fs, il, is, ih);
    const double simplex_tol = opt_.psi * euclidean_distance(s[ih], s[il]);

    while (true) {
      if (opt_.interrupt_callback)
        opt_.interrupt_callback();

      std::vector<double> c = centroid_without(s, ih, ns);

      bool new_small = false;
      std::vector<double> xr = new_point(ns, opt_.alpha, c, s[ih], new_small);
      if (new_small) {
        small = true;
      } else {
        const double fr = eval_subspace(ns, ips, xr, n, x, nfe);
        if (fr < fs[il]) {
          bool exp_small = false;
          std::vector<double> xe = new_point(ns, -opt_.gamma, c, xr, exp_small);
          if (exp_small) {
            small = true;
          } else {
            const double fe = eval_subspace(ns, ips, xe, n, x, nfe);
            if (fe < fr) {
              s[ih] = xe;
              fs[ih] = fe;
            } else {
              s[ih] = xr;
              fs[ih] = fr;
            }
          }
        } else if (fr < fs[is]) {
          s[ih] = xr;
          fs[ih] = fr;
        } else {
          std::vector<double> xc;
          bool con_small = false;
          if (fr > fs[ih]) {
            xc = new_point(ns, -opt_.beta, c, s[ih], con_small);
          } else {
            xc = new_point(ns, -opt_.beta, c, xr, con_small);
          }

          if (con_small) {
            small = true;
          } else {
            const double fc = eval_subspace(ns, ips, xc, n, x, nfe);
            if (fc < std::min(fr, fs[ih])) {
              s[ih] = xc;
              fs[ih] = fc;
            } else {
              for (int j = 0; j < npts; ++j) {
                if (j == il)
                  continue;
                bool shr_small = false;
                s[j] = new_point(ns, -opt_.delta, s[il], s[j], shr_small);
                if (shr_small) {
                  small = true;
                  break;
                }
                fs[j] = eval_subspace(ns, ips, s[j], n, x, nfe);
              }
            }
          }
        }
      }

      order_simplex(fs, il, is, ih);
      signed_fx = fs[il];

      if (opt_.has_fstop && signed_fx <= signed_fstop()) {
        for (int i = 0; i < ns; ++i)
          x[ips[i]] = s[il][i];
        return 2;
      }
      if (nfe >= opt_.maxnfe) {
        for (int i = 0; i < ns; ++i)
          x[ips[i]] = s[il][i];
        return -1;
      }
      if (euclidean_distance(s[ih], s[il]) <= simplex_tol || small) {
        break;
      }
    }

    for (int i = 0; i < ns; ++i)
      x[ips[i]] = s[il][i];
    return 0;
  }

  void trace(Result &res, int outer_iter, int nfe, double value,
             double criterion, int status) const {
    if (!opt_.keep_trace && !opt_.trace_callback)
      return;
    TraceRow tr;
    tr.outer_iter = outer_iter;
    tr.nfe = nfe;
    tr.value = value;
    tr.step_criterion = criterion;
    tr.status = status;
    if (opt_.keep_trace)
      res.trace.push_back(tr);
    if (opt_.trace_callback)
      opt_.trace_callback(outer_iter, nfe, value, criterion, status);
  }
};

} // namespace detail

inline Result optimize(std::function<double(const std::vector<double> &)> fn,
                       const std::vector<double> &par,
                       const std::vector<double> &scale, Options opt) {
  detail::Solver solver(fn, opt);
  return solver.run(par, scale);
}

} // namespace subplex
} // namespace frontieropt

#endif // FRONTIER_OPT_SUBPLEX_CORE_HPP
