/* RatesMC: Monte Carlo reaction rate code
 *
 * This program is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * This program is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <https://www.gnu.org/licenses/>.
 */

#ifndef RATESMC_INTEGRATION_H
#define RATESMC_INTEGRATION_H

#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <memory>
#include <vector>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_odeiv2.h>

#include "Parallel.h"

namespace ratesmc {

struct IntegrationDiagnostics {
  int callback_status = GSL_SUCCESS;
  int cquad_status = GSL_SUCCESS;
  int ode_status = GSL_SUCCESS;
  int failure = GSL_SUCCESS;
  double callback_energy = std::numeric_limits<double>::quiet_NaN();
  double abserr = std::numeric_limits<double>::quiet_NaN();
  std::size_t nevals = 0, ode_steps = 0;
  std::size_t pen_zero = 0, sampled_neg = 0, subsampled_pos = 0;
  std::size_t integrated_narrow = 0, nan_count = 0, inf_count = 0;
  bool used_ode = false;
  bool cquad_invalid = false;
};

using CquadWorkspace =
    std::unique_ptr<gsl_integration_cquad_workspace,
                    decltype(&gsl_integration_cquad_workspace_free)>;
CquadWorkspace makeCquadWorkspace() noexcept;
void markCallbackFailure(IntegrationDiagnostics &d, int status,
                         double x) noexcept;
void finishIntegration(const char *kind, int index, double temperature,
                       int sample, const IntegrationDiagnostics &d);
void finishSampleBatch(const char *kind, int index, double temperature,
                       const std::vector<IntegrationDiagnostics> &diagnostics,
                       double seconds);

constexpr std::size_t odeStepLimit = 1000000;

template <class Adjust>
double integrateRate(gsl_function &f, gsl_odeiv2_system &sys, double lo,
                     double hi, double reltol,
                     gsl_integration_cquad_workspace *w,
                     IntegrationDiagnostics &d, Adjust adjust,
                     std::size_t stepLimit = odeStepLimit) {
  constexpr double invalid = std::numeric_limits<double>::quiet_NaN();
  if (d.callback_status != GSL_SUCCESS)
    return invalid;
  if (!std::isfinite(lo) || !std::isfinite(hi) || lo > hi) {
    d.failure = GSL_EINVAL;
    return invalid;
  }
  if (lo == hi)
    return 0.0;

  CquadWorkspace owned(nullptr, &gsl_integration_cquad_workspace_free);
  if (!w) {
    owned = makeCquadWorkspace();
    w = owned.get();
    if (!w) {
      d.failure = GSL_ENOMEM;
      return invalid;
    }
  }
  double result = invalid;
  d.cquad_status = gsl_integration_cquad(&f, lo, hi, 1e-200, reltol, w, &result,
                                         &d.abserr, &d.nevals);
  if (d.callback_status != GSL_SUCCESS)
    return invalid;
  if (d.cquad_status == GSL_SUCCESS) {
    if (std::isfinite(result) && result >= 0.0)
      return result;
    d.cquad_invalid = true;
  }

  d.used_ode = true;
  const std::unique_ptr<gsl_odeiv2_step, decltype(&gsl_odeiv2_step_free)> step(
      gsl_odeiv2_step_alloc(gsl_odeiv2_step_rkck, 1), &gsl_odeiv2_step_free);
  const std::unique_ptr<gsl_odeiv2_control, decltype(&gsl_odeiv2_control_free)>
      control(gsl_odeiv2_control_y_new(1e-100, 1e-6), &gsl_odeiv2_control_free);
  const std::unique_ptr<gsl_odeiv2_evolve, decltype(&gsl_odeiv2_evolve_free)>
      evolve(gsl_odeiv2_evolve_alloc(1), &gsl_odeiv2_evolve_free);
  if (!step || !control || !evolve) {
    d.ode_status = d.failure = GSL_ENOMEM;
    return invalid;
  }

  double x = lo, h = 1e-10, y[] = {0.0};
  while (x < hi) {
    if (d.ode_steps == stepLimit) {
      d.ode_status = d.failure = GSL_EMAXITER;
      return invalid;
    }
    adjust(x, h);
    const double previous = x;
    ++d.ode_steps;
    d.ode_status = gsl_odeiv2_evolve_apply(evolve.get(), control.get(),
                                           step.get(), &sys, &x, hi, &h, y);
    if (d.callback_status != GSL_SUCCESS)
      return invalid;
    if (d.ode_status != GSL_SUCCESS) {
      d.failure = d.ode_status;
      return invalid;
    }
    if (!std::isfinite(x) || x <= previous) {
      d.ode_status = d.failure = GSL_ENOPROG;
      return invalid;
    }
    if (h < 1e-12)
      h = 1e-12;
  }
  if (x != hi || !std::isfinite(y[0]) || y[0] < 0.0) {
    d.nan_count += std::isnan(y[0]);
    d.inf_count += std::isinf(y[0]);
    d.ode_status = d.failure = GSL_EBADFUNC;
    return invalid;
  }
  return y[0];
}

template <class Kernel>
void runSampleBatch(int count, const char *kind, int index, double temperature,
                    std::vector<double> &rates, Kernel kernel) {
  std::vector<IntegrationDiagnostics> diagnostics(count);
  const auto evaluate = [&](int s, gsl_integration_cquad_workspace *work) {
    auto &d = diagnostics[s];
    if (!work) {
      d.failure = GSL_ENOMEM;
      return;
    }
    try {
      rates[s] = kernel(s, work, d);
    } catch (const std::bad_alloc &) {
      d.failure = GSL_ENOMEM;
    } catch (...) {
      d.failure = GSL_EFAILED;
    }
  };

  const auto started = std::chrono::steady_clock::now();
  int actual_threads = 1;
#ifdef _OPENMP
  if (useParallelSamples(count)) {
#pragma omp parallel default(none) shared(actual_threads, count, evaluate)
    {
      auto work = makeCquadWorkspace();
#pragma omp single
      actual_threads = omp_get_num_threads();
#pragma omp for schedule(runtime)
      for (int s = 0; s < count; ++s)
        evaluate(s, work.get());
    }
  } else
#endif
  {
    auto work = makeCquadWorkspace();
    for (int s = 0; s < count; ++s)
      evaluate(s, work.get());
  }
  const double seconds =
      std::chrono::duration<double>(std::chrono::steady_clock::now() - started)
          .count();
  logOpenMPTeam(actual_threads);
  finishSampleBatch(kind, index, temperature, diagnostics, seconds);
}

} // namespace ratesmc
#endif
