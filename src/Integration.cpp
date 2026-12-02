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

#include "Integration.h"

#include <algorithm>
#include <iomanip>
#include <sstream>
#include <stdexcept>

#include "Utilities.h"

namespace ratesmc {
namespace {

bool failed(const IntegrationDiagnostics &d) {
  return d.failure != GSL_SUCCESS || d.callback_status != GSL_SUCCESS;
}

void mergeCounters(const IntegrationDiagnostics &d) {
  PenZeroCount += d.pen_zero;
  SampledNegCount += d.sampled_neg;
  SubSampledPosCount += d.subsampled_pos;
  IntegratedCount += d.integrated_narrow;
  NANCount += d.nan_count;
  InfCount += d.inf_count;
  ErrorFlag |= d.pen_zero || d.sampled_neg || d.subsampled_pos ||
               d.integrated_narrow || d.nan_count || d.inf_count || failed(d);
}

std::string describe(const char *kind, int index, double temperature,
                     int sample, const IntegrationDiagnostics &d) {
  std::ostringstream line;
  line << std::setprecision(17) << kind << ' ' << index + 1
       << " T9=" << temperature;
  if (sample < 0)
    line << " classical";
  else
    line << " sample=" << sample;
  line << " CQUAD=" << d.cquad_status << " abserr=" << d.abserr
       << " nevals=" << d.nevals;
  if (d.cquad_invalid)
    line << " (invalid CQUAD result)";
  if (d.used_ode)
    line << " ODE=" << d.ode_status << " steps=" << d.ode_steps;
  if (d.callback_status != GSL_SUCCESS)
    line << " callback=" << d.callback_status << " at E=" << d.callback_energy;
  if (d.failure != GSL_SUCCESS)
    line << " failure=" << d.failure << " (" << gsl_strerror(d.failure) << ')';
  return line.str();
}

} // namespace

CquadWorkspace makeCquadWorkspace() noexcept {
  return CquadWorkspace(gsl_integration_cquad_workspace_alloc(10000),
                        &gsl_integration_cquad_workspace_free);
}

void markCallbackFailure(IntegrationDiagnostics &d, int status,
                         double x) noexcept {
  if (d.callback_status == GSL_SUCCESS) {
    d.callback_status = status;
    d.callback_energy = x;
  }
}

void finishIntegration(const char *kind, int index, double temperature,
                       int sample, const IntegrationDiagnostics &d) {
  mergeCounters(d);
  if (d.used_ode || failed(d))
    logfile << (failed(d) ? "Integration failed: " : "ODE recovered: ")
            << describe(kind, index, temperature, sample, d) << '\n';
  if (failed(d))
    throw std::runtime_error("Integration failed: " +
                             describe(kind, index, temperature, sample, d));
}

void finishSampleBatch(const char *kind, int index, double temperature,
                       const std::vector<IntegrationDiagnostics> &diagnostics,
                       double seconds) {
  std::size_t failures = 0, fallbacks = 0, evaluations = 0, steps = 0;
  double max_error = 0.0;
  for (std::size_t s = 0; s < diagnostics.size(); ++s) {
    const auto &d = diagnostics[s];
    mergeCounters(d);
    evaluations += d.nevals;
    steps += d.ode_steps;
    if (std::isfinite(d.abserr))
      max_error = std::max(max_error, d.abserr);
    fallbacks += d.used_ode;
    failures += failed(d);
    if (d.used_ode || failed(d))
      logfile << (failed(d) ? "Integration failed: " : "ODE recovered: ")
              << describe(kind, index, temperature, static_cast<int>(s), d)
              << '\n';
  }
  logfile << kind << ' ' << index + 1 << " T9=" << temperature
          << ": samples=" << diagnostics.size()
          << " CQUAD_nevals=" << evaluations << " max_abserr=" << max_error
          << " ODE_fallbacks=" << fallbacks << " ODE_steps=" << steps
          << " failed=" << failures << '\n';
  logfile << "MC integration wall_seconds=" << seconds << '\n';
  if (failures)
    throw std::runtime_error(std::to_string(failures) +
                             " sample integration(s) failed; see RatesMC.log");
}

} // namespace ratesmc
