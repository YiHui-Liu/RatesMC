/* RatesMC: Monte Carlo reaction rate code
 *
 * Copyright (C) 2022  Richard Longland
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
 *
 * Author: R. Longland
 *  Email: rllongla@ncsu.edu
 *
 */
/* ======================================================================
   Interference.cpp
   Description: Container to hold an interfering pair of resonances
   ======================================================================
 */
#include "stdio.h"
#include <algorithm>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <utility>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_integration.h>
#include <gsl/gsl_math.h>
#include <gsl/gsl_odeiv2.h>
#include <gsl/gsl_randist.h>
#include <gsl/gsl_sf_exp.h>
#include <gsl/gsl_sf_gamma.h>
#include <gsl/gsl_sf_log.h>
#include <gsl/gsl_statistics.h>
#include <math.h>

#include "Integration.h"
#include "Interference.h"
#include "Resonance.h"
#include "Utilities.h"

struct Interference::IntegrationContext {
  const Interference &owner;
  ratesmc::IntegrationDiagnostics &diagnostics;
  const double *energy;
  double width[2][3];
  double entrancePenetrability[2];
  double exitPenetrability[2];
  double sign;
  double temperature;
  bool writeIntegrand;
};

double Interference::integrandCallback(double x, void *params) noexcept {
  auto &ctx = *static_cast<IntegrationContext *>(params);
  if (ctx.diagnostics.callback_status == GSL_SUCCESS) {
    try {
      return ctx.owner.evaluateIntegrand(x, ctx, false);
    } catch (...) {
      ratesmc::markCallbackFailure(ctx.diagnostics, GSL_EFAILED, x);
    }
  }
  return std::numeric_limits<double>::quiet_NaN();
}

int Interference::rhsCallback(double x, const double[], double dydx[],
                              void *params) noexcept {
  auto &ctx = *static_cast<IntegrationContext *>(params);
  if (ctx.diagnostics.callback_status == GSL_SUCCESS) {
    try {
      dydx[0] = ctx.owner.evaluateIntegrand(x, ctx, true);
    } catch (...) {
      ratesmc::markCallbackFailure(ctx.diagnostics, GSL_EFAILED, x);
    }
  }
  return ctx.diagnostics.callback_status;
}

Interference::Interference(Reaction &R, int i, int isign) : Reac(R) {

  index = i;
  IntfSign = isign;
}

Interference::~Interference() = default;
Interference::Interference(Interference &&) noexcept = default;

void Interference::addResonance(std::unique_ptr<Resonance> resonance,
                                int index) {
  Res[index] = std::move(resonance);
}

void Interference::makeSamples(std::vector<std::vector<double>> Ref_sample,
                               double smallestdE, double smallestdwg,
                               double smallestdG[3]) {

  // Make sure the Rate vector is the right size
  Rate_sample.resize(NSamples);

  Res[0]->makeSamples(Ref_sample, smallestdE, smallestdwg, smallestdG);
  Res[1]->makeSamples(Ref_sample, smallestdE, smallestdwg, smallestdG);

  M0 = Res[0]->getM0();
  M1 = Res[0]->getM1();
  M2 = Res[0]->getM2();
  Z0 = Res[0]->getZ0();
  Z1 = Res[0]->getZ1();
  Z2 = Res[0]->getZ2();
  J0 = Reac.J0;
  J1 = Reac.J1;

  R = Reac.R0 * (pow(M0, (1. / 3.)) + pow(M1, (1. / 3.)));
  mue = M0 * M1 / (M0 + M1);

  for (int iRes = 0; iRes < 2; iRes++) {

    E_cm[iRes] = Res[iRes]->getE_cm();
    Jr[iRes] = Res[iRes]->getJr();
    for (int i = 0; i < 3; i++) {
      G[iRes][i] = Res[iRes]->getG(i);
      L[iRes][i] = Res[iRes]->getL(i);
    }
    Exf[iRes] = Res[iRes]->getExf();
    NChannels[iRes] = Res[iRes]->getNChannels();
    // std::cout << "MakeSamples: Exf[" << iRes << "] = " << Res[iRes]->getExf()
    // << std::endl;
  }

  // get the interference sign
  switch (IntfSign) {
  case -1:
    sign_sample.resize(NSamples);
    std::fill(sign_sample.begin(), sign_sample.end(), -1);
    break;
  case 1:
    sign_sample.resize(NSamples);
    std::fill(sign_sample.begin(), sign_sample.end(), 1);
    break;
  case 0:
    for (int i = 0; i < NSamples; i++)
      sign_sample.push_back(2 * gsl_rng_uniform_int(r, 2) - 1);
    break;
  }
}

//----------------------------------------------------------------------
// Function to numerically integrate broad resonances
double Interference::calcBroad(double T) {

  double classicalRate = 0.0; //, ARate;

  // Each worker writes only its own sample; the central value and output
  // remain serial and run after all sampled integrations have finished.
  ratesmc::runSampleBatch(
      NSamples, "interference", index, T, Rate_sample,
      [&](int s, gsl_integration_cquad_workspace *w,
          ratesmc::IntegrationDiagnostics &d) {
        double E_sample[2], G_sample[2][3], erFrac[2][3];
        for (int iRes = 0; iRes < 2; iRes++) {
          E_sample[iRes] = Res[iRes]->getESample(s);
          for (int i = 0; i < 3; i++) {
            G_sample[iRes][i] = Res[iRes]->getGSample(i, s);
            erFrac[iRes][i] = Res[iRes]->geterFrac(i, s);
          }
        }
        return NumericalRate(T, E_sample, G_sample, erFrac, sign_sample[s],
                             false, w, d);
      });

  const double erFrac[2][3] = {{1.0, 1.0, 1.0}, {1.0, 1.0, 1.0}};
  const auto centralRate = [&](double sign) {
    ratesmc::IntegrationDiagnostics d;
    const double rate =
        NumericalRate(T, E_cm, G, erFrac, sign, true, nullptr, d);
    ratesmc::finishIntegration("interference", index, T, -1, d);
    return rate;
  };
  switch (IntfSign) {
  case 0:
    classicalRate = centralRate(1);
    classicalRate = centralRate(-1);
    break;
  case 1:
    classicalRate = centralRate(1);
    break;
  case -1:
    classicalRate = centralRate(-1);
    break;
  }
  integrandfile << std::endl;

  //	std::cout << "ClassicalRate = " << classicalRate << "\n";

  return classicalRate;
}

//----------------------------------------------------------------------
// Multiple the rate samples by a constant
void Interference::scaleByConstant(double RateFactor) {
  std::transform(Rate_sample.begin(), Rate_sample.end(), Rate_sample.begin(),
                 [RateFactor](double &c) { return c * RateFactor; });
}
//----------------------------------------------------------------------
// Print out the rate
void Interference::printRate() {

  // Convert all vector to an array
  double *Rate_Array = &Rate_sample[0];

  // If there are enough samples, calculate the mean, variance,
  // log-mean and log-variance and bin the rates
  // The application disables the GSL abort handler before computation.
  double lograte[NSamples];
  gsl_sf_result LogResult;
  if (NSamples > 2) {
    for (int s = 0; s < NSamples; s++) {

      int status = gsl_sf_log_e(Rate_Array[s], &LogResult);
      // Check to make sure log didn't error
      if (status) {
        // ErrorFlag = true;
        // LogZeroCount++;
        lograte[s] = 0.0;
      } else {
        lograte[s] = LogResult.val;
      }
    }
    MeanRate = gsl_stats_mean(Rate_Array, 1, NSamples);
    MedianRate = gsl_stats_median(Rate_Array, 1, NSamples);
    RateMu = gsl_stats_mean(lograte, 1, NSamples);
    RateSigma = sqrt(gsl_stats_variance(lograte, 1, NSamples));
  }

  std::cout << "Mean = " << MeanRate << " Median = " << MedianRate
            << " Mu = " << RateMu << " Sigma = " << std::scientific << RateSigma
            << "\n";
}

//----------------------------------------------------------------------
double Interference::NumericalRate(
    double T, const double E_sample[2], const double G_sample[2][3],
    const double erFrac[2][3], double sign, bool writeIntegrand,
    gsl_integration_cquad_workspace *w,
    ratesmc::IntegrationDiagnostics &d) const {
  IntegrationContext ctx{*this, d, E_sample, {}, {}, {}, sign, T,
                         writeIntegrand};

  double E_min = EMin;
  const double E_max = 10.0;
  const int gammaIndex = Reac.getGamma_index();
  double totalWidth[2];
  for (int iRes = 0; iRes < 2; iRes++) {
    // Retain the legacy lower-bound calculation (the second resonance sets
    // the final bound), and do not truncate for a spectator particle.
    E_min = EMin;
    if (Reac.Qexit > Reac.Q && gammaIndex == 2) {
      E_min += Reac.Qexit + Exf[iRes] - Reac.Q;
    } else if (Reac.Q < 0.0) {
      E_min -= Reac.Q;
    }

    auto &width = ctx.width[iRes];
    for (int i = 0; i < 3; i++)
      width[i] = G_sample[iRes][i] * erFrac[iRes][i];

    const double Er = E_sample[iRes];
    if (E_cm[iRes] > 0.0 && Er < 0.0) {
      ++d.sampled_neg;
      width[0] = mue * gsl_pow_2(R) * width[0] /
                 (2.0 * 41.80161396 *
                  PenFactor(E_cm[iRes], L[iRes][0], M0, M1, Z0, Z1, R, &d));
    } else if (E_cm[iRes] < 0.0 && Er > 0.0) {
      ++d.subsampled_pos;
      width[0] = width[0] * 2.0 * 41.80161396 *
                 PenFactor(Er, L[iRes][0], M0, M1, Z0, Z1, R, &d) /
                 (mue * gsl_pow_2(R));
    }
    if (d.callback_status != GSL_SUCCESS)
      return std::numeric_limits<double>::quiet_NaN();

    if (Er > 0.0) {
      ctx.entrancePenetrability[iRes] =
          PenFactor(Er, L[iRes][0], M0, M1, Z0, Z1, R, &d);
    }
    if (d.callback_status != GSL_SUCCESS)
      return std::numeric_limits<double>::quiet_NaN();

    if (gammaIndex == 2) {
      // The observed exit particle includes final-state excitation.
      ctx.exitPenetrability[iRes] =
          PenFactor(Er + Reac.Q - Reac.Qexit - Exf[iRes], L[iRes][1],
                    M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R, &d);
    } else if (gammaIndex == 1 && NChannels[iRes] == 3) {
      ctx.exitPenetrability[iRes] =
          PenFactor(Er + Reac.Q - Reac.Qexit, L[iRes][2], M0 + M1 - M2, M2,
                    Z0 + Z1 - Z2, Z2, R, &d);
    }
    if (d.callback_status != GSL_SUCCESS)
      return std::numeric_limits<double>::quiet_NaN();

    totalWidth[iRes] = width[0] + width[1] + width[2];
  }

  gsl_function F = {&Interference::integrandCallback, &ctx};
  gsl_odeiv2_system sys = {&Interference::rhsCallback, nullptr, 1, &ctx};
  const auto adjustStep = [&](double x, double &h) {
    bool smallstep = false;
    for (int iRes = 0; iRes < 2; iRes++) {
      if (x < E_sample[iRes] &&
          (x + h) > (E_sample[iRes] - (3.0 * totalWidth[iRes])))
        smallstep = true;
    }
    if (smallstep) {
      for (int iRes = 0; iRes < 2; iRes++) {
        if (h > totalWidth[iRes])
          h = totalWidth[iRes];
      }
    }
  };
  return ratesmc::integrateRate(F, sys, E_min, E_max, 1e-8, w, d, adjustStep);
}

//----------------------------------------------------------------------
double Interference::evaluateIntegrand(double x, IntegrationContext &ctx,
                                       bool ode) const {
  const bool write = ctx.writeIntegrand && !ode;
  const int gammaIndex = Reac.getGamma_index();
  const double PEK = 6.56618216E-1 / mue;
  double ratePart[2], sFactorPart[2], delta[2];

  // The legacy CQUAD loop overwrote its singularity flag on each iteration:
  // only the second resonance actually masked the rate. ODE never masked it.
  const bool singular =
      !ode && fabs(x - ctx.energy[1]) <=
                  (std::numeric_limits<double>::epsilon() * ctx.energy[1]);

  for (int iRes = 0; iRes < 2; iRes++) {
    const double Er = ctx.energy[iRes];
    double G0 = ctx.width[iRes][0];
    const double G1 = ctx.width[iRes][1], G2 = ctx.width[iRes][2];
    const double P =
        PenFactor(x, L[iRes][0], M0, M1, Z0, Z1, R, &ctx.diagnostics);
    if (ctx.diagnostics.callback_status != GSL_SUCCESS)
      return std::numeric_limits<double>::quiet_NaN();
    const double omega =
        (2. * Jr[iRes] + 1.) / ((2. * J0 + 1.) * (2. * J1 + 1.));
    double Scale[3] = {};

    if (Er > 0.0) {
      Scale[0] = P / ctx.entrancePenetrability[iRes];
    } else if (ode) {
      // Preserve the ODE subthreshold multiplication order.
      Scale[0] = 1.0;
      G0 = 2.0 * P * G0 * 41.80161396 / (mue * gsl_pow_2(R));
    } else {
      Scale[0] = 2.0 * P * 41.80161396 / (mue * gsl_pow_2(R));
    }

    const auto particleScale = [&](double E_exit, int channel) {
      if (E_exit <= 0.0)
        return 0.0;
      return PenFactor(E_exit, L[iRes][channel], M0 + M1 - M2, M2, Z0 + Z1 - Z2,
                       Z2, R, &ctx.diagnostics) /
             ctx.exitPenetrability[iRes];
    };
    if (G1 > 0.0) {
      if (gammaIndex == 1) {
        Scale[1] = pow((Reac.Q + x - Exf[iRes]) / (Reac.Q + Er - Exf[iRes]),
                       (2. * L[iRes][1] + 1.0));
      } else {
        Scale[1] = particleScale(Reac.Q + x - Reac.Qexit - Exf[iRes], 1);
      }
    } else {
      Scale[1] = 1.0;
    }
    if (ctx.diagnostics.callback_status != GSL_SUCCESS)
      return std::numeric_limits<double>::quiet_NaN();

    if (G2 > 0.0) {
      if (gammaIndex == 2) {
        Scale[2] = pow((Reac.Q + x) / (Reac.Q + Er), (2. * L[iRes][2] + 1.0));
      } else {
        Scale[2] = particleScale(Reac.Q + x - Reac.Qexit, 2);
      }
    } else {
      Scale[2] = 1.0;
    }
    if (ctx.diagnostics.callback_status != GSL_SUCCESS)
      return std::numeric_limits<double>::quiet_NaN();

    const double S1 = PEK * omega * Scale[0] * G0 * Scale[1] * G1;
    const double S2 =
        gsl_pow_2(Er - x) +
        0.25 * gsl_pow_2(G0 * Scale[0] + G1 * Scale[1] + G2 * Scale[2]);
    const double S3 = exp(-11.605 * x / ctx.temperature);
    ratePart[iRes] = S1 * S3 / S2;
    if (write)
      sFactorPart[iRes] = (S1 / S2) * exp(0.989534 * Z0 * Z1 * sqrt(mue / x));
    delta[iRes] = atan((G0 * Scale[0] + G1 * Scale[1] + G2 * Scale[2]) /
                       (2.0 * (x - Er)));
    if (delta[iRes] < 0.0)
      delta[iRes] += M_PI;
  }

  const double del = delta[0] - delta[1];
  const double cross =
      ctx.sign * 2.0 * sqrt(ratePart[0] * ratePart[1]) * cos(del);
  double total = ratePart[0] + ratePart[1] + cross;
  if (singular) {
    // This NaN is a deliberate CQUAD singularity marker, not a failure.
    total = std::numeric_limits<double>::quiet_NaN();
  } else if (!std::isfinite(cross) || !std::isfinite(total)) {
    if (std::isnan(cross) || std::isnan(total)) {
      ++ctx.diagnostics.nan_count;
    } else {
      ++ctx.diagnostics.inf_count;
    }
    ratesmc::markCallbackFailure(ctx.diagnostics, GSL_EBADFUNC, x);
    return std::numeric_limits<double>::quiet_NaN();
  }

  if (write) {
    const double crossSFactor =
        ctx.sign * 2.0 * sqrt(sFactorPart[0] * sFactorPart[1]) * cos(del);
    const double totalSFactor = sFactorPart[0] + sFactorPart[1] + crossSFactor;
    integrandfile << std::scientific << std::setprecision(9) << x << " "
                  << total << " " << totalSFactor << std::endl;
  }
  return total;
}

//----------------------------------------------------------------------
double Interference::getSFactor(double E, int sign, int samp) {

  // double PEK = 6.56618216E-1 / mue; // a correction factor

  double SFactorPart[3], delta[3];

  for (int iRes = 0; iRes < 2; iRes++) {

    double E_cm_samp;
    double G0;
    double G1;
    double G2;
    const double exf = Exf[iRes];
    if (samp == -1) {
      E_cm_samp = E_cm[iRes];
      G0 = Res[iRes]->getG(0);
      G1 = Res[iRes]->getG(1);
      G2 = Res[iRes]->getG(2);
    } else {
      E_cm_samp = Res[iRes]->getESample(samp);
      G0 = Res[iRes]->getGSample(0, samp);
      G1 = Res[iRes]->getGSample(1, samp);
      G2 = Res[iRes]->getGSample(2, samp);
      sign = sign_sample[samp];
    }
    double P = PenFactor(E, L[iRes][0], M0, M1, Z0, Z1, R);
    double Pr, Pr_exit = 0.0;
    double P_exit, E_exit = 0.;
    double omega = (2. * Jr[iRes] + 1.) / ((2. * J0 + 1.) * (2. * J1 + 1.));

    double Scale[3] = {};

    double eta = 0.989510 * Z0 * Z1 * sqrt(mue / E);

    /*
      std::cout << iRes << " " << E << " " << G0 << " "
      << G1 << " " << G2 << "P=" << P << std::endl;
      std::cout << "E_cm_samp=" << E_cm_samp << " Reac.Q=" << Reac.Q
      << "Reac.Qexit=" << Reac.Qexit << std::endl;
     */

    //  The penetration factor at the resonance energy (the "true" PF)
    if (E_cm_samp > 0.0) {
      Pr = PenFactor(E_cm_samp, L[iRes][0], M0, M1, Z0, Z1, R);
      Scale[0] = P / Pr;
    } else {
      // Scale[0] = 1.0;
      Pr = 0.0;
      Scale[0] = 2.0 * P * 41.80161396 / (mue * gsl_pow_2(R));
    }

    // Calculate the exit particle energy, depends on if it is spectator
    if (Reac.getGamma_index() == 2) {
      // if exit particle is observed decay, take final excitation into account
      Pr_exit = PenFactor(E_cm_samp + Reac.Q - Reac.Qexit - exf, L[iRes][1],
                          M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R);
    } else if (Reac.getGamma_index() == 1 && NChannels[iRes] == 3) {
      // ignore spectator final excitation if it is spectator
      //			std::cout << E << " E_cm_samp + Reac.Q -
      // Reac.Qexit = " << E_cm_samp + Reac.Q - Reac.Qexit
      //								<<
      // std::endl;
      Pr_exit = PenFactor(E_cm_samp + Reac.Q - Reac.Qexit, L[iRes][2],
                          M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R);
    }
    // std::cout << iRes << "   " << E << " Pr=" << Pr << " Pr_exit=" << Pr_exit
    // << std::endl; std::cout << iRes << "   " << E << " Scale[0]=" << Scale[0]
    // << std::endl; 		std::cout << Reac.getGamma_index() << std::endl;
    //  Exit scale
    if (G1 > 0.0) {
      if (Reac.getGamma_index() == 1) {
        // std::cout << exf << " " << L[iRes][1] << std::endl;
        Scale[1] = pow((Reac.Q + E - exf) / (Reac.Q + E_cm_samp - exf),
                       (2. * L[iRes][1] + 1.0));
      } else {
        E_exit = Reac.Q + E - Reac.Qexit - exf;
        if (E_exit > 0.0) {
          P_exit = PenFactor(E_exit, L[iRes][1], M0 + M1 - M2, M2, Z0 + Z1 - Z2,
                             Z2, R);
          Scale[1] = P_exit / Pr_exit;
        }
      }
    } else {
      Scale[1] = 1.0;
    }

    // Spectator scale (no excitation energy in final state)
    if (G2 > 0.0) {
      if (Reac.getGamma_index() == 2) {
        Scale[2] =
            pow((Reac.Q + E) / (Reac.Q + E_cm_samp), (2. * L[iRes][2] + 1.0));
      } else {
        E_exit = Reac.Q + E - Reac.Qexit;
        if (E_exit > 0.0) {
          P_exit = PenFactor(E_exit, L[iRes][2], M0 + M1 - M2, M2, Z0 + Z1 - Z2,
                             Z2, R);
          Scale[2] = P_exit / Pr_exit;
        }
      }
    } else {
      Scale[2] = 1.0;
    }

    /*
      // Exit and spectator scales
      for (int i = 1; i < 3; i++) {
      if (G[iRes][i] > 0.0) {
      if (i == Reac.getGamma_index()) {
      if (i == 1)
      Scale[i] =
      pow((Reac.Q + E - exf[iRes]) / (Reac.Q + E_cm_samp - exf[iRes]), (2. *
      L[iRes][i] + 1.0)); if (i == 2) Scale[i] = pow((Reac.Q + E) / (Reac.Q +
      E_cm_samp), (2. * L[iRes][i] + 1.0)); } else { if (i == 1) E_exit = Reac.Q
      + E - Reac.Qexit - exf[iRes]; if (i == 2) E_exit = Reac.Q + E -
      Reac.Qexit; if (E_exit > 0.0) { P_exit = PenFactor(E_exit, L[iRes][i], M0
      + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R); Scale[i] = P_exit / Pr_exit; } else {
      Scale[i] = 0.0;
      }
      }
      } else {
      Scale[i] = 1;
      }
      }
     */
    double S1 = exp(eta);
    double S2 = omega * Scale[0] * G0 * Scale[1] * G1;
    double S3 = gsl_pow_2(E_cm_samp - E) +
                0.25 * gsl_pow_2(G0 * Scale[0] + G1 * Scale[1] + G2 * Scale[2]);

    /*
      std::cout << iRes << "   " << E << " Scale[0]=" << Scale[0] << "
      Scale[1]=" << Scale[1]
      << " Scale[2]=" << Scale[2] << std::endl;
      std::cout << "       " << " G0=" << G0 << " G1=" << G1
      << " G3=" << G2 << std::endl;
     */
    //		std::cout << Scale[0] << " " << Scale[1] << " " << Scale[2] <<
    //"\n"; std::cout << S1 << " " << S2 << " " << S3 << "\n";

    SFactorPart[iRes] =
        S1 * S2 / S3; //*3.7318e10*(pow(mue,-0.5)*pow(Temp,-1.5));
    delta[iRes] = atan((G0 * Scale[0] + G1 * Scale[1] + G2 * Scale[2]) /
                       (2.0 * (E - E_cm_samp)));
    if (delta[iRes] < 0.0)
      delta[iRes] += M_PI;
  }

  // Now the interference term
  // Then, the interference term
  double del = delta[0] - delta[1];
  SFactorPart[2] =
      sign * 2.0 * sqrt(SFactorPart[0] * SFactorPart[1]) * cos(del);
  double Consts = 0.6566 / mue; // pi*hbar^2/(2*mu) in MeV.b

  return Consts * (SFactorPart[0] + SFactorPart[1] + SFactorPart[2]);
}

void Interference::writeSamples(std::ofstream &samplefile, int s) {

  Res[0]->writeSamples(samplefile, s);
  Res[1]->writeSamples(samplefile, s);
}

void Interference::print() {

  std::cout << " Interfering pair " << std::setw(3) << index << std::endl;
  switch (IntfSign) {
  case (0):
    std::cout << "  with unknown sign\n";
    break;
  case (1):
    std::cout << "  with positive interference\n";
    break;
  case (-1):
    std::cout << "  with negative interference\n";
    break;
  default:
    std::cout << "  SOME ERROR IN INTERFERENCE!\n";
  }
  std::cout << "  First Resonance:\n";
  Res[0]->print();
  std::cout << "  Second Resonance:\n";
  Res[1]->print();
}

void Interference::write() {

  //  logfile << "--------------------------------------------------" << "\n";
  // logfile << "     This is resonance: " << index << "\n";
  logfile << " Interfering Pair " << std::setw(3) << index << "\n";
  switch (IntfSign) {
  case (0):
    logfile << "  with unknown sign\n";
    break;
  case (1):
    logfile << "  with positive interference\n";
    break;
  case (-1):
    logfile << "  with negative interference\n";
    break;
  default:
    logfile << "  SOME ERROR IN INTERFERENCE!\n";
  }
  logfile << "  First Resonance:\n";
  Res[0]->write();
  logfile << "  Second Resonance:\n";
  Res[1]->write();
  /*
    "    E_cm = " << E_cm
    << " +/- " << dE_cm << " MeV\n";
    logfile << "                 wg   = " << wg << " +/- " << dwg << " MeV\n";
    logfile << "                 Jr   = " << Jr << "\n";
    logfile << "                 G1   = " << G[0] << " +/- " << dG[0]
    << " MeV (L = " << L[0] << ")\n";
    if (isUpperLimit)
    logfile << "                 PT   = " << PT[0] << " +/- " << dPT[0] << "\n";
    logfile << "                 G2   = " << G[1] << " +/- " << dG[1]
    << " MeV (L = " << L[1] << ")\n";
    if (isUpperLimit)
    logfile << "                 PT   = " << PT[1] << " +/- " << dPT[1] << "\n";
    logfile << "                 G3   = " << G[2] << " +/- " << dG[2]
    << " MeV (L = " << L[2] << ")\n";
    if (isUpperLimit)
    logfile << "                 PT   = " << PT[2] << " +/- " << dPT[2] << "\n";
    logfile << "            NChannels = " << NChannels << "\n";
    logfile << "                  Exf = " << Exf << "\n";
    logfile << "           Integrated = " << isBroad << "\n";
    logfile << "          Upper Limit = " << isUpperLimit << "\n";
    logfile << "    Energy Correlated = " << isECorrelated << "\n";
    logfile << "     Width Correlated = " << isWidthCorrelated << "\n";
    logfile << "   Corresponding res. = " << CorresRes << "\n";
    logfile << "                 Frac = " << Frac << "\n";

int NPrintSamples = 5;
logfile << "First " << NPrintSamples << " samples    -------\n";
logfile << "E_cm: ";
//  logfile << E_sample.size() << "\n";
// Print energy samples
for (int s = 0; s < NPrintSamples; s++) {
logfile << E_sample[s] << " ";
}
logfile << "\n";

// Print wg samples
if (wg_sample.size() > 0) {
logfile << "wg: ";
for (int s = 0; s < NPrintSamples; s++) {
logfile << wg_sample[s] << " ";
}
logfile << "\n";
}

// Print Gamma samples
for (int i = 0; i < NChannels; i++) {
if (G_sample[i].size() > 0) {
logfile << "G" << i << ": ";
for (int s = 0; s < NPrintSamples; s++) {
logfile << G_sample[i][s] << " ";
}
logfile << "\n";
}
}
   */
  logfile << "\n";
}
