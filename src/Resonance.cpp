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
   Resonance.cpp
   Description: Contains all of the resonance specific stuff
   ======================================================================
 */
#include "stdio.h"
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>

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
#include "Resonance.h"
#include "Utilities.h"

using std::cout;
using std::endl;

Resonance::Resonance(Reaction &R, int index, double E_cm, double dE_cm,
                     double wg, double dwg, double Jr, double G[3],
                     double dG[3], int L[3], double PT[3], double dPT[3],
                     double Exf, bool isBroad, bool isUpperLimit,
                     bool isECorrelated, bool isWidthCorrelated, int CorresRes,
                     double Frac)
    : Reac(R) {
  // 'this' is a special pointer to the "current instance"
  this->index = index;
  this->E_cm = E_cm;
  this->dE_cm = dE_cm;
  this->wg = wg;
  this->dwg = dwg;
  this->Jr = Jr;
  for (int i = 0; i < 3; i++) {
    this->G[i] = G[i];
    this->dG[i] = dG[i];
    this->L[i] = L[i];
    this->PT[i] = PT[i];
    this->dPT[i] = dPT[i];
  }
  this->Exf = Exf;
  this->isBroad = isBroad;
  this->isUpperLimit = isUpperLimit;
  this->isECorrelated = isECorrelated;
  this->isWidthCorrelated = isWidthCorrelated;
  this->CorresRes = CorresRes;
  this->Frac = Frac;
  this->M0 = R.M0;
  this->M1 = R.M1;
  this->M2 = R.M2;
  this->Z0 = R.Z0;
  this->Z1 = R.Z1;
  this->Z2 = R.Z2;
  this->J0 = R.J0;
  this->J1 = R.J1;
  this->J2 = R.J2;

  classicalRate = 0.0;

  //  this->R = 5;
  //  std::cout << "The Gamma_index is " << Reac.getGamma_index() << "\n";

  // cout << "made a resonance" << endl;
}

Resonance::~Resonance() {}

void Resonance::makeSamples(std::vector<std::vector<double>> Ref_sample,
                            double smallestdE, double smallestdwg,
                            double smallestdG[3]) {

  // Make sure the Rate vector is the right size
  Rate_sample.resize(NSamples);

  // Rate_sample[0] = 1.;

  double mu, sigma;
  double P;

  mue = M0 * M1 / (M0 + M1);
  // std::cout << "mue = " << mue << "\n";
  R = Reac.R0 * (pow(M0, (1. / 3.)) + pow(M1, (1. / 3.)));
  R_exit = Reac.R0 * (pow((M0 + M1 - M2), (1. / 3.)) + pow(M2, (1. / 3.)));
  // std::cout << "R = " << R << "\n";

  double meanPen, meanPex;

  // First get the energy samples
  double corr = 0.0;
  if (isECorrelated)
    corr =
        smallestdE / dE_cm; // The correlation factor for this resonance energy
  E_sample.resize(NSamples);
  // Calculate correlated energies
  for (int s = 0; s < NSamples; s++) {
    double x2 = gsl_ran_gaussian(r, 1.0);
    x2 = corr * Ref_sample[s][0] +
         x2 * sqrt(std::max(0.0, 1. - gsl_pow_2(corr)));
    E_sample[s] = E_cm + x2 * dE_cm;
    if (E_sample[s] < (-1.0 * Reac.Q)) {
      std::cout << "ERROR: Resonance energy cannot be less than the Q-value\n"
                << "       for resonance: " << E_cm << " keV\n";
      std::exit(EXIT_FAILURE);
    }
  }

  /*
    std::cout << "index: " << index << "\n";
    if(index==2 && isUpperLimit==false){
    for(int s=0; s<NSamples; s++)
    testfile << E_sample[s] << "\n";
    }
   */

  // ------------------------------
  // now the resonance strength if it's known
  if (wg > 0.0) {
    NChannels = 0;

    // check that the uncertainty is reasonable
    if (isZero(dwg)) {
      std::cout << "ERROR: You MUST specify a resonance strength uncertainty "
                   "for resonance: "
                << index << " at " << E_cm << " keV\n";
      std::cout << "       wg = " << wg << " +/- " << dwg << "\n";
      std::exit(EXIT_FAILURE);
    }

    wg_sample.resize(NSamples);

    // Find the lognormal parameters to generate the random partial width
    if (dwg < 0.0) {
      mu = gsl_sf_log(wg);
      sigma = gsl_sf_log(-1.0 * dwg);
    } else {
      // Convert input values (expectation value and standard deviation)
      // to lognormal mu and sigma
      logNormalize(wg, dwg, mu, sigma);
    }

    // Correlation parameter
    corr = 0.0;
    if (isWidthCorrelated)
      corr = smallestdwg * wg / dwg;

    // Generate the correlated samples
    for (int s = 0; s < NSamples; s++) {
      double x2 = gsl_ran_gaussian(r, 1.0);
      // Correlate everything with the first known resonance strength, wg_0
      // using: wg_i = p*wg_0 + wg_i*sqrt(1-p^2)
      x2 = corr * Ref_sample[s][1] +
           x2 * sqrt(std::max(0.0, 1. - gsl_pow_2(corr)));
      // Convert normally distributed sample into lognormal for this resonance
      wg_sample[s] = gsl_sf_exp(mu + sigma * x2);
    }

    /*
      std::cout << "index: " << index << "\n";
      if(index==2 && isUpperLimit==false){
      for(int s=0; s<NSamples; s++)
      testfile << wg_sample[s] << "\n";
      }
     */

  } else {

    //------------------------------
    // Now the partial widths and
    // multiplicitive scale applied due to energy shifts
    NChannels = 3;
    for (int channel = 0; channel < 3; channel++) {
      // Skip everything if G[channel]=0

      // G_sample.resize(NSamples);
      std::vector<double> G_temp;
      std::vector<double> erFrac_temp;
      G_temp.resize(NSamples, 0.0);
      erFrac_temp.resize(NSamples, 1.0);

      // Skip channel 2 (third channel) if it's zero, otherwise make
      // sure the partial width is defined for G1 and G2
      if (channel == 2 && isZero(G[channel])) {
        G_sample.push_back(G_temp);
        erFrac.push_back(erFrac_temp);
        NChannels = 2;
        continue;
      } else if (channel < 2 && isZero(G[channel])) {
        std::cout << "ERROR: You MUST specify a partial width for resonance: "
                  << index << " at " << E_cm << " keV\n";
        std::cout << "       G" << channel + 1 << " = " << G[channel] << " +/- "
                  << dG[channel] << "\n";
        std::exit(EXIT_FAILURE);
      }
      //      std::cout << "NChannels = " << NChannels << " " << channel <<
      //      "\n";

      // First if this width is a normal, known width
      if (!(isUpperLimit && isZero(dG[channel]))) {

        // check that the uncertainty is reasonable
        if (isZero(dG[channel])) {
          std::cout << "ERROR: You MUST specify partial width uncertainties "
                       "for resonance: "
                    << index << " at " << E_cm << " keV\n";
          std::cout << "       G" << channel + 1 << " = " << G[channel]
                    << " +/- " << dG[channel] << "\n";
          std::exit(EXIT_FAILURE);
        }

        // Find the lognormal parameters to generate the random partial width
        if (dG[channel] < 0.0) {
          mu = gsl_sf_log(G[channel]);
          sigma = gsl_sf_log(-1.0 * dG[channel]);
        } else {
          logNormalize(G[channel], dG[channel], mu, sigma);
        }

        // Calculate the correlated partial widths for this channel
        corr = 0.0;
        if (isWidthCorrelated)
          corr = smallestdG[channel] * G[channel] / dG[channel];
        for (int s = 0; s < NSamples; s++) {
          double x2 = gsl_ran_gaussian(r, 1.0);
          x2 = corr * Ref_sample[s][channel + 1] +
               x2 * sqrt(std::max(0.0, 1. - gsl_pow_2(corr)));
          G_temp[s] = gsl_sf_exp(mu + x2 * sigma);
        }

        // Or if it is an upper limit
      } else {

        double A; // constants

        // Is this the Gamma channel?
        if (channel == Reac.getGamma_index()) {
          std::cout << "Res " << index << " at E_cm = " << E_cm << " keV:\n"
                    << "      Channel " << channel << " is Gamma_gamma\n";
          A = (8.0 * M_PI * (L[channel] + 1) /
               (L[channel] *
                gsl_pow_2(gsl_sf_doublefact(2 * L[channel] + 1)))) *
              gsl_pow_int((E_cm / 197.326968), (2 * L[channel] + 1));
          for (int s = 0; s < NSamples; s++) {
            do {
              // Randomise Porter Thomas according to it's uncertainty.
              double PTi = 0.0;
              if (dPT[channel] < 0.0) {
                // If it's negative, treat it as a factor uncertainty
                double mu = gsl_sf_log(PT[channel]);
                double sigma = gsl_sf_log(-dPT[channel]);
                PTi = gsl_ran_lognormal(r, mu, sigma);
              } else {
                // otherwise just normal randomization
                double dof = 2. * gsl_pow_2(PT[channel] / dPT[channel]);
                PTi = PT[channel] * gsl_ran_chisq(r, dof) / dof;
                if (gsl_isinf(dof))
                  PTi = PT[channel];
              }

              G_temp[s] = A * PTi * gsl_ran_chisq(r, 1.0);

              ptfile << index << "  " << s << "  " << PTi << "  "
                     << G_temp[s] / A << endl;

            } while (G_temp[s] > G[channel] && G[channel] != 0.0);
          }
          // if it's not the Gamma channel
        } else {

          //	  std::cout << "Res " << index << " at E_cm = " << E_cm <<  "
          // keV:\n"
          // 	    << "      Channel " << channel << " is Gamma_particle\n";

          // If it's an exit particle, we need to account for the Q-value
          if (E_cm > 0.0 || channel != 0) {
            if (channel == 0) {
              P = PenFactor(E_cm, L[channel], M0, M1, Z0, Z1, R);
            } else if (channel == 1) {
              P = PenFactor(E_cm + Reac.Q - Reac.Qexit - Exf, L[channel],
                            M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R);
            } else if (channel == 2) {
              P = PenFactor(E_cm + Reac.Q - Reac.Qexit, L[channel],
                            M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R);
            }
            // ((hbar c)^2)/u = 41.80159024 MeV^2 fm^2
            A = 2.0 * 41.80161396 * P / (mue * gsl_pow_2(R));
          } else {
            P = 1.0;
            A = 1.0;
          }
          for (int s = 0; s < NSamples; s++) {
            // Randomise Porter Thomas mean value
            double PTi = 0.0;
            // Either as a factor uncertainty
            if (dPT[channel] < 0.0) {
              //							std::cout
              //<< PT[channel] << " " << dPT[channel] << "\n";
              double mu = gsl_sf_log(PT[channel]);
              double sigma = gsl_sf_log(-dPT[channel]);
              PTi = gsl_ran_lognormal(r, mu, sigma);
              // or as a normal Gaussian uncertainty
            } else {
              double dof = 2. * gsl_pow_2(PT[channel] / dPT[channel]);
              PTi = PT[channel] * gsl_ran_chisq(r, dof) / dof;
              if (gsl_isinf(dof))
                PTi = PT[channel];
            }

            // if an upper limit is entered, make sure the sample is
            // less than it.
            do {
              G_temp[s] = A * PTi * gsl_ran_chisq(r, 1.0);
            } while (G_temp[s] > G[channel]);
            ptfile << s << "  " << index << "  " << P << "  " << PTi << "  "
                   << G_temp[s] << endl;
          } // for(int s=0; s<NSamples; s++)
        } // if(Gamma_gamma) else {
      } // End else if it's an upper limit

      //      std::cout << "Pushing back channel " << channel << "\n";
      // By this point, we should have a bunch of samples for this
      // channel. Put them in the G_sample vector for saving
      G_sample.push_back(G_temp);

      //--------------------------------------------------
      // Now do energy shift effect vector (keep separate for debugging)

      // Is this the Gamma channel?
      if (channel == Reac.getGamma_index()) {
        if (channel == 1) {
          for (int s = 0; s < NSamples; s++) {
            erFrac_temp[s] =
                pow(((E_sample[s] + Reac.Q - Exf) / (E_cm + Reac.Q - Exf)),
                    (2. * L[channel] + 1.));
          }
        } else if (channel == 2) {
          for (int s = 0; s < NSamples; s++) {
            erFrac_temp[s] = pow(((E_sample[s] + Reac.Q) / (E_cm + Reac.Q)),
                                 (2. * L[channel] + 1.));
          }
        }
        // if it's not the gamma channel
      } else {
        if (channel == 0) {
          meanPen = PenFactor(E_cm, L[channel], M0, M1, Z0, Z1, R);

          for (int s = 0; s < NSamples; s++) {
            if (E_sample[s] > 0.0 && E_cm > 0.0) {
              erFrac_temp[s] =
                  PenFactor(E_sample[s], L[channel], M0, M1, Z0, Z1, R) /
                  meanPen;
            } else {
              erFrac_temp[s] = 1.0;
            }
          }
        } else if (channel == 1) {
          // std::cout << channel << "\n";
          meanPex = PenFactor(E_cm + Reac.Q - Reac.Qexit - Exf, L[channel],
                              M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R);
          for (int s = 0; s < NSamples; s++) {
            erFrac_temp[s] =
                PenFactor(E_sample[s] + Reac.Q - Reac.Qexit - Exf, L[channel],
                          M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R) /
                meanPex;
          }
        } else if (channel == 2) {
          meanPex = PenFactor(E_cm + Reac.Q - Reac.Qexit, L[channel],
                              M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R);
          for (int s = 0; s < NSamples; s++) {
            erFrac_temp[s] =
                PenFactor(E_sample[s] + Reac.Q - Reac.Qexit, L[channel],
                          M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R) /
                meanPex;
          }
        }
      }
      erFrac.push_back(erFrac_temp);

    } // end for(int channel=0; channel<3; channel++)
  } // end if(wg > 0) else

  /*
    for(int s=0; s<NSamples ; s++){
    testfile << E_sample[s];
    for(int i = 0; i < 3; i++){
    testfile << " " << erFrac[i][s];
    }
    testfile << "\n";
    }
   */

  /*
    if(index==0 && isUpperLimit==false){
    for(int s=0; s<NSamples; s++)
    xtestfile << G_sample[0][s] << "  " << G_sample[1][s] << "  " <<
    G_sample[2][s] << "\n";
    }
   */
}
//----------------------------------------------------------------------
// Write the samples to a file
void Resonance::writeSamples(std::ofstream &samplefile, int s) {

  std::stringstream buffer;
  //  std::cout << s << "\n";
  //  std::cout << G[0] << " " << G[1] << "\n";
  buffer << std::scientific;
  buffer << std::setw(12) << std::setprecision(5) << E_sample[s] << " ";
  if (wg_sample.size() > 0) {
    buffer << std::setw(10) << std::setprecision(3) << wg_sample[s] << " ";
    buffer << std::setw(10) << std::setprecision(3) << 0 << " " << std::setw(10)
           << std::setprecision(3) << 0 << " " << std::setw(10)
           << std::setprecision(3) << 0 << " ";
    // buffer <<  wg_sample[s] << " ";
    // buffer <<  0 << " "
    //	       <<  0 << " "
    //	       <<  0 << " ";
  } else {
    buffer << std::setw(10) << std::setprecision(3) << 0 << " ";
    for (int channel = 0; channel < NChannels; channel++) {
      buffer << std::setw(10) << std::setprecision(3) << G_sample[channel][s]
             << " ";
      // buffer << G_sample[channel][s] << " ";
    }
    for (int channel = NChannels; channel < 3; channel++) {
      buffer << std::setw(10) << std::setprecision(3) << 0 << " ";
      // buffer <<  0 << " ";
    }
    //	       << std::setw(10) << std::setprecision(5) << G_sample[1][s] << "
    //";
    //	       << std::setw(10) << std::setprecision(5) << G_sample[2][s] << "
    //";
  }
  buffer << " ";

  samplefile << buffer.str();
}

//----------------------------------------------------------------------
// Function to numerically integrate broad resonances
double Resonance::calcBroad(double T) {
  ratesmc::runSampleBatch(
      NSamples, "broad resonance", index, T, Rate_sample,
      [this, T](int s, gsl_integration_cquad_workspace *workspace,
                ratesmc::IntegrationDiagnostics &diagnostics) {
        return NumericalRate(T, E_sample[s], G_sample[0][s], G_sample[1][s],
                             G_sample[2][s], erFrac[0][s], erFrac[1][s],
                             erFrac[2][s], false, workspace, diagnostics);
      });

  // Write the classical integrand only on the calling thread.
  ratesmc::IntegrationDiagnostics diagnostics;
  const double result = NumericalRate(T, E_cm, G[0], G[1], G[2], 1.0, 1.0, 1.0,
                                      true, nullptr, diagnostics);
  ratesmc::finishIntegration("broad resonance", index, T, -1, diagnostics);
  integrandfile << std::endl;
  return result;
}

//----------------------------------------------------------------------
// Function to calculate the rate for a narrow resonance
double Resonance::calcNarrow(double T) {

  //  double classicalRate=0.0;

  // If wg is already defined, it's easy
  if (wg > 0) {
    classicalRate = singleNarrow(wg, E_cm, T);
    for (int s = 0; s < NSamples; s++) {
      // If the sampled energy of a resonance is 0 or less, just set rate to
      // zero
      if (E_sample[s] > 0) {
        Rate_sample[s] = singleNarrow(wg_sample[s], E_sample[s], T);
      } else {
        Rate_sample[s] = 0.0;
      }
    }
    // If wg isn't defined, do the same thing with the partial widths
    // (remembering to propagate any energy uncertainty)
  } else {
    // Calculate the sum samples from Gammas
    double omega = (2. * Jr + 1.) / ((2. * J1 + 1.0) * (2. * J0 + 1.0));

    // Classical value using the input values for Gamma and E
    double g = G[0] * G[1] / (G[0] + G[1] + G[2]);
    classicalRate = singleNarrow(omega * g, E_cm, T);

    // Now the MC Rate.
    for (int s = 0; s < NSamples; s++) {
      // Here, I need to make a fudge to integrate a sample if its
      // energy is negative.
      if (E_sample[s] > 0.0) {
        Rate_sample[s] =
            omega *
            ((G_sample[0][s] * G_sample[1][s] * erFrac[0][s] * erFrac[1][s]) /
             (G_sample[0][s] * erFrac[0][s] + G_sample[1][s] * erFrac[1][s] +
              G_sample[2][s] * erFrac[2][s])) *
            exp(-11.605 * E_sample[s] / T);
      } else {
        ratesmc::IntegrationDiagnostics diagnostics;
        ++diagnostics.integrated_narrow;
        const double result = NumericalRate(
            T, E_sample[s], G_sample[0][s], G_sample[1][s], G_sample[2][s],
            erFrac[0][s], erFrac[1][s], erFrac[2][s], false, nullptr,
            diagnostics);
        ratesmc::finishIntegration("narrow resonance", index, T, s,
                                   diagnostics);
        Rate_sample[s] = result;
      }
    } // Loop over samples
  } // If wg is/not known

  return classicalRate;
}

//----------------------------------------------------------------------
// Multiple the rate samples by a constant
void Resonance::scaleByConstant(double RateFactor) {
  std::transform(Rate_sample.begin(), Rate_sample.end(), Rate_sample.begin(),
                 [RateFactor](double &c) { return c * RateFactor; });
}
//----------------------------------------------------------------------
// Print out the rate
void Resonance::printRate() {

  // Convert all vector to an array
  double *Rate_Array = &Rate_sample[0];

  // If there are enough samples, calculate the mean, variance,
  // log-mean and log-variance and bin the rates. The GSL error handler
  // is disabled at startup, so log-domain errors are returned as statuses.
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
// Simple function to calculate the rate for a single, narrow,
// isolated resonance
double Resonance::singleNarrow(double wg, double E, double T) {
  return wg * exp(-11.605 * E / T);
}

struct Resonance::IntegrationContext {
  const Resonance &resonance;
  bool writeIntegrand;
  double Pr, Pr_exit, Er, temperature, G0, G1, G2, threshold;
  ratesmc::IntegrationDiagnostics &diagnostics;
};

// Numerical kernel shared by Monte Carlo and classical integration.
double Resonance::NumericalRate(
    double T, double E, double G0, double G1, double G2, double erFrac0,
    double erFrac1, double erFrac2, bool writeIntegrand,
    gsl_integration_cquad_workspace *workspace,
    ratesmc::IntegrationDiagnostics &diagnostics) const {
  const double invalid = std::numeric_limits<double>::quiet_NaN();
  double Pr = 0.0, Pr_exit = 0.0;
  const int gammaIndex = Reac.getGamma_index();

  // Keep integration above the reaction threshold. A spectator particle
  // does not truncate the integration range.
  double E_min = EMin;
  if (Reac.Qexit > Reac.Q && gammaIndex == 2) {
    E_min += Reac.Qexit + Exf - Reac.Q;
  } else if (Reac.Q < 0.0) {
    E_min -= Reac.Q;
  }
  const double E_max = 10.0;

  G0 *= erFrac0;
  G1 *= erFrac1;
  G2 *= erFrac2;

  const double threshold = std::max(0.0, -1 * Reac.Q);
  if (E_cm > threshold && E < threshold) {
    // Convert the entrance width to C2S*Theta_sp below threshold.
    ++diagnostics.sampled_neg;
    const double penetration =
        PenFactor(E_cm, L[0], M0, M1, Z0, Z1, R, &diagnostics);
    if (diagnostics.callback_status != GSL_SUCCESS)
      return invalid;
    G0 = mue * gsl_pow_2(R) * G0 / (2.0 * 41.80161396 * penetration);
  } else if (E_cm < threshold && E > threshold) {
    ++diagnostics.subsampled_pos;
    const double penetration =
        PenFactor(E, L[0], M0, M1, Z0, Z1, R, &diagnostics);
    if (diagnostics.callback_status != GSL_SUCCESS)
      return invalid;
    G0 = G0 * 2.0 * 41.80161396 * penetration / (mue * gsl_pow_2(R));
  }

  if (E > threshold) {
    Pr = PenFactor(E, L[0], M0, M1, Z0, Z1, R, &diagnostics);
    if (diagnostics.callback_status != GSL_SUCCESS)
      return invalid;
    if (isZero(Pr))
      return 0.0;
  }

  if (gammaIndex == 2) {
    // For the observed particle decay, account for the final excitation.
    Pr_exit = PenFactor(E + Reac.Q - Reac.Qexit - Exf, L[1], M0 + M1 - M2, M2,
                        Z0 + Z1 - Z2, Z2, R_exit, &diagnostics);
  } else if (gammaIndex == 1 && NChannels == 3) {
    // Ignore the final excitation for the spectator channel.
    Pr_exit = PenFactor(E + Reac.Q - Reac.Qexit, L[2], M0 + M1 - M2, M2,
                        Z0 + Z1 - Z2, Z2, R_exit, &diagnostics);
  }
  if (diagnostics.callback_status != GSL_SUCCESS)
    return invalid;

  IntegrationContext context{*this, writeIntegrand, Pr, Pr_exit, E, T,
                             G0, G1, G2, threshold, diagnostics};
  gsl_function F{&Resonance::integrandCallback, &context};
  gsl_odeiv2_system sys{&Resonance::odeCallback, nullptr, 1, &context};
  const double totalWidth = G0 + G1 + G2;
  return ratesmc::integrateRate(
      F, sys, E_min, E_max, 1e-6, workspace, diagnostics,
      [E, totalWidth](double x, double &h) {
        // Limit a step that would approach the resonance from below.
        if (x < E && (x + h) > (E - 3.0 * totalWidth) && h > totalWidth)
          h = totalWidth;
      });
}

// Both callbacks use the same physical integrand. Only CQUAD uses a NaN at
// the resonance point as a subdivision hint and emits classical trace data.
double Resonance::Integrand(double x, const IntegrationContext &context,
                            bool useCquad) const {
  const double invalid = std::numeric_limits<double>::quiet_NaN();
  auto &diagnostics = context.diagnostics;
  if (diagnostics.callback_status != GSL_SUCCESS)
    return invalid;

  const double Er = context.Er;
  double G0 = context.G0;
  const double G1 = context.G1, G2 = context.G2;
  const int gammaIndex = Reac.getGamma_index();
  double Scale[3];
  const double PEK = 6.56618216E-1 / mue;
  const double P = PenFactor(x, L[0], M0, M1, Z0, Z1, R, &diagnostics);
  if (diagnostics.callback_status != GSL_SUCCESS)
    return invalid;
  const double omega = (2. * Jr + 1.) / ((2. * J0 + 1.) * (2. * J1 + 1.));

  if (Er > context.threshold) {
    Scale[0] = P / context.Pr;
  } else {
    Scale[0] = 1.0;
    G0 = 2.0 * P * G0 * 41.80161396 / (mue * gsl_pow_2(R));
  }

  for (int i = 1; i < 3; i++) {
    if (!(G[i] > 0.0)) {
      Scale[i] = 1.0;
    } else if (i == gammaIndex) {
      if (i == 1)
        Scale[i] =
            pow((Reac.Q + x - Exf) / (Reac.Q + Er - Exf), (2. * L[i] + 1.0));
      else
        Scale[i] = pow((Reac.Q + x) / (Reac.Q + Er), (2. * L[i] + 1.0));
    } else {
      const double E_exit =
          i == 1 ? Reac.Q + x - Reac.Qexit - Exf : Reac.Q + x - Reac.Qexit;
      if (E_exit > 0.0) {
        const double P_exit = PenFactor(E_exit, L[i], M0 + M1 - M2, M2,
                                        Z0 + Z1 - Z2, Z2, R_exit, &diagnostics);
        if (diagnostics.callback_status != GSL_SUCCESS)
          return invalid;
        Scale[i] = P_exit / context.Pr_exit;
      } else {
        Scale[i] = 0.0;
      }
    }
  }

  const double S1 = PEK * omega * Scale[0] * G0 * Scale[1] * G1;
  const double S2 = gsl_pow_2(Er - x) +
      0.25 * gsl_pow_2(G0 * Scale[0] + G1 * Scale[1] + G2 * Scale[2]);
  const double S3 = exp(-11.605 * x / context.temperature);
  const bool singular =
      useCquad && fabs(x - Er) <= std::numeric_limits<double>::epsilon() * Er;
  const double integrand = singular ? invalid : S1 * S3 / S2;
  if (!singular && !std::isfinite(integrand)) {
    ratesmc::markCallbackFailure(diagnostics, GSL_EBADFUNC, x);
    return invalid;
  }

  if (useCquad && context.writeIntegrand) {
    const double sfactor = (S1 / S2) * exp(0.989510 * Z0 * Z1 * sqrt(mue / x));
    integrandfile << std::scientific << std::setprecision(9) << x << " "
                  << integrand << " " << sfactor << " " << P << std::endl;
  }
  return integrand;
}

double Resonance::integrandCallback(double x, void *params) noexcept {
  const auto &context = *static_cast<const IntegrationContext *>(params);
  try {
    return context.resonance.Integrand(x, context, true);
  } catch (...) {
    ratesmc::markCallbackFailure(context.diagnostics, GSL_EFAILED, x);
    return std::numeric_limits<double>::quiet_NaN();
  }
}

int Resonance::odeCallback(double x, const double[], double dydx[],
                           void *params) noexcept {
  const auto &context = *static_cast<const IntegrationContext *>(params);
  try {
    const double value = context.resonance.Integrand(x, context, false);
    if (context.diagnostics.callback_status != GSL_SUCCESS)
      return context.diagnostics.callback_status;
    dydx[0] = value;
    return GSL_SUCCESS;
  } catch (...) {
    ratesmc::markCallbackFailure(context.diagnostics, GSL_EFAILED, x);
    return context.diagnostics.callback_status;
  }
}

//----------------------------------------------------------------------
double Resonance::getSFactor(double E, int samp) {

  if (!isBroad)
    return 0.0;

  // Pass samp=-1 to use the central values, or samp>=0 to use MC samples
  double E_cm_samp;
  double G_samp[3];
  if (samp == -1) {
    E_cm_samp = E_cm;
    G_samp[0] = G[0];
    G_samp[1] = G[1];
    G_samp[2] = G[2];
  } else {
    E_cm_samp = E_sample[samp];
    for (int i = 0; i < 3; i++)
      G_samp[i] = G_sample[i][samp];
  }

  // double PEK = 6.56618216E-1 / mue; // a correction factor
  double P = PenFactor(E, L[0], M0, M1, Z0, Z1, R);
  double Pr, Pr_exit;
  double P_exit, E_exit = 0.;
  double omega = (2. * Jr + 1.) / ((2. * J0 + 1.) * (2. * J1 + 1.));

  double Scale[3];

  double eta = 0.989510 * Z0 * Z1 * sqrt(mue / E);

  //  The penetration factor at the resonance energy (the "true" PF)
  if (E_cm_samp > 0.0) {
    Pr = PenFactor(E_cm_samp, L[0], M0, M1, Z0, Z1, R);
  } else {
    Pr = 0.0;
  }

  // Calculate the exit particle energy, depends on if it is spectator
  if (Reac.getGamma_index() == 2) {
    // if exit particle is observed decay, take final excitation into account
    Pr_exit = PenFactor(E_cm_samp + Reac.Q - Reac.Qexit - Exf, L[1],
                        M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2, R_exit);
  } else if (Reac.getGamma_index() == 1 && NChannels == 3) {
    // ignore spectator final excitation if it is spectator
    Pr_exit = PenFactor(E_cm_samp + Reac.Q - Reac.Qexit, L[2], M0 + M1 - M2, M2,
                        Z0 + Z1 - Z2, Z2, R_exit);
  }
  // std::cout << "res " << E << " Pr=" << Pr << " Pr_exit=" << Pr_exit <<
  // std::endl;

  // Entrance particle scale
  if (E_cm_samp > 0.0) {
    Scale[0] = P / Pr;
  } else {
    Scale[0] = 2.0 * P * 41.80161396 / (mue * gsl_pow_2(R));
    // Scale[0] = 1.0;
    //		G0 = 2.0 * P * G0 * 41.80161396 / (mue * gsl_pow_2(R));
  }

  // std::cout << "res " << E << " Scale[0]=" << Scale[0] << std::endl;

  // Exit and spectator scales
  for (int i = 1; i < 3; i++) {
    if (G_samp[i] > 0.0) {
      if (i == Reac.getGamma_index()) {
        if (i == 1)
          Scale[i] = pow((Reac.Q + E - Exf) / (Reac.Q + E_cm_samp - Exf),
                         (2. * L[i] + 1.0));
        // std::cout << Exf << " " << L[1] << std::endl;
        if (i == 2)
          Scale[i] =
              pow((Reac.Q + E) / (Reac.Q + E_cm_samp), (2. * L[i] + 1.0));
      } else {
        if (i == 1)
          E_exit = Reac.Q + E - Reac.Qexit - Exf;
        if (i == 2)
          E_exit = Reac.Q + E - Reac.Qexit;
        if (E_exit > 0.0) {
          P_exit = PenFactor(E_exit, L[i], M0 + M1 - M2, M2, Z0 + Z1 - Z2, Z2,
                             R_exit);
          Scale[i] = P_exit / Pr_exit;
        } else {
          Scale[i] = 0.0;
        }
      }
    } else {
      Scale[i] = 1;
    }
  }

  double Consts = 0.656618216 / mue; // pi*hbar^2/(2*mu) in MeV.b
  double S1 = exp(eta);
  double S2 = omega * Scale[0] * G_samp[0] * Scale[1] * G_samp[1];
  double S3 = gsl_pow_2(E_cm_samp - E) +
              0.25 * gsl_pow_2(G_samp[0] * Scale[0] + G_samp[1] * Scale[1] +
                               G_samp[2] * Scale[2]);

  // std::cout << "res " << E << " Scale[1]=" << Scale[1]
  //					<< " Scale[2]=" << Scale[2] <<
  // std::endl;

  //	std::cout << omega << " " << G[0] << " " << G[1] << " ";
  //	std::cout << Scale[0] << " " << Scale[1] << " " << Scale[2] << "\n";
  //	std::cout << S1 << " " << S2 << " " << S3 << "\n";

  double SFactor =
      Consts * S1 * S2 / S3; //*3.7318e10*(pow(mue,-0.5)*pow(Temp,-1.5));

  return SFactor;
}

void Resonance::print() {

  //  cout << "--------------------------------------------------" << "\n";
  // cout << "     This is resonance: " << index << "\n";
  cout << " Resonace " << std::setw(3) << index << "    E_cm = " << E_cm
       << " +/- " << dE_cm << "\n";
  cout << "                 wg   = " << wg << " +/- " << dwg << "\n";
  cout << "                 Jr   = " << Jr << "\n";
  cout << "                 G1   = " << G[0] << " +/- " << dG[0]
       << " (L = " << L[0] << ")\n";
  if (isUpperLimit)
    cout << "                 PT   = " << PT[0] << " +/- " << dPT[0] << "\n";
  cout << "                 G2   = " << G[1] << " +/- " << dG[1]
       << " (L = " << L[1] << ")\n";
  if (isUpperLimit)
    cout << "                 PT   = " << PT[1] << " +/- " << dPT[1] << "\n";
  cout << "                 G3   = " << G[2] << " +/- " << dG[2]
       << " (L = " << L[2] << ")\n";
  if (isUpperLimit)
    cout << "                 PT   = " << PT[2] << " +/- " << dPT[2] << "\n";
  cout << "                 Exf  = " << Exf << "\n";
  cout << "           Integrated = " << isBroad << "\n";
  cout << "          Upper Limit = " << isUpperLimit << "\n";
  cout << "    Energy Correlated = " << isECorrelated << "\n";
  cout << "     Width Correlated = " << isWidthCorrelated << "\n";
  cout << "   Corresponding res. = " << CorresRes << "\n";
  cout << "                 Frac = " << Frac << "\n";

  //  cout << "--------------------------------------------------" << "\n";
  int NPrintSamples = 5;
  cout << "First " << NPrintSamples << " samples    -------\n";
  cout << "E_cm: ";
  //  cout << E_sample.size() << "\n";
  // Print energy samples
  for (int s = 0; s < NPrintSamples; s++) {
    cout << E_sample[s] << " ";
  }
  cout << "\n";

  // Print wg samples
  if (wg_sample.size() > 0) {
    cout << "wg: ";
    for (int s = 0; s < NPrintSamples; s++) {
      cout << wg_sample[s] << " ";
    }
    cout << "\n";
  }

  // Print Gamma samples
  for (int i = 0; i < NChannels; i++) {
    if (G_sample[i].size() > 0) {
      cout << "G" << i << ": ";
      for (int s = 0; s < NPrintSamples; s++) {
        cout << G_sample[i][s] << " ";
      }
      cout << "\n";
    }
  }
  cout << "\n";
}
void Resonance::write() {

  //  logfile << "--------------------------------------------------" << "\n";
  // logfile << "     This is resonance: " << index << "\n";
  logfile << " Resonance " << std::setw(3) << index << "    E_cm = " << E_cm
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
  logfile << "\n";
}
