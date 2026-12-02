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

#ifndef _Interference_h_
#define _Interference_h_

#include <iostream>
#include <memory>
#include <vector>

#include <gsl/gsl_integration.h>

namespace ratesmc {
struct IntegrationDiagnostics;
}

class Reaction;
class Resonance;

class Interference {

public:
  // Constructor
  Interference(Reaction &R, int i, int IntfSign);
  // Destructor
  ~Interference();
  Interference(Interference &&) noexcept;

  // Getters
  int getIndex() { return index; }
  int getSign() { return IntfSign; }

  // Setters
  void setIndex(int i) { index = i; }

  void addResonance(std::unique_ptr<Resonance> resonance, int index);

  // Make the MC samples
  void makeSamples(std::vector<std::vector<double>> Ref_sample, double, double,
                   double[3]);

  // Functions that do stuff
  // Functions to calculate the rate from this resonance. They return
  // the traditional rate and fill 'Rate', which is a vector of rate
  // samples for this resonance at temperature T
  double calcBroad(double T);

  void scaleByConstant(double RateFactor);

  void printRate();

  void putRateSample(int s, double rate) { Rate_sample[s] = rate; }
  double getRateSample(int s) { return Rate_sample[s]; }

  double getSFactor(double E, int sign, int samp);

  void writeSamples(std::ofstream &samplefile, int s);

  // print a summary of the resonance
  void print();
  void write();

private:
  // Access to the reaction
  Reaction &Reac;

  struct IntegrationContext;
  double NumericalRate(double T, const double E_sample[2],
                       const double G_sample[2][3], const double erFrac[2][3],
                       double sign, bool writeIntegrand,
                       gsl_integration_cquad_workspace *w,
                       ratesmc::IntegrationDiagnostics &d) const;
  double evaluateIntegrand(double x, IntegrationContext &ctx, bool ode) const;
  static double integrandCallback(double x, void *params) noexcept;
  static int rhsCallback(double x, const double y[], double dydx[],
                         void *params) noexcept;

  std::unique_ptr<Resonance> Res[2];

  int IntfSign;
  double mue = 0.0;

  int index;
  double M0 = 0.0, M1 = 0.0, M2 = 0.0;
  int Z0 = 0, Z1 = 0, Z2 = 0;
  double Jr[2]{}, J0 = 0.0, J1 = 0.0;
  double R = 0.0;
  double E_cm[2]{};
  double G[2][3]{};
  double Exf[2]{};
  double NChannels[2]{};
  int L[2][3]{};

  std::vector<int> sign_sample;

  // The rate from this interfering pair
  // double classicalRate;
  std::vector<double> Rate_sample; // length is number of samples
  double MeanRate = 0.0, MedianRate = 0.0, RateMu = 0.0, RateSigma = 0.0;
};

// Junk to get GSL to play with classes
/*
template< typename F >
class gsl_function_pp : public gsl_function {
public:
  gsl_function_pp(const F& func) : _func(func) {
    function = &gsl_function_pp::invoke;
    params=this;
  }
private:
  const F& _func;
  static double invoke(double x, void *params) {
    return static_cast<gsl_function_pp*>(params)->_func(x);
  }
};
*/

#endif
