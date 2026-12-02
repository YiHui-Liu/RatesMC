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

#include <chrono>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <memory>
#include <stdexcept>

#include <gsl/gsl_errno.h>
#include <gsl/gsl_version.h>
#include "gsl/gsl_sf_log.h"

#include "Parallel.h"
#include "RatesMC.h"
#include "Reaction.h"
#include "Resonance.h"
#include "RunStatus.h"
#include "Utilities.h"

#ifndef RATESMC_COMPILER
#define RATESMC_COMPILER "unknown"
#endif

#ifndef GIT_COMMIT_HASH
#define GIT_COMMIT_HASH "?"
#endif

namespace {

// Run the calculation.  By the time this is called, RUNNING has been
// published and any explicit random seed has been validated, so no result
// stream is truncated for an invalid invocation.
int runRatesMC(ratesmc::RunStatus &runStatus) {

  // Input and output files
  std::string ofilename = "RatesMC.out";
  std::string ofullfilename = "RatesMC.full";
  std::string ifilename = "RatesMC.in";
  outfile.open(ofilename);
  outfullfile.open(ofullfilename);
  // Open log file
  logfile.open("RatesMC.log");
  // Open the test file for writing samples, etc.
  integrandfile.open("RatesMC.integ");
  // Open the file that stores Porter Thomas values
  ptfile.open("RatesMC.PT");
  // LaTeX output file
  latexfile.open("RatesMC.latex");
  // Reaction rate sample
  sampfile.open("RatesMC.samp");
  // Contribution file
  contribfile.open("RatesMC.cont");
  // Test file for storing debugging
  // testfile.open("test.dat");

  if (!outfile || !outfullfile || !logfile || !integrandfile || !ptfile ||
      !latexfile || !sampfile || !contribfile) {
    throw std::runtime_error("could not open one or more output files");
  }

  // Write the welcome screen
  WelcomeScreen();

  // Configure the optional OpenMP runtime once the log file is available.
  ratesmc::configureOpenMP();
  logfile << "Build: C++ " << RATESMC_COMPILER << ", GSL " << gsl_version;
#ifdef _OPENMP
  logfile << ", _OPENMP=" << _OPENMP;
#endif
  logfile << '\n';

  // Report GSL domain/range errors through their return values instead of
  // aborting the process.
  gsl_set_error_handler_off();

  // Make a reaction. This is where everything is held
  auto Reac = std::make_unique<Reaction>();

  // Open the input file
  int ret = ReadInputFile(ifilename, Reac.get());

  if (ret != 0) {
    throw std::runtime_error("could not read input file " + ifilename);
  }

  // Make output file headers
  writeOutputFileHeaders(Reac.get());
  Reac->setupContribHeader();

  // Set up the random sampler
  setupRandom();

  // Prepare MC samples
  //  - For each resonance, sample all input parameters
  //  - Store every input parameter in a matrix (column = parameter, row =
  //  sample)
  //  -
  Reac->prepareSamples();

  // Write the reaction information to log file for diagnostics
  // Reac -> printReaction();
  Reac->writeReaction();

  // Before we write anything long, write the astrophysical S-factor
  Reac->writeSFactor(false);

  // Write all samples to a file for later analysis
  Reac->writeSamples();

  defineTemperatures();
  std::vector<double> classicalRate;

  // Keep the temperature loop serial. Only wide-resonance and interference
  // sample batches enter an OpenMP region.
  for (const double T : Temp) {
    std::cout << "\n--------------------------------------------------\n"
              << "Proc(0) T = " << T << '\n';
    logfile << "Temperature = " << T << " GK" << std::endl;
    integrandfile << "Temperature = " << T << " GK" << std::endl;

    // ------------------------
    // CALCULATE RATE
    // ------------------------

    // Calculate the non-resonant rate
    const auto nonResonantStart = std::chrono::steady_clock::now();
    double ADRate[2];
    for (int j = 0; j < 2; j++) {
      if (bTabulatedNonResonant) {
        // Calculate the non-resonant rate from a tabulated S-factor
        // For now, put it in the second ADRate entry
        ADRate[j] = Reac->calcNonResonantTabulated(T, j);
      } else {
        // New method of simply integrating the astrophysical s-factor
        ADRate[j] = Reac->calcNonResonantIntegrated(T, j);
      }
    }

    logfile << "Nonresonant wall_seconds="
            << std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                             nonResonantStart)
                   .count()
            << '\n';

    // Calculate the resonant rate
    double ResRate = Reac->calcResonant(T);

    // ------------------------
    // COLLECT RATE
    // ------------------------

    // The classical rates can be easily summed
    classicalRate.push_back(ADRate[0] + ADRate[1] + ResRate);
    validateTotalRate(classicalRate.back(), T, -1);
    // std::cout << "Classical Total Rate = " << classicalRate.back() << "\n";

    // Combine Resonance possibilities into the main corresponding resonance
    Reac->CombineResonancePossibilities();

    // Contribution array (NSamples)by(NRes+2)
    std::vector<std::vector<double>> Contributions;
    // Vector of rate samples at this temperature
    std::vector<double> RateSample;

    for (int s = 0; s < NSamples; s++) {

      // The non-resonant rate
      double ADRate0 = Reac->getARate(s, 0);
      double ADRate1 = Reac->getARate(s, 1);

      // Next get a vector that contains sample s from every resonance
      std::vector<double> resonancesSample = Reac->getResonantRateSample(s);

      // Sum the total rate
      double totalRate = ADRate0 + ADRate1;
      for (double res : resonancesSample) {
        // if( !std::isnan(res) )
        totalRate += res;
      }
      // std::cout << s << "  " << totalRate << "\n";

      validateTotalRate(totalRate, T, s);

      // A zero total rate is not a meaningful sample: keep the historical
      // not-a-number contribution instead of dividing by zero.
      const auto fraction = [totalRate](double rate) {
        return totalRate == 0.0 ? std::numeric_limits<double>::quiet_NaN()
                               : rate / totalRate;
      };

      // Calculate contribution for each resonance.
      std::vector<double> Cont;
      Cont.push_back(fraction(ADRate0));
      Cont.push_back(fraction(ADRate1));
      for (double res : resonancesSample)
        Cont.push_back(fraction(res));
      Contributions.push_back(Cont);

      // Fill the total reaction rate vector
      RateSample.push_back(totalRate);
    }

    // Write the contributions
    writeContributions(Contributions, T);

    // Write the rates + LaTeX
    writeRates(RateSample, classicalRate.back(), T);

    // Write the rate samples
    writeRateSamples(RateSample, T);

    /*
      #pragma omp critical
      {

      // print out the thread number and temperature
      // #pragma omp ordered
      std::cout << "Classical Resonant Rate (again) = " << ResRate << "\n";
      }
     */

    // Summarize any errors that may have occurred
    summarizeErrors(T);
    integrandfile << std::endl;
  }

  std::cout << " **************************************************\n";
  std::cout << " *                 Farewell!                      *\n";
  std::cout << " **************************************************\n";

  // Close every output stream and check the result: SUCCESS is published
  // only after all writers have been closed successfully.
  bool outputsClosed = true;
  auto closeOutput = [&outputsClosed](std::ofstream &stream, const char *name) {
    stream.close();
    if (!stream) {
      std::cerr << "ERROR: could not close " << name << std::endl;
      outputsClosed = false;
    }
  };
  closeOutput(logfile, "RatesMC.log");
  closeOutput(integrandfile, "RatesMC.integ");
  closeOutput(ptfile, "RatesMC.PT");
  closeOutput(outfile, "RatesMC.out");
  closeOutput(outfullfile, "RatesMC.full");
  closeOutput(sampfile, "RatesMC.samp");
  closeOutput(contribfile, "RatesMC.cont");
  closeOutput(latexfile, "RatesMC.latex");
  // testfile.close();

  if (!outputsClosed) {
    throw std::runtime_error("could not close one or more output files");
  }
  if (!runStatus.publishSuccess()) {
    throw std::runtime_error("could not publish SUCCESS");
  }

  return EXIT_SUCCESS;
}

} // namespace

int main(int argc, char **argv) {

  (void)argv;
  ratesmc::RunStatus runStatus("RatesMC.status");

  try {
    // The status file gates analysis: publish RUNNING before any result
    // stream is opened or truncated.
    runStatus.publishRunning();
    if (argc != 1) {
      throw std::runtime_error("custom filenames are not implemented");
    }
    // Reject a malformed explicit seed before truncating any output.
    validateRandomSeed();
    return runRatesMC(runStatus);
  } catch (const std::exception &e) {
    std::cerr << "ERROR: " << e.what() << std::endl;
    if (logfile.is_open()) {
      logfile << "ERROR: " << e.what() << std::endl;
      logfile.flush();
    }
    runStatus.publishFailed();
    return EXIT_FAILURE;
  } catch (...) {
    std::cerr << "ERROR: unknown exception" << std::endl;
    if (logfile.is_open()) {
      logfile << "ERROR: unknown exception" << std::endl;
      logfile.flush();
    }
    runStatus.publishFailed();
    return EXIT_FAILURE;
  }
}

void WelcomeScreen() {
  std::string hash = GIT_COMMIT_HASH;
  std::cout << std::endl;
  std::cout << " **************************************************"
            << std::endl;
  std::cout << " *                   RatesMC                      *"
            << std::endl;
  std::cout << " *        Copyright (C) 2022  R. Longland         *"
            << std::endl;
  std::cout << " *            V. " << VersionNumber << "  " << VersionDate
            << "             *" << std::endl;
  std::cout << " *             git hash: " << hash << "               *"
            << std::endl;
  std::cout << " * This program comes with ABSOLUTELY NO WARRANTY *"
            << std::endl;
  std::cout << " *                                                *"
            << std::endl;
  std::cout << " **************************************************"
            << std::endl;
  std::cout << "\n" << std::endl;

  logfile << std::endl;
  logfile << " **************************************************" << std::endl;
  logfile << " *                   RatesMC                      *" << std::endl;
  logfile << " *        Copyright (C) 2022  R. Longland         *" << std::endl;
  logfile << " *            V. " << VersionNumber << "  " << VersionDate
          << "             *" << std::endl;
  logfile << " *             git hash: " << hash << "               *"
          << std::endl;
  logfile << " * This program comes with ABSOLUTELY NO WARRANTY *" << std::endl;
  logfile << " *                                                *" << std::endl;
  logfile << " **************************************************" << std::endl;
  logfile << "\n" << std::endl;

  return;
}
