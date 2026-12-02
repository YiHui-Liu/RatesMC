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
 */

/* ======================================================================
   Parallel.h
   Description: Optional OpenMP support. Header-only so that serial builds
   need no extra object file and no OpenMP-capable compiler.

   Contract:
     - configureOpenMP()      : call ONCE from serial code after the log
                                file is open, before any parallel region.
     - useParallelSamples(n)  : true only for an OpenMP build, n > 16,
                                more than one thread available and no
                                enclosing parallel region.
     - logOpenMPTeam(t)       : call from serial code after a sample batch
                                (pass 1 for a serial batch). Records the
                                actual team size once per distinct value.

   Thread-count and scheduling policy (environment wins):
     OMP_NUM_THREADS unset -> 1 thread (serial by default)
     OMP_DYNAMIC     unset -> dynamic teams off
     OMP_SCHEDULE    unset -> omp_sched_dynamic with chunk 16
   ======================================================================
*/

#ifndef RATESMC_PARALLEL_H
#define RATESMC_PARALLEL_H

#include <cstdlib>
#include <fstream>
#include <iostream>
#include <sstream>
#include <string>

#ifdef _OPENMP
#include <omp.h>
#endif

/* Defined in src/Utilities.cpp and declared in include/Utilities.h.
   Declared here so this header stays independent of the heavy includes. */
extern std::ofstream logfile;

namespace ratesmc {

namespace parallel_detail {

// 0 means "nothing recorded yet"; thread counts are always >= 1.
inline unsigned long &lastLoggedThreads() {
  static unsigned long value = 0;
  return value;
}

inline bool &configured() {
  static bool value = false;
  return value;
}

inline void record(const std::string &line) {
  if (logfile.is_open()) {
    logfile << line << std::endl;
  } else {
    std::cerr << line << std::endl;
  }
}

#ifdef _OPENMP
inline const char *scheduleName(int kind) {
  switch (kind) {
  case omp_sched_static:
    return "static";
  case omp_sched_dynamic:
    return "dynamic";
  case omp_sched_guided:
    return "guided";
  case omp_sched_auto:
    return "auto";
  default:
    return "unknown";
  }
}
#endif

} // namespace parallel_detail

// Configure OpenMP defaults once, from serial code, and record the build and
// runtime metadata in the log file. Safe to call more than once; only the
// first successful call has an effect. If it is called from inside a parallel
// region nothing is changed and a warning is recorded.
inline void configureOpenMP() {
#ifdef _OPENMP
  if (omp_in_parallel()) {
    parallel_detail::record(
        "[Parallel] configureOpenMP() ignored: called inside a parallel "
        "region; OpenMP settings left untouched.");
    return;
  }
  if (parallel_detail::configured())
    return;
  parallel_detail::configured() = true;

  // Only fill in defaults for variables the user did not set; anything set in
  // the environment is deliberately left to the OpenMP runtime.
  const bool numThreadsFromEnv = std::getenv("OMP_NUM_THREADS") != nullptr;
  if (!numThreadsFromEnv)
    omp_set_num_threads(1);

  const bool dynamicFromEnv = std::getenv("OMP_DYNAMIC") != nullptr;
  if (!dynamicFromEnv)
    omp_set_dynamic(0);

  const bool scheduleFromEnv = std::getenv("OMP_SCHEDULE") != nullptr;
  if (!scheduleFromEnv)
    omp_set_schedule(omp_sched_dynamic, 16);

  omp_sched_t sched;
  int chunk = 0;
  omp_get_schedule(&sched, &chunk);
  const int rawKind = static_cast<int>(sched);
  const bool monotonic = (static_cast<unsigned>(sched) &
                          static_cast<unsigned>(omp_sched_monotonic)) != 0U;
  const int baseKind = rawKind & 0x7FFFFFFF;

  std::ostringstream msg;
  msg << "[Parallel] OpenMP enabled at build time: max_threads="
      << omp_get_max_threads() << " procs=" << omp_get_num_procs()
      << " dynamic=" << (omp_get_dynamic() ? "on" : "off")
      << " schedule=" << parallel_detail::scheduleName(baseKind)
      << " chunk=" << chunk << " monotonic=" << (monotonic ? "yes" : "no");
  parallel_detail::record(msg.str());

  std::ostringstream defaults;
  defaults << "[Parallel] defaults: "
           << (numThreadsFromEnv ? "OMP_NUM_THREADS honoured"
                                 : "OMP_NUM_THREADS unset -> 1 thread")
           << "; "
           << (dynamicFromEnv ? "OMP_DYNAMIC honoured"
                              : "OMP_DYNAMIC unset -> dynamic off")
           << "; "
           << (scheduleFromEnv ? "OMP_SCHEDULE honoured"
                               : "OMP_SCHEDULE unset -> dynamic,16");
  parallel_detail::record(defaults.str());
#else
  if (parallel_detail::configured())
    return;
  parallel_detail::configured() = true;
  parallel_detail::record(
      "[Parallel] OpenMP disabled at build time: running serial "
      "(configure with -DRATESMC_ENABLE_OPENMP=ON to enable it).");
#endif
}

// True only when a sample loop of `count` samples is worth parallelising.
inline bool useParallelSamples(int count) {
#ifdef _OPENMP
  return count > 16 && omp_get_max_threads() > 1 && !omp_in_parallel();
#else
  (void)count;
  return false;
#endif
}

// Record the team size that actually ran a sample batch. Must be called from
// serial code. Repeated identical values are not logged again; pass 1 for a
// serial batch so the log reflects that the batch ran serially.
inline void logOpenMPTeam(int actual_threads) {
  if (actual_threads < 1)
    actual_threads = 1;
  static unsigned long &last = parallel_detail::lastLoggedThreads();
  const unsigned long threads = static_cast<unsigned long>(actual_threads);
  if (last == threads)
    return;
  last = threads;

  std::ostringstream msg;
  msg << "[Parallel] sample batch ran with " << threads << " thread"
      << (threads == 1 ? " (serial)" : "s");
  parallel_detail::record(msg.str());
}

} // namespace ratesmc

#endif // RATESMC_PARALLEL_H
