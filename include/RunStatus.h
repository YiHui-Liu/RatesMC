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

#ifndef RATESMC_RUN_STATUS_H
#define RATESMC_RUN_STATUS_H

#include <cstdio>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>

namespace ratesmc {

// Lifecycle of a RatesMC run, as recorded in the status file:
//
//   (no file / previous run) --publishRunning--> RUNNING
//   RUNNING --publishSuccess--> SUCCESS   (only after all writers closed)
//   RUNNING --publishFailed---> FAILED    (top-level error handler)
//
// RUNNING is published before any output file is opened or truncated, so a
// run that dies without unwinding (SIGKILL, legacy abort/exit) is left
// RUNNING.  The analysis gate requires the exact token SUCCESS, therefore
// partial or crashed runs can never be consumed as successful results.
//
// The status file holds exactly one line with one of the tokens above.  It
// is published with a same-directory temporary file plus rename(), which is
// atomic within a filesystem.  One RatesMC process per working directory is
// the supported usage, so no PID/locking protocol is used.
class RunStatus {
public:
  explicit RunStatus(std::string path = "RatesMC.status")
      : path_(std::move(path)), state_(State::Unpublished) {}

  RunStatus(const RunStatus &) = delete;
  RunStatus &operator=(const RunStatus &) = delete;

  const std::string &path() const { return path_; }

  bool isRunning() const { return state_ == State::Running; }
  bool isSuccess() const { return state_ == State::Success; }
  bool isFailed() const { return state_ == State::Failed; }

  // Publish RUNNING.  Must be called before the first result stream is
  // opened or truncated.  Throws std::runtime_error if the status file
  // cannot be written, or if the transition is illegal.
  void publishRunning() {
    guard(State::Unpublished, "RUNNING");
    if (!publish("RUNNING"))
      throw std::runtime_error("could not publish RUNNING to " + path_);
    state_ = State::Running;
  }

  // Publish SUCCESS.  Legal only from RUNNING, i.e. after the run really
  // started and after every output writer was closed successfully.  Returns
  // false (never throws) on I/O failure or an illegal transition.
  bool publishSuccess() noexcept {
    if (state_ != State::Running) {
      std::cerr << "RunStatus: refusing to publish SUCCESS from state "
                << name(state_) << std::endl;
      return false;
    }
    if (!publish("SUCCESS")) {
      std::cerr << "RunStatus: could not publish SUCCESS to " << path_
                << std::endl;
      return false;
    }
    state_ = State::Success;
    return true;
  }

  // Publish FAILED from the top-level error handler.  Never throws and never
  // downgrades an already published SUCCESS.
  void publishFailed() noexcept {
    if (state_ == State::Success || state_ == State::Failed)
      return;
    if (publish("FAILED"))
      state_ = State::Failed;
  }

private:
  enum class State { Unpublished, Running, Success, Failed };

  static const char *name(State state) {
    switch (state) {
    case State::Unpublished:
      return "UNPUBLISHED";
    case State::Running:
      return "RUNNING";
    case State::Success:
      return "SUCCESS";
    case State::Failed:
      return "FAILED";
    }
    return "UNKNOWN";
  }

  void guard(State expected, const char *next) const {
    if (state_ != expected)
      throw std::runtime_error(std::string("invalid status transition: ") +
                               name(state_) + " -> " + next);
  }

  // Write `token` to a temporary file in the same directory, flush and close
  // it, then atomically replace the status file.  Returns false on any I/O
  // failure; the previous status file is left untouched in that case.
  bool publish(const char *token) noexcept {
    // This runs on the error path too, so no failure here may escape as an
    // exception.  In particular the temporary path construction allocates.
    try {
      const std::string tmp = path_ + ".tmp";
      {
        std::ofstream out(tmp.c_str(), std::ios::out | std::ios::trunc);
        if (!out)
          return false;
        out << token << '\n';
        out.flush();
        if (!out) {
          out.close();
          std::remove(tmp.c_str());
          return false;
        }
        out.close();
        if (!out) {
          std::remove(tmp.c_str());
          return false;
        }
      }
      if (std::rename(tmp.c_str(), path_.c_str()) != 0) {
        std::remove(tmp.c_str());
        return false;
      }
      return true;
    } catch (...) {
      return false;
    }
  }

  std::string path_;
  State state_;
};

} // namespace ratesmc

#endif // RATESMC_RUN_STATUS_H
