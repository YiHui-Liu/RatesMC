#!/bin/bash
# A script to batch run RatesMC and main analysis R scripts

set -u

## Ask user to make sure TMatch is in place
read -p "Are you using the correct TMatch.HF file? Press [Enter] to continue "

## Run RatesMC in the foreground: analysis only consumes completed runs.
./RatesMC
ratesmc_status=$?

## Gate: both a zero exit code and the explicit SUCCESS marker are required.
## Checking the exit code alone is not enough: a stale RatesMC.status must
## never be mistaken for the result of this run.
if [ "$ratesmc_status" -ne 0 ]; then
  echo "ERROR: RatesMC exited with status ${ratesmc_status}; analysis skipped." >&2
  exit "$ratesmc_status"
fi

statusfile="RatesMC.status"
if [ ! -f "$statusfile" ]; then
  echo "ERROR: ${statusfile} is missing; analysis skipped." >&2
  exit 1
fi

runstate=$(head -n 1 "$statusfile" | tr -d '[:space:]')
if [ "$runstate" != "SUCCESS" ]; then
  echo "ERROR: ${statusfile} is '${runstate}', not SUCCESS; analysis skipped." >&2
  exit 1
fi

## Do the HF matching
set -e
Rscript TMatch.R

## Make the LaTeX tables
Rscript makeLaTeX.R

## Contribution plot
Rscript PlotContribution.R

## Uncertainties
Rscript PlotUncertainties.R

## Rate histograms
Rscript PlotPanel6.R
Rscript PlotPanelall.R

## Astrophysical S-Factor
Rscript PlotSFactor.R
