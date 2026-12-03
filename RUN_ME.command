#!/bin/bash
set -e
cd "$(dirname "$0")"
if ! command -v Rscript >/dev/null 2>&1; then
  echo "Rscript was not found. Install R and required packages, then run again."
  exit 1
fi
Rscript -e 'source("run_all.R")' 2>&1 | tee reproducibility_run.log
