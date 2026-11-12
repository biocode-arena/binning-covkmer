#!/usr/bin/env bash
set -euo pipefail

# CovKmer is self-contained Python/NumPy/SciPy source; there is no binary
# artifact to fetch or prebuild.  The evaluator may invoke this script before
# running the entry point.
exit 0
