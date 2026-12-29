#!/usr/bin/env bash
# Entry point for a Linux x86-64 container. Runs unattended:
#   1. makes sure the ISIS environment exists (creates it from environment.yml if not)
#   2. activates it and sets ISISROOT / ISISDATA
#   3. fetches the ISIS data (unless ISIS_DATA_MODE=skip)
#   4. runs nac_preprocess.py with the arguments given to this script
#
# It works in the image built from the Dockerfile (step 1 is then already done)
# and also in a plain Miniforge image with this folder copied in.
#
# Settings (environment variables):
#   ISIS_ENV        where the conda environment lives            (default /opt/isis)
#   ISISDATA        where ISIS data is kept                      (default /data/isisdata)
#   ISIS_DATA_MODE  full | lean | skip, see fetch_isis_data.sh   (default full)
#   NAC_WORKDIR, NAC_OUTDIR, NAC_EDR_DIR, NAC_LIST ...           see nac_preprocess.py --help
#
# Exit codes: those of nac_preprocess.py; 3 also means the environment or the data could not be set up.
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ISIS_ENV="${ISIS_ENV:-/opt/isis}"
WANT_ISISDATA="${ISISDATA:-/data/isisdata}"
ISIS_DATA_MODE="${ISIS_DATA_MODE:-full}"
log() { echo "[run $(date -u +%H:%M:%SZ)] $*"; }

if ! command -v conda >/dev/null 2>&1; then
  echo "conda is not on PATH: use the image built from the Dockerfile, or a Miniforge image" >&2
  exit 3
fi

if [ ! -x "$ISIS_ENV/bin/lronac2isis" ]; then
  log "creating the ISIS environment in $ISIS_ENV (several minutes)"
  T0=$(date +%s)
  CONDA_CHANNEL_PRIORITY=flexible conda env create -q -p "$ISIS_ENV" -f "$HERE/environment.yml" \
    || { echo "could not create the ISIS environment" >&2; exit 3; }
  log "environment created in $(( $(date +%s) - T0 )) s"
fi

# conda's activation scripts read variables that may be unset
set +u
# shellcheck disable=SC1091
source "$(conda info --base)/etc/profile.d/conda.sh" || { echo "cannot load conda" >&2; exit 3; }
conda activate "$ISIS_ENV" || { echo "cannot activate $ISIS_ENV" >&2; exit 3; }
set -u
export ISISROOT="$ISIS_ENV"
export ISISDATA="$WANT_ISISDATA"
log "ISISROOT=$ISISROOT  ISISDATA=$ISISDATA  data mode=$ISIS_DATA_MODE"

case "$ISIS_DATA_MODE" in
  skip) ;;
  full|lean)
    "$HERE/fetch_isis_data.sh" "$ISIS_DATA_MODE" || { echo "ISIS data could not be fetched" >&2; exit 3; }
    ;;
  *) echo "ISIS_DATA_MODE must be full, lean or skip" >&2; exit 3 ;;
esac

exec python "$HERE/nac_preprocess.py" "$@"
