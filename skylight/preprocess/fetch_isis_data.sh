#!/usr/bin/env bash
# Download the ISIS data this pipeline needs into $ISISDATA. Safe to run again:
# files that are already there are not downloaded twice.
#
#   fetch_isis_data.sh full   all of "base" (26.4 GiB) + "lro" without SPICE kernels (5.0 GiB)   [default]
#   fetch_isis_data.sh lean   lunar shape model + base kernels + NAC calibration files (8.8 GiB)  [never tried]
#   fetch_isis_data.sh size   print the sizes of the two full sets; download nothing
#
# Sizes were measured on 2026-12-21. The full LRO area with kernels is 796 GiB:
# never download "lro" without --no-kernels.
#
# Needs the ISIS conda environment to be active (downloadIsisData, rclone, $ISISROOT).
# Exit codes: 0 ok, 2 bad argument, 3 a tool or variable is missing, 4 a download failed.
set -uo pipefail

MODE="${1:-full}"
log() { echo "[isis-data $(date -u +%H:%M:%SZ)] $*"; }

if [ -z "${ISISDATA:-}" ]; then echo "ISISDATA is not set" >&2; exit 3; fi
if [ -z "${ISISROOT:-}" ]; then echo "ISISROOT is not set (activate the ISIS environment first)" >&2; exit 3; fi
for tool in downloadIsisData rclone; do
  command -v "$tool" >/dev/null 2>&1 || { echo "$tool is not on PATH (activate the ISIS environment first)" >&2; exit 3; }
done
mkdir -p "$ISISDATA" || exit 3
START=$(date +%s)

case "$MODE" in
  size)
    downloadIsisData base "$ISISDATA" -c size || exit 4
    downloadIsisData lro "$ISISDATA" --no-kernels -c size || exit 4
    exit 0
    ;;
  full)
    log "base -> $ISISDATA/base (26.4 GiB)"
    downloadIsisData base "$ISISDATA" || { echo "download of base failed" >&2; exit 4; }
    log "lro without kernels -> $ISISDATA/lro (5.0 GiB)"
    downloadIsisData lro "$ISISDATA" --no-kernels || { echo "download of lro failed" >&2; exit 4; }
    ;;
  lean)
    # ISIS ships the rclone settings that downloadIsisData itself uses.
    CONF=""
    for c in "$ISISROOT/etc/isis/rclone.conf" "$ISISROOT/config/rclone.conf"; do
      [ -f "$c" ] && CONF="$c" && break
    done
    if [ -z "$CONF" ]; then echo "ISIS rclone.conf not found under $ISISROOT" >&2; exit 3; fi
    # RCLONE_FLAGS lets a caller add rclone options, e.g. RCLONE_FLAGS="--dry-run" to list without downloading.
    # shellcheck disable=SC2206
    RC=(rclone copy --config "$CONF" --transfers 10 --checkers 10 ${RCLONE_FLAGS:-})
    log "base kernels -> $ISISDATA/base/kernels (6.5 GiB)"
    "${RC[@]}" base:kernels "$ISISDATA/base/kernels" || { echo "download of base kernels failed" >&2; exit 4; }
    log "lunar shape model -> $ISISDATA/base (2.2 GiB)"
    "${RC[@]}" base: "$ISISDATA/base" \
        --include "/spiceqldb.hdf" --include "/dems/kernels.*.db" \
        --include "/dems/ldem_128ppd_Mar2011_clon180_radius_pad.cub" \
        || { echo "download of the lunar shape model failed" >&2; exit 4; }
    log "NAC calibration files -> $ISISDATA/lro/calibration (0.12 GiB)"
    "${RC[@]}" lro:calibration "$ISISDATA/lro/calibration" --include "/NAC*" --include "/nac_darks/**" \
        || { echo "download of NAC calibration files failed" >&2; exit 4; }
    "${RC[@]}" lro:translations "$ISISDATA/lro/translations" || { echo "download of lro translations failed" >&2; exit 4; }
    ;;
  *)
    echo "usage: fetch_isis_data.sh [full|lean|size]" >&2
    exit 2
    ;;
esac

log "done in $(( $(date +%s) - START )) s"
du -sh "$ISISDATA"/* 2>/dev/null | sed 's/^/[isis-data]   /'
exit 0
