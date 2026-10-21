#!/usr/bin/env bash
# Rebuild the report twice under different PYTHONHASHSEEDs and require the two
# to be byte-identical.
#
# Why the seed matters: set and frozenset iteration order depends on string
# hashing, which Python randomises per process unless PYTHONHASHSEED is fixed.
# Any ordering derived from a set - even one passed through sorted(), if the
# sort key has ties - silently changes between runs. That bit this report once
# (the platform-sensitivity table), so it is now a gate rather than a habit.
#
# Usage:  bash mars_fcrl2_check_determinism.sh
# Exit 0 = deterministic. Takes ~6 min: two full analysis passes.
set -uo pipefail
cd "$(dirname "$0")"
PY=/home/projects/amit/annaku/miniconda3/envs/cell2cell_env/bin/python
FILES=(mars_fcrl2_results.json mars_fcrl2_deconfound_results.json
       mars_fcrl2_target_report.html)
TMP=$(mktemp -d)
trap 'rm -rf "$TMP"' EXIT

build () {                       # $1 = PYTHONHASHSEED
  rm -f mars_fcrl2_cache.npz
  PYTHONHASHSEED="$1" $PY mars_fcrl2_common.py            >/dev/null 2>&1 || return 1
  PYTHONHASHSEED="$1" $PY mars_fcrl2_analysis.py          >/dev/null 2>&1 || return 1
  PYTHONHASHSEED="$1" $PY mars_fcrl2_deconfound_analysis.py >/dev/null 2>&1 || return 1
  PYTHONHASHSEED="$1" $PY mars_fcrl2_make_report.py       >/dev/null 2>&1 || return 1
}

for seed in 1 12345; do
  echo "building with PYTHONHASHSEED=$seed ..."
  build "$seed" || { echo "BUILD FAILED at seed $seed"; exit 1; }
  for f in "${FILES[@]}"; do
    md5sum "$f" | awk '{print $1}' > "$TMP/$f.$seed"
  done
done

rc=0
for f in "${FILES[@]}"; do
  a=$(cat "$TMP/$f.1"); b=$(cat "$TMP/$f.12345")
  if [ "$a" = "$b" ]; then
    echo "  OK        $f  $a"
  else
    echo "  MISMATCH  $f  $a vs $b"
    rc=1
  fi
done

[ $rc -eq 0 ] && echo "Deterministic: identical under both hash seeds." \
              || echo "NOT deterministic - an ordering depends on set iteration."
exit $rc
