#!/usr/bin/env bash
# Two full builds under different PYTHONHASHSEEDs; requires byte-identical
# output. This is a gate, not a habit: in the malignant report an ordering
# derived from a set intersection made the page differ between runs on
# identical inputs. Any ordering derived from a set needs a total sort key.
set -euo pipefail
cd "$(dirname "$0")"
PY=/home/projects/amit/annaku/miniconda3/envs/cell2cell_env/bin/python

run() {
  echo "--- build with PYTHONHASHSEED=$1"
  rm -f mars_fcrl2_pops_cache.npz
  PYTHONHASHSEED="$1" $PY mars_fcrl2_pops_common.py      > /dev/null
  PYTHONHASHSEED="$1" $PY mars_fcrl2_pops_analysis.py    > /dev/null
  PYTHONHASHSEED="$1" $PY mars_fcrl2_pops_make_report.py > /dev/null
  md5sum mars_fcrl2_pops_results.json mars_fcrl2_pops_report.html
}

A=$(run 0)
B=$(run 12345)

echo
echo "$A"
echo "$B"
if [ "$(echo "$A" | awk '{print $1}')" == "$(echo "$B" | awk '{print $1}')" ]; then
  echo "DETERMINISTIC — both builds byte-identical"
else
  echo "NON-DETERMINISTIC — outputs differ between hash seeds"; exit 1
fi
