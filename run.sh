#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 MPLBACKEND=Agg
export KPY_PIPELINE=$PWD/pipe KPY_INPUTS=$PWD/pipe/inputs KPY_HEADERS=$PWD/src/tables/raw_read_qc_read_headers.csv
mkdir -p audit/{logs,tables,legacy} geo pipe/outputs
export PYTHONPATH="$PWD${PYTHONPATH:+:$PYTHONPATH}"
if [[ "${1:-check}" != offline ]]; then python download.py; fi
sha256sum -c geo.sha256
python prepare.py
case "${1:-check}" in
 check) python independent.py; exit ;;
 figures) python plots.py; python s12.py; exit ;;
 full) ;;
 offline) ;;
 *) echo 'Usage: bash run.sh [check|figures|full|offline]'; exit 2 ;;
esac
(cd pipe/inputs;awk -F '\t' 'NR>1{print $4"  "$1}' ../inputs_manifest.tsv | sha256sum -c -)
sha256sum -c geo.sha256
cp -r src/v8_scripts audit/
for f in pipe/scripts/s[0-9][0-9]_*.py; do
 echo "Running $f"
 python -u "$f" >"audit/logs/$(basename "$f").log" 2>&1
done
python pipe/scripts/verify.py released_tables
python audit/v8_scripts/s13*.py
for f in fixed_baseline_comparison replay_s18 make_v87_fig3;do python src/scripts/$f.py --outdir audit/tables; done
bash legacy.sh
bash downstream.sh
bash wet.sh
for f in more pathway independent secondary extra_checks compare plots s12;do python "$f.py";done
