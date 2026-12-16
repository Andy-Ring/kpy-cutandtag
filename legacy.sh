set -e
export OPENBLAS_NUM_THREADS=1
mkdir -p sets
for f in pipe/inputs/work/files/*.gmt; do n=$(basename "$f" .gmt); if [[ $n == h.* ]];then n=$n.gmt;fi;ln -sf "$PWD/$f" "sets/$n.txt"; done
python legacy.py >audit/logs/ker.log 2>&1
python legacy.py null >audit/logs/perm.log 2>&1
for i in 3 4; do ln -sfn "$PWD"/src/tables/legacy/V6_5*/Figure_$i audit/legacy/Figure_$i;done
python src/v6_code/V6_7*/analysis.py --tables audit/legacy --rna geo --genesets sets --out audit/legacy >audit/logs/strata.log 2>&1
python src/v6_code/V6_9_diag*/diagnostics.py --tables audit/legacy/Figure_1 --rna geo --out audit/legacy >audit/logs/diag.log 2>&1
wait
