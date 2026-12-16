set -e
python src/v6_code/V6_8*/extract_wet.py --source geo --out audit/legacy || exit 1
OPENBLAS_NUM_THREADS=1 python src/v6_code/V6_8*/map_loci.py --tables audit/legacy --rna geo --out audit/legacy >audit/logs/loci.log
