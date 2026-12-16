set -e
export OPENBLAS_NUM_THREADS=1
sed 's/from statsmodels.stats.multitest import multipletests/from scipy.stats import false_discovery_control\ndef multipletests(p,method):return None,false_discovery_control(p)/' src/v6_code/V6_9_diag*/unified_down* > downstream.py
M=audit/legacy/unified_spatial_matrix.csv
sleep 1
python -u downstream.py --matrix "$M" --primary geo --genesets sets --out audit/legacy >audit/logs/enzymes.log 2>&1
(echo 'import numpy as np,pandas as pd,types
from pathlib import Path
from scipy.stats import rankdata
a=types.SimpleNamespace(out=Path("audit/legacy"),attributes=next(Path("pipe/inputs/work").glob("*/gene_annotations.csv")))
z=pd.read_csv(a.out/"unified_spatial_matrix.csv");rep=pd.read_csv(next(Path("pipe/inputs/work").glob("*/gene_sequence_ATAC.csv")))'
tail -n +19 src/v6_code/V6_9_seq*/atac_sequence_models.py) > sequence.py
python sequence.py >audit/logs/seq.log 2>&1
wait
