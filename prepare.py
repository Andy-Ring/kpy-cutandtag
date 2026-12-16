"""Restore study tables and reconstruct the remaining inputs from public sources."""
import gzip
import hashlib
import lzma
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile
import pandas as pd

def restore():
    archive = Path('data')
    index = {}
    for line in Path('data.index').read_text().splitlines():
        key, source, name = line.split('  ')
        index[key] = (source, name)
    with ZipFile(archive/'summary_tables.zip') as small, tempfile.TemporaryDirectory() as tmp:
        subprocess.run([sys.executable, 'src/v6_code/V6_8_selected_loci/extract_wet.py',
                        '--source', 'geo', '--out', tmp], check=True)
        counts = pd.read_csv('geo/GSE315216_TSS_reads_2000_BT_anno_short.csv.gz', low_memory=False)
        counts = counts.drop_duplicates().dropna(subset=['SYMBOL'])
        counts['GeneID'] = counts.SYMBOL+'|'+counts.seqnames+':'+counts.start.astype(str)+'-'+counts.end.astype(str)
        if len(counts) != 24089:
            raise ValueError('Unexpected number of promoter records')
        for line in Path('study.sha256').read_text().splitlines():
            key, name = line.split('  ')
            path = Path(name)
            if path.is_absolute() or '..' in path.parts or path.parts[0] not in ('pipe','src'):
                raise ValueError(name)
            if path.name == 'deposited_promoter_counts.csv.gz':
                data = gzip.compress(counts.to_csv(index=False).encode(), mtime=0)
            elif path.name in ('pyruvate.csv','figure4_fold_changes.csv'):
                data = (Path(tmp)/path.name).read_bytes()
            else:
                source, filename = index[key]
                data = (small.read(key+'/'+filename) if source.endswith('.zip')
                        else lzma.decompress((archive/source).read_bytes()))
            if hashlib.sha256(data).hexdigest() != key:
                raise ValueError('Study input digest mismatch for '+name)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(data)
    print('Verified and restored all study files.')

if __name__ == '__main__':
    restore()
