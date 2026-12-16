"""Fetch only missing or invalid public inputs. Validate before installing."""
import csv
import hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from subprocess import run

def download(item):
    path, digest = item
    path = Path(path)
    if path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == digest:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    name = path.name
    if name.startswith('GSE'):
        url = f'https://ftp.ncbi.nlm.nih.gov/geo/series/{name[:6]}nnn/{name[:9]}/suppl/{name}'
    elif name.endswith('.gmt'):
        url = f'https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/{name}'
    elif name.startswith('gencode'):
        url = f'https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_44/{name}'
    elif name.startswith('42255_'):
        url = f'https://media.springernature.com/full/springer-static/esm/art%3A10.1038%2Fs42255-026-01556-2/MediaObjects/{name}'
    elif name == 'cyto.gz':
        url = 'https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz'
    else:
        raise ValueError(name)
    print('Fetching', name, flush=True)
    payload = run(['curl','-fsSL','--retry','3','--max-time','180',url],capture_output=True,check=True).stdout
    if hashlib.sha256(payload).hexdigest() != digest:
        raise ValueError(f'Unexpected SHA-256 for {name}. Check the accession and source version.')
    path.write_bytes(payload)

with open('pipe/inputs_manifest.tsv') as manifest:
    items = [(Path('pipe/inputs') / x['path'], x['sha256']) for x in csv.DictReader(manifest, delimiter='\t') if x['availability'].startswith('download')]
for line in Path('geo.sha256').read_text().splitlines():
    digest, path = line.split()
    items.append((path,digest))
with ThreadPoolExecutor(max_workers=4) as workers:
    list(workers.map(download,items))
print('Verified',len(items),'external inputs.')
