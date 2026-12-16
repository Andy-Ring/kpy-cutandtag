"""Verify local study files or import them from an unpacked study directory."""
import hashlib
import sys
from pathlib import Path
from shutil import copyfile

root = Path(__file__).resolve().parent
source = Path(sys.argv[1]).resolve() if len(sys.argv) == 2 else root
if len(sys.argv) > 2:
    sys.exit("Usage: python prepare.py [unpacked-study-directory]")
files = []
errors = []
for line in (root / 'study.sha256').read_text().splitlines():
    digest, name = line.split('  ', 1)
    if Path(name).is_absolute() or '..' in Path(name).parts:
        sys.exit('Unsafe study path')
    src, dest = source / name, root / name
    if not src.is_file() or hashlib.sha256(src.read_bytes()).hexdigest() != digest:
        errors.append(name)
    elif src != dest:
        files.append((src, dest))
if errors:
    sys.exit(f'{len(errors)} missing or changed study files, starting with {errors[0]}. '
             'See README.md and run python prepare.py /path/to/unpacked-study.')
for src, dest in files:
    dest.parent.mkdir(parents=True, exist_ok=True)
    copyfile(src, dest)
print('Study file checksums verified.')
