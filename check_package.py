"""Verify archive integrity and expected publication figures; refresh only after approved changes."""
from pathlib import Path
import argparse, csv, hashlib
ROOT=Path(__file__).resolve().parents[1]
MANIFEST=ROOT/'SHA256SUMS.txt'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
parser=argparse.ArgumentParser(); parser.add_argument('--refresh',action='store_true'); args=parser.parse_args()
if args.refresh:
    files=sorted(p for p in ROOT.rglob('*') if p.is_file() and p!=MANIFEST and '__pycache__' not in p.parts)
    MANIFEST.write_text(''.join(f'{sha(p)}  {p.relative_to(ROOT).as_posix()}\n' for p in files),encoding='utf-8')
lines=MANIFEST.read_text(encoding='utf-8').splitlines(); bad=[]
for line in lines:
    h,name=line.split('  ',1); p=ROOT/name
    if not p.is_file() or sha(p)!=h: bad.append(name)
print(f'Shipped files matching manifest: {len(lines)-len(bad)}/{len(lines)}')
for name in bad: print('MISSING OR CHANGED:',name)
with (ROOT/'Figures/figure_register.csv').open(newline='',encoding='utf-8') as f:
    expected=[ROOT/'Figures'/r[k] for r in csv.DictReader(f) for k in ('publication_pdf','publication_png','publication_tiff')]
missing=[p for p in expected if not p.is_file() or p.stat().st_size==0]
print(f'Publication figure exports present: {len(expected)-len(missing)}/{len(expected)}')
for p in missing: print('PENDING FIGURE:',p.relative_to(ROOT).as_posix())
if bad: raise SystemExit(1)
