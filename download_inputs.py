"""Fetch exact public NASA inputs recorded in the manifests, verifying each checksum."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import hashlib, urllib.request, pandas as pd
P=Path(__file__).resolve().parent; D=P/'data'; D.mkdir(exist_ok=True)
entries=pd.concat([pd.read_csv(P/'results/manifest.csv'),pd.read_csv(P/'results/rrrm2_manifest.csv')]).drop_duplicates('file')
def fetch(r):
 p=D/r['file'];expected=r['sha256']
 def valid(path):return path.is_file() and path.stat().st_size==int(r['bytes']) and hashlib.sha256(path.read_bytes()).hexdigest()==expected
 if not valid(p):
  tmp=p.with_suffix(p.suffix+'.part')
  with urllib.request.urlopen(r['download_url'],timeout=120) as response,tmp.open('wb') as out:
   while chunk:=response.read(1024*1024):out.write(chunk)
  if not valid(tmp):tmp.unlink();raise ValueError(f'Input differs from frozen manifest: {p.name}')
  tmp.replace(p)
 print('verified',p.name)
with ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(fetch,entries.to_dict('records')))
