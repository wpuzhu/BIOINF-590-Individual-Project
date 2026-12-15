"""Recover the six exact previously audited public DLPFC count matrices."""
from pathlib import Path
import hashlib,json,urllib.request
ROOT=Path(__file__).resolve().parents[2]
manifest=json.loads((ROOT/'spatial_benchmark/results/refit_donor_audit/manifest.json').read_text())
cache=ROOT/'data_cache';cache.mkdir(exist_ok=True)
for sample,item in manifest['section_inputs'].items():
    path=cache/f'DLPFC_{sample}.h5ad'
    def digest(p):
        h=hashlib.sha256()
        with p.open('rb') as f:
            for chunk in iter(lambda:f.read(1<<20),b''):h.update(chunk)
        return h.hexdigest()
    if path.exists():
        if digest(path)!=item['sha256']:raise ValueError(f'Existing file checksum mismatch: {sample}')
    else:
        temporary=path.with_suffix('.part')
        urllib.request.urlretrieve(item['url'],temporary)
        if digest(temporary)!=item['sha256']:raise ValueError(f'Download checksum mismatch: {sample}')
        temporary.replace(path)
    print(sample,'verified',flush=True)
