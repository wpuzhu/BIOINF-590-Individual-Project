"""Matched official R / Python SVG benchmark with resumable gene-level outputs.

Run from repository root. No package failure is converted into a valid null result.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time
import traceback

import numpy as np
import pandas as pd
from scipy.stats import spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from run_refit_hotspot import matched_scores, official_scores
from run_svg_optimization import simulate, evaluate
from stbench.methods import knn_weights, morans_i, lognorm, bh

ROOT = Path(__file__).resolve().parents[2]
R_ADAPTER = Path(__file__).with_name('official_r_methods.R')


def r_scores(counts, coords, exposure, method, rscript, seed, threads, work):
    work.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(counts.T, index=[f'g{i}' for i in range(counts.shape[1])]).to_csv(work/'counts.csv')
    pd.DataFrame(coords, columns=['x','y']).to_csv(work/'coords.csv', index=False)
    pd.DataFrame({'exposure': exposure}).to_csv(work/'exposure.csv', index=False)
    result = work/'output.csv'
    with (work/'R.log').open('w') as log:
        subprocess.run([rscript, str(R_ADAPTER), str(work), str(result), method,
                        str(seed), str(threads)], stdout=log, stderr=subprocess.STDOUT,
                       check=True, timeout=7200)
    frame = pd.read_csv(result)
    expected = [f'g{i}' for i in range(counts.shape[1])]
    frame = frame.set_index('gene').loc[expected]
    return frame.score.to_numpy(), frame.pvalue.to_numpy()


def run_case(case_id, counts, xy, exposure, labels, info, args):
    dest = args.out/'cases'/case_id
    dest.mkdir(parents=True, exist_ok=True)
    # Hash includes all actual statistical inputs, not just a seed label.
    digest = hashlib.sha256()
    for value in (counts, xy, exposure):
        digest.update(np.ascontiguousarray(value).tobytes())
    meta = dict(info, input_sha256=digest.hexdigest(), n_spots=len(xy), n_genes=counts.shape[1],
                draws=args.draws, bootstrap_seed_offset=args.seed, threads=args.threads)
    manifest = dest/'inputs.json'
    if manifest.exists():
        previous=json.loads(manifest.read_text())
        comparable=lambda d:{k:v for k,v in d.items() if k not in ('threads','thread_history')}
        if comparable(previous)!=comparable(meta):
            raise ValueError(f'Input mismatch for cached case {case_id}')
        for timing in dest.glob('*.json'):
            if timing.name in ('inputs.json','failures.json'):continue
            entry=json.loads(timing.read_text())
            if isinstance(entry,dict) and 'seconds' in entry and 'requested_threads' not in entry:
                entry['requested_threads']=previous['threads']
                timing.write_text(json.dumps(entry,indent=2)+'\n')
        meta['thread_history']=sorted(set(previous.get('thread_history',[previous['threads']])+[args.threads]))
    manifest.write_text(json.dumps(meta, indent=2)+'\n')
    rank, probabilities, runtime, failures = {}, {}, [], []
    methods = args.methods.split(',')
    matched = None
    for method in methods:
        target = dest/(method.replace(' ', '_')+'.csv')
        timing = target.with_suffix('.json')
        if target.exists() and timing.exists():
            df = pd.read_csv(target)
            rank[method], probabilities[method] = df.score.to_numpy(), df.pvalue.to_numpy()
            runtime.append(json.loads(timing.read_text()))
            continue
        started = time.monotonic()
        try:
            if method.startswith(('SPARK-X', 'nnSVG')):
                score, p = r_scores(counts, xy, exposure, method, args.rscript,
                                    args.seed+int(info.get('seed',0)), args.threads,
                                    args.out/'work'/case_id/method.replace(' ', '_'))
            elif method.startswith('Moran '):
                if matched is None:
                    matched = matched_scores(counts, exposure, xy, args.seed+int(info.get('seed',0)), args.draws)
                ranks, ps = matched
                score, p = ranks[method.rsplit(' ',1)[0]], ps[method]
            elif method == 'Official Hotspot':
                parts = [official_scores(counts[:,i:i+200], exposure, xy) for i in range(0,counts.shape[1],200)]
                score, p = (np.concatenate([v[j] for v in parts]) for j in (0,1))
                score = np.nan_to_num(score, neginf=-1e12)
            elif method == 'Log Moran exposure':
                score, p = morans_i(np.log2(1+counts/(exposure/exposure.mean())[:,None]), knn_weights(xy,6))
            elif method == 'Log Moran':
                total = np.maximum(counts.sum(1),1)
                graph = knn_weights(xy,6)
                parts = [morans_i(np.log1p(1e4*counts[:,i:i+200]/total[:,None]),graph) for i in range(0,counts.shape[1],200)]
                score, p = (np.concatenate([v[j] for v in parts]) for j in (0,1))
            else:
                raise ValueError(method)
            if not (np.isfinite(score).all() and np.isfinite(p).all() and ((p>=0)&(p<=1)).all()):
                raise ValueError('Nonfinite or invalid output')
            rank[method], probabilities[method] = score, p
            pd.DataFrame({'gene':np.arange(len(p)), 'label':labels, 'score':score, 'pvalue':p,
                          'qvalue_BH':bh(p)}).to_csv(target,index=False)
            entry = dict(info, method=method, seconds=time.monotonic()-started, requested_threads=args.threads,
                         timing_scope='adapter wall time including I/O; Moran variants share one fit/draw loop')
            timing.write_text(json.dumps(entry,indent=2)+'\n')
            runtime.append(entry)
            print(case_id, method, round(entry['seconds'],2), flush=True)
        except Exception:
            error = traceback.format_exc()
            failures.append(dict(info, method=method, error=error))
            (dest/(method.replace(' ','_')+'.error.txt')).write_text(error)
            print('FAILED', case_id, method, error.splitlines()[-1], flush=True)
    if labels is not None:
        a,b = evaluate(labels,rank,probabilities,info)
        for row in b:
            selected = bh(probabilities[row['method']]) <= .1
            for pattern in ('gradient','layer','focal','small_focal'):
                mask = labels == pattern
                row['recall_'+pattern] = float(selected[mask].mean()) if mask.any() else np.nan
        pd.DataFrame(a).to_csv(dest/'ranking.csv',index=False)
        pd.DataFrame(b).to_csv(dest/'calibration.csv',index=False)
    (dest/'failures.json').write_text(json.dumps(failures,indent=2)+'\n')
    return rank, probabilities


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--out',type=Path,required=True)
    ap.add_argument('--rscript',required=True)
    ap.add_argument('--methods',default='SPARK-X,SPARK-X covariate,nnSVG,Official Hotspot,Moran 1 strata fixed,Moran 1 strata refit,Moran 2 strata fixed,Moran 2 strata refit,Log Moran')
    ap.add_argument('--threads',type=int,default=2)
    ap.add_argument('--seed',type=int,default=70000)
    ap.add_argument('--seeds',type=int,default=4)
    ap.add_argument('--seed-start',type=int,default=12000)
    ap.add_argument('--draws',type=int,default=999)
    ap.add_argument('--n-spots',type=int,nargs='+',default=[100,400])
    ap.add_argument('--real',action='store_true')
    ap.add_argument('--real-genes',type=int,default=1000)
    ap.add_argument('--real-spots',type=int,default=0)
    ap.add_argument('--include-markers',action='store_true')
    ap.add_argument('--samples',nargs='+')
    args=ap.parse_args()
    args.out=args.out.resolve();args.out.mkdir(parents=True,exist_ok=True)
    if args.real:
        run_real(args)
    else:
        for seed in range(args.seed_start,args.seed_start+args.seeds):
            for n in args.n_spots:
                for depth in (1.,.25):
                    for stress in (False,True):
                        for all_null in (False,True):
                            xy, counts, exposure, labels=simulate(seed,depth,stress,all_null)
                            if n<len(xy):
                                idx=np.random.default_rng(seed+80000).choice(len(xy),n,replace=False)
                                xy,counts,exposure=xy[idx],counts[idx],exposure[idx]
                            info=dict(seed=seed,n_requested=n,depth=depth,stress=stress,all_null=all_null)
                            case=f's{seed}_n{n}_d{depth}_stress{int(stress)}_null{int(all_null)}'
                            run_case(case,counts,xy,exposure,labels,info,args)
    aggregate(args.out)


def run_real(args):
    import anndata as ad
    from stbench.real.io import get_counts
    from scipy import sparse
    samples=['151507','151508','151669','151670','151673','151674']
    eligible = None
    for sample in samples:
        a=ad.read_h5ad(ROOT/'data_cache'/f'DLPFC_{sample}.h5ad')
        x,genes,source=get_counts(a)
        genes=np.asarray(genes).astype(str)
        keep=np.asarray((x>0).sum(0)).ravel()/x.shape[0]>=.05
        current=set(genes[keep]); eligible=current if eligible is None else eligible & current
        del a,x
        import gc;gc.collect()
    # Fixed panel selection uses a deterministic name hash, never SVG scores or markers.
    panel=sorted(eligible,key=lambda g:hashlib.sha256(g.encode()).hexdigest())[:args.real_genes]
    if args.include_markers:
        reference=json.loads((ROOT/'spatial_benchmark/configs/dlpfc_marker_reference_expanded.json').read_text())['expanded_external_exploratory']['genes']
        markers=sorted(set(reference)&eligible)
        panel=markers+[g for g in panel if g not in markers][:args.real_genes-len(markers)]
    panel_file=args.out/'gene_panel.json'
    if panel_file.exists(): assert json.loads(panel_file.read_text())==panel
    else: panel_file.write_text(json.dumps(panel,indent=2)+'\n')
    for sample in (args.samples or samples):
        a=ad.read_h5ad(ROOT/'data_cache'/f'DLPFC_{sample}.h5ad')
        x,genes,source=get_counts(a);genes=np.asarray(genes).astype(str)
        exposure=np.asarray(x.sum(1)).ravel().astype(float)
        idx=pd.Index(genes).get_indexer(panel)
        counts=x[:,idx];counts=counts.toarray() if sparse.issparse(counts) else np.asarray(counts)
        assert np.all(counts==np.floor(counts))
        keep=exposure>0
        xy=np.asarray(a.obsm['spatial'])[keep].astype(float)
        xy=(xy-xy.min(0))/np.ptp(xy,axis=0).max()
        if args.real_spots and args.real_spots < keep.sum():
            chosen=np.random.default_rng(590+int(sample)).choice(np.flatnonzero(keep),args.real_spots,replace=False)
            keep=np.zeros(len(exposure),bool);keep[chosen]=True
            xy=np.asarray(a.obsm['spatial'])[keep].astype(float)
            xy=(xy-xy.min(0))/np.ptp(xy,axis=0).max()
        info=dict(sample=sample,source=source,all_null=False,panel='predefined markers plus name-hash background' if args.include_markers else 'shared hash-selected; not marker enriched')
        # All-null labels here would wrongly imply real negative controls; skip truth metrics.
        selected_counts=counts[keep]
        del a,x,counts
        gc.collect()
        run_case('dlpfc_'+sample,selected_counts,xy,exposure[keep],None,info,args)
        del selected_counts
        gc.collect()


def aggregate(out):
    for kind in ['ranking','calibration']:
        frames=[]
        for p in (out/'cases').glob(f'*/{kind}.csv'):
            try:frames.append(pd.read_csv(p))
            except pd.errors.EmptyDataError:pass
        if frames:pd.concat(frames,ignore_index=True).to_csv(out/(kind+'.csv'),index=False)

if __name__=='__main__':main()
