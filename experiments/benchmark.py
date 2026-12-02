"""Time complete traceback in isolated, warmed processes and sample their RSS."""
from __future__ import annotations
import argparse
import csv
import gc
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import random
import resource
import statistics
import subprocess
import sys
import time

ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from datasets import fasta_sequence
from study_scoring import scoring as study_scoring, oracle, MATCH, MISMATCH, GAP, SCORING_METADATA
from datetime import datetime
from zoneinfo import ZoneInfo


def inputs(length,dataset):
    if dataset=='genbank':
        a=fasta_sequence('NC_001416.1.fasta'); b=fasta_sequence('NC_001604.1.fasta')
        return (a,b) if length==0 else (a[:length],b[:length])
    rng=random.Random(466+length)
    a=''.join(rng.choices('ACGT',k=length)); b=''.join(rng.choices('ACGT',k=length))
    start=length//3; size=length//4
    b=b[:start]+a[start:start+size]+b[start+size:]
    return a,b


def worker(method,length,dataset,repeats):
    import psutil
    import parasail
    from Bio.Align import PairwiseAligner
    from linear_alignment import align,align_full,align_score,Scoring,score_alignment
    scoring=study_scoring()
    bio=oracle()
    pmatrix=parasail.matrix_create(scoring.alphabet,MATCH,MISMATCH)
    def invoke(a,b):
        if method=='linear':
            r=align(a,b,scoring); return r.score,r.aligned_a,r.aligned_b
        if method=='full':
            r=align_full(a,b,scoring); return r.score,r.aligned_a,r.aligned_b
        if method=='biopython':
            r=bio.align(a,b)[0]; return int(r.score),str(r[0]),str(r[1])
        if method=='parasail':
            r=parasail.sw_trace_scan_32(a,b,-GAP,-GAP,pmatrix)
            if r.saturated: raise RuntimeError('Parasail saturation')
            return int(r.score),r.traceback.query,r.traceback.ref
        if method=='linear_score': return align_score(a,b,scoring),None,None
        if method=='biopython_score': return int(bio.score(a,b)),None,None
        raise ValueError(method)
    # Compile and execute the same complete API before measuring.
    for _ in range(2): invoke('ACGTACGTACGT','ACGTTCGTACGT')
    a,b=inputs(length,dataset)
    gc.collect()
    before=psutil.Process().memory_info().rss
    peak_before=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps({'ready':True,'baseline_rss_bytes':before,'highwater_before_bytes':peak_before if sys.platform=='darwin' else peak_before*1024}),flush=True)
    input()  # Parent starts observing only after imports, input creation, and JIT.
    timings=[]; scores=[]
    for _ in range(repeats):
        start=time.perf_counter(); result=invoke(a,b); timings.append(time.perf_counter()-start)
        scores.append(result[0])
        if result[1] is not None:
            assert score_alignment(result[1],result[2],scoring)==result[0]
        del result
    assert len(set(scores))==1
    highwater=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    print(json.dumps({'match':MATCH,'mismatch':MISMATCH,'insertion':GAP,'deletion':GAP,'method':method,'dataset':dataset,'length_a':len(a),'length_b':len(b),'score':scores[0],'seconds_median':statistics.median(timings),'seconds_min':min(timings),'seconds_max':max(timings),'repetitions':repeats,'timings_seconds':timings,'highwater_after_bytes':highwater if sys.platform=='darwin' else highwater*1024,'semantics':'score only' if method.endswith('_score') else 'score and materialized traceback'}),flush=True)


def run_one(method,length,dataset,repeats):
    import psutil
    command=[sys.executable,str(Path(__file__).resolve()),'--worker',method,'--length',str(length),'--dataset',dataset,'--repeats',str(repeats)]
    process=subprocess.Popen(command,stdin=subprocess.PIPE,stdout=subprocess.PIPE,stderr=subprocess.PIPE,text=True)
    first=process.stdout.readline()
    if not first:
        raise RuntimeError(process.stderr.read())
    ready=json.loads(first)
    child=psutil.Process(process.pid)
    peak=ready['baseline_rss_bytes']; samples=0
    process.stdin.write('\n'); process.stdin.flush(); process.stdin.close()
    deadline=time.monotonic()+600
    while process.poll() is None:
        if time.monotonic()>deadline:
            process.kill(); raise TimeoutError(command)
        try: peak=max(peak,child.memory_info().rss); samples+=1
        except psutil.NoSuchProcess: break
        time.sleep(0.002)
    output=process.stdout.read(); errors=process.stderr.read()
    if process.returncode:
        raise RuntimeError(errors)
    result=json.loads(output.strip())
    result.update(ready); result.pop('ready')
    result.update(sampled_peak_rss_bytes=peak,sampled_rss_delta_bytes=max(0,peak-ready['baseline_rss_bytes']),rss_samples=samples)
    n=min(result['length_a'],result['length_b']); m=max(result['length_a'],result['length_b'])
    if method=='linear': result['dp_buffer_bound_bytes']=48*(n+1)
    elif method=='full': result['dp_buffer_bound_bytes']=8*(m+1)*(n+1)
    elif method=='linear_score': result['dp_buffer_bound_bytes']=16*(n+1)
    else: result['dp_buffer_bound_bytes']=None
    return result


def save(rows):
    out=ROOT/'results';out.mkdir(exist_ok=True)
    (out/'benchmark.json').write_text(json.dumps(rows,indent=2)+'\n')
    flattened=[{k:v for k,v in row.items() if k!='timings_seconds'} for row in rows]
    with (out/'benchmark.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(flattened[0]));w.writeheader();w.writerows(flattened)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--worker');p.add_argument('--length',type=int,default=0);p.add_argument('--dataset',default='synthetic');p.add_argument('--repeats',type=int,default=3)
    p.add_argument('--max-linear',type=int,default=100000);p.add_argument('--skip-genbank',action='store_true')
    args=p.parse_args()
    if args.worker: return worker(args.worker,args.length,args.dataset,args.repeats)
    from linear_alignment import NUMBA_AVAILABLE
    if not NUMBA_AVAILABLE:
        p.error('The scalability study requires Numba. Install the fast extra first.')
    rows=[]
    for length in (256,512,1024,2048,4096):
        group=[]
        for method in ('full','linear','biopython','parasail'):
            r=run_one(method,length,'synthetic',3); rows.append(r);group.append(r);save(rows);print(json.dumps(r),flush=True)
        assert len({r['score'] for r in group})==1
    for length in [n for n in (8192,16384,32768,100000) if n<=args.max_linear]:
        group=[]
        for method in ('linear','biopython_score'):
            r=run_one(method,length,'synthetic',1 if length>=32768 else 3);rows.append(r);group.append(r);save(rows);print(json.dumps(r),flush=True)
        assert len({r['score'] for r in group})==1
    if not args.skip_genbank:
        group=[]
        for method in ('linear','biopython_score'):
            r=run_one(method,0,'genbank',1);rows.append(r);group.append(r);save(rows);print(json.dumps(r),flush=True)
        assert len({r['score'] for r in group})==1
    environment={'date':datetime.now(ZoneInfo('America/Chicago')).date().isoformat(),'scoring':SCORING_METADATA,'system':platform.system(),'release':platform.release(),'machine':platform.machine(),'python':platform.python_version(),'processor':platform.processor(),'cpu_count':os.cpu_count(),'packages':{p:importlib.metadata.version(p) for p in ['numpy','numba','biopython','parasail','psutil']},'measurement':'Each method/size in a fresh process; two tiny warmup calls exclude imports and compilation. Three repetitions unless size >=32768 or complete GenBank genomes (one). Parent samples current RSS every 2 ms after warmup and input creation. RSS deltas can miss brief allocations and include allocator behavior; highwater values include process startup. DP buffer bytes are calculated from implemented arrays, exclude inputs, outputs, Python, JIT, and native runtime. Timing includes input encoding and materializing returned traceback. Large Biopython score-only runs validate scores and are not equivalent traceback speed comparisons.'}
    (ROOT/'results/environment.json').write_text(json.dumps(environment,indent=2)+'\n')

if __name__=='__main__': main()
