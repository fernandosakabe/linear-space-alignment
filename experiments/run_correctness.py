"""Reproduce independent score checks and biological sanity checks."""
from __future__ import annotations
import argparse
import csv
import itertools
import json
from pathlib import Path
import random
import statistics
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT/'src'))
from Bio.Align import PairwiseAligner, substitution_matrices
import parasail
from linear_alignment import align, align_full, align_score, score_alignment, Scoring
from datasets import load_structural, aligned_pairs

SEED = 466


def oracle(protein=False):
    a=PairwiseAligner(mode='local')
    if protein:
        a.substitution_matrix=substitution_matrices.load('BLOSUM62')
        a.open_gap_score=a.extend_gap_score=-4
    else:
        a.match_score=2; a.mismatch_score=-1
        a.open_gap_score=a.extend_gap_score=-2
    return a


def check(a,b,scoring,bio,pmatrix):
    linear=align(a,b,scoring)
    full=align_full(a,b,scoring)
    expected=0 if not a or not b else int(bio.score(a,b))
    external=0 if not a or not b else parasail.sw_scan_32(a,b,-scoring.gap,-scoring.gap,pmatrix)
    external_score=0 if isinstance(external,int) else int(external.score)
    assert isinstance(external,int) or not external.saturated
    assert linear.score==full.score==expected==external_score, (a,b,linear,full,expected,external_score)
    for result in (linear,full):
        assert score_alignment(result.aligned_a,result.aligned_b,scoring)==result.score
        assert result.aligned_a.replace('-','')==a[result.start_a:result.end_a]
        assert result.aligned_b.replace('-','')==b[result.start_b:result.end_b]
        assert len(result.aligned_a)==len(result.aligned_b)
    return linear,full


def write_csv(path,rows):
    if rows:
        with path.open('w',newline='') as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0])); writer.writeheader(); writer.writerows(rows)


def auc(positives,negatives):
    return sum((p>n)+0.5*(p==n) for p in positives for n in negatives)/(len(positives)*len(negatives))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--random-dna',type=int,default=2000)
    parser.add_argument('--planted',type=int,default=500)
    parser.add_argument('--random-protein',type=int,default=500)
    args=parser.parse_args()
    out=ROOT/'results'; out.mkdir(exist_ok=True)
    rng=random.Random(SEED)
    random_seq=lambda n,alphabet: ''.join(rng.choices(alphabet,k=n))
    dna=Scoring.dna(); protein=Scoring.blosum62(); bio_dna=oracle(); bio_protein=oracle(True)
    pm_dna=parasail.matrix_create('ACGT',2,-1)
    begun=time.perf_counter(); counts={}
    for k in range(args.random_dna):
        a=random_seq(rng.randrange(0,97),'ACGT'); b=random_seq(rng.randrange(0,97),'ACGT')
        check(a,b,dna,bio_dna,pm_dna)
    counts['random_dna']=args.random_dna
    planted_rows=[]
    for k in range(args.planted):
        block=random_seq(rng.randrange(20,70),'ACGT')
        prefix_a=random_seq(rng.randrange(0,40),'ACGT'); prefix_b=random_seq(rng.randrange(0,40),'ACGT')
        a=prefix_a+block+random_seq(rng.randrange(0,40),'ACGT')
        b=prefix_b+block+random_seq(rng.randrange(0,40),'ACGT')
        linear,full=check(a,b,dna,bio_dna,pm_dna)
        reference={(len(prefix_a)+i,len(prefix_b)+i) for i in range(len(block))}
        planted_rows.append({'case':k,'length_a':len(a),'length_b':len(b),'block_length':len(block),'linear_recall':len(aligned_pairs(linear)&reference)/len(reference),'full_recall':len(aligned_pairs(full)&reference)/len(reference)})
    counts['planted_dna']=args.planted
    for k in range(args.random_protein):
        a=random_seq(rng.randrange(1,97),'ARNDCQEGHILKMFPSTWYV'); b=random_seq(rng.randrange(1,97),'ARNDCQEGHILKMFPSTWYV')
        check(a,b,protein,bio_protein,parasail.blosum62)
    counts['random_protein']=args.random_protein
    pairs,exclusions,domains=load_structural()
    biological=[]
    for pair in pairs:
        linear,full=check(pair.a.sequence,pair.b.sequence,protein,bio_protein,parasail.blosum62)
        for method,result in [('linear',linear),('full',full)]:
            predicted=aligned_pairs(result)
            # Some benchmark references offer several valid structural alternatives.
            # Select the alternative with highest recall, fixed consistently per result.
            reference=max(pair.references,key=lambda r:len(predicted&r)/len(r))
            common=len(predicted&reference)
            biological.append({'dataset':pair.dataset,'pair':pair.name,'method':method,'length_a':len(pair.a.sequence),'length_b':len(pair.b.sequence),'score':result.score,'reference_pairs':len(reference),'predicted_pairs':len(predicted),'shared_pairs':common,'reference_recall':common/len(reference),'predicted_precision':common/len(predicted) if predicted else 0})
    counts['reference_protein']=len(pairs)
    classification=[]
    for a,b in itertools.combinations(domains,2):
        ca,cb=a.scop.split('.'),b.scop.split('.')
        if ca[:3]==cb[:3]: label=1
        elif ca[:2]!=cb[:2]: label=0
        else: continue  # Different superfamilies within the same fold are ambiguous negatives.
        linear,full=check(a.sequence,b.sequence,protein,bio_protein,parasail.blosum62)
        classification.append({'domain_a':a.name,'domain_b':b.name,'scop_a':a.scop,'scop_b':b.scop,'same_superfamily':label,'score':linear.score,'score_per_shorter_residue':linear.score/min(len(a.sequence),len(b.sequence))})
    counts['scop_domain_pairs']=len(classification)
    summaries=[]
    for dataset in ('RIPC','SISY-pairwise'):
        for method in ('linear','full'):
            rows=[r for r in biological if r['dataset']==dataset and r['method']==method]
            summaries.append({'dataset':dataset,'method':method,'pairs':len(rows),'mean_reference_recall':statistics.mean(r['reference_recall'] for r in rows),'mean_predicted_precision':statistics.mean(r['predicted_precision'] for r in rows),'micro_reference_recall':sum(r['shared_pairs'] for r in rows)/sum(r['reference_pairs'] for r in rows)})
    positives=[r for r in classification if r['same_superfamily']]
    negatives=[r for r in classification if not r['same_superfamily']]
    summary={'seed':SEED,'checks':counts,'total_pairs_checked':sum(counts.values()),'score_disagreements':0,'invalid_reconstructions':0,'oracles':['full-matrix Smith-Waterman','Biopython PairwiseAligner','parasail sw_scan_32'],'runtime_seconds':time.perf_counter()-begun,'biological':summaries,'reference_exclusions':len(exclusions),'planted_mean_recall':{method:statistics.mean(r[method+'_recall'] for r in planted_rows) for method in ('linear','full')},'scop':{'domains':len(domains),'positive_pairs':len(positives),'negative_pairs':len(negatives),'raw_score_auc':auc([r['score'] for r in positives],[r['score'] for r in negatives]),'normalized_score_auc':auc([r['score_per_shorter_residue'] for r in positives],[r['score_per_shorter_residue'] for r in negatives]),'scope':'Small convenience sample of domains from the difficult RIPC set. Pairs share domains and are not independent. No training or parameter tuning. Not a general remote-homology benchmark.'}}
    write_csv(out/'biological.csv',biological); write_csv(out/'scop_pairs.csv',classification); write_csv(out/'planted.csv',planted_rows)
    (out/'data_exclusions.json').write_text(json.dumps(exclusions,indent=2)+'\n')
    (out/'correctness.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2))

if __name__=='__main__': main()
