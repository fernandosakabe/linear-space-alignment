"""Download references, validate correctness, benchmark, and render the saved results."""
from pathlib import Path
import argparse
import subprocess
import sys

ROOT=Path(__file__).resolve().parents[1]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--max-linear',type=int,default=100000,help='Maximum synthetic sequence length (default:100000)')
    p.add_argument('--skip-genbank',action='store_true')
    p.add_argument('--summarize-only',action='store_true',help='Use existing JSON results without rerunning measurements')
    args=p.parse_args()
    if not args.summarize_only:
        commands=[['fetch_data.py'],['run_correctness.py'],['check_parasail_backend.py'],['benchmark.py','--max-linear',str(args.max_linear)]+(['--skip-genbank'] if args.skip_genbank else [])]
        for command in commands:
            subprocess.run([sys.executable,str(ROOT/'experiments'/command[0]),*command[1:]],cwd=ROOT,check=True)
    subprocess.run([sys.executable,str(ROOT/'experiments/summarize.py')],cwd=ROOT,check=True)

if __name__=='__main__': main()
