"""Create report figures and a compact summary from completed measurements."""
from pathlib import Path
import json
import os

ROOT=Path(__file__).resolve().parents[1]
os.environ.setdefault("MPLCONFIGDIR", str(ROOT/"tmp/matplotlib"))

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

OUT=ROOT/'results'


def main():
    correctness=json.loads((OUT/'correctness.json').read_text())
    rows=json.loads((OUT/'benchmark.json').read_text())
    environment=json.loads((OUT/'environment.json').read_text())
    example={r['method']:r for r in rows if r['dataset']=='synthetic' and r['length_a']==4096}
    longest=max((r for r in rows if r['method']=='linear' and r['dataset']=='synthetic'),key=lambda r:r['length_a'])
    summary={'correctness':correctness,'benchmark_4096':example,'linear_time_over_full_4096':example['linear']['seconds_median']/example['full']['seconds_median'],'full_dp_bytes_over_linear_dp_bytes_4096':example['full']['dp_buffer_bound_bytes']/example['linear']['dp_buffer_bound_bytes'],'longest_synthetic_alignment':longest,'genbank':[r for r in rows if r['dataset']=='genbank'],'environment':environment,'theoretical_full_matrix_100000_bytes':8*100001**2,'theoretical_linear_dp_100000_bytes':48*100001,'theoretical_only':'The 100000 full matrix is not allocated or timed. Both methods remain quadratic in time.'}
    (OUT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'figure.dpi':160})
    colors={'full':'#C86B42','linear':'#147D78','biopython':'#6D79AE','parasail':'#374151'}
    labels={'full':'Full matrix','linear':'Linear space','biopython':'Biopython','parasail':'Parasail scan'}
    fig,axes=plt.subplots(1,2,figsize=(11,4.3))
    for method in ('full','linear','biopython','parasail'):
        subset=[r for r in rows if r['method']==method and r['dataset']=='synthetic' and r['length_a']<=4096]
        axes[0].plot([r['length_a'] for r in subset],[r['seconds_median'] for r in subset],'-o',label=labels[method],color=colors[method])
    for method in ('full','linear'):
        subset=[r for r in rows if r['method']==method and r['dataset']=='synthetic']
        axes[1].plot([r['length_a'] for r in subset],[r['dp_buffer_bound_bytes']/2**20 for r in subset],'-o',label=labels[method],color=colors[method])
    axes[0].set(title='Measured complete traceback time',ylabel='Seconds (median of 3)',xlabel='Length of each sequence')
    axes[1].set(title='Calculated DP array storage',ylabel='MiB (excludes input, output, runtime)',xlabel='Length of each sequence')
    for axis in axes:
        axis.set_xscale('log',base=2);axis.set_yscale('log');axis.grid(alpha=.18);axis.legend(frameon=False)
    fig.tight_layout();fig.savefig(OUT/'scaling.png');fig.savefig(OUT/'scaling.svg');plt.close(fig)
    fig,ax=plt.subplots(figsize=(6.6,4))
    for method in ('full','linear','biopython','parasail'):
        subset=[r for r in rows if r['method']==method and r['dataset']=='synthetic' and r['length_a']<=4096]
        ax.plot([r['length_a'] for r in subset],[r['sampled_rss_delta_bytes']/2**20 for r in subset],'-o',label=labels[method],color=colors[method])
    ax.set(xlabel='Length of each sequence',ylabel='Sampled RSS increase (MiB)',title='Process memory increase after warmup')
    ax.set_xscale('log',base=2);ax.set_yscale('log');ax.legend(frameon=False);ax.grid(alpha=.18);fig.tight_layout();fig.savefig(OUT/'rss.png');fig.savefig(OUT/'rss.svg');plt.close(fig)
    print(json.dumps({'cases':correctness['total_pairs_checked'],'time_ratio_4096':summary['linear_time_over_full_4096'],'dp_ratio_4096':summary['full_dp_bytes_over_linear_dp_bytes_4096'],'max_length':longest['length_a'],'longest_seconds':longest['seconds_median']},indent=2))

if __name__=='__main__':main()
