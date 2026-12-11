"""Replot measured total F1+F2 time and peak memory without a fitted trend by default."""
from pathlib import Path
import argparse,json,platform,tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import FixedLocator,FixedFormatter,LogLocator,LogFormatterMathtext,NullFormatter

ROOT=Path(__file__).resolve().parent
CASES=['LJ_Ar_primitive','LJ_Ne_primitive','beta_Zr','SW_Si_primitive','MgO',
       'GaN_wurtzite','LiCoO2','SnSe','BeTe','CaF2','LiYS2','Li4NCl',
       'Cu3VSe4','CuAlSe2','Rb2AlTlH6','MgAl2O4','CuSbS2','Ca2NH']
LABELS={'LJ_Ar_primitive':'LJ Ar','LJ_Ne_primitive':'LJ Ne','SW_Si_primitive':'SW Si',
        'GaN_wurtzite':'GaN','SnSe':'SnSe','CaF2':r'CaF$_2$','Li4NCl':r'Li$_4$NCl',
        'Rb2AlTlH6':r'Rb$_2$AlTlH$_6$','MgAl2O4':r'MgAl$_2$O$_4$',
        'CuSbS2':r'CuSbS$_2$','Ca2NH':r'Ca$_2$NH'}
OFFSETS={'LJ_Ar_primitive':(16,7),'LJ_Ne_primitive':(16,-14),'SW_Si_primitive':(-16,13),
         'CaF2':(-16,7),'GaN_wurtzite':(-17,12),'Li4NCl':(-16,10),'SnSe':(-16,10),
         'Rb2AlTlH6':(16,-10),'MgAl2O4':(-17,12),'CuSbS2':(-17,12),'Ca2NH':(-17,15)}

def load_data():
    rows=[];hashes=None
    for name in CASES:
        d=tomllib.loads((ROOT/'data'/f'{name}.toml').read_text())
        assert d['status']=='complete' and d['atoms']==d['primitive_atoms']
        assert d['threads']==40 and d['blas_threads']==1 and d['full_mesh']==[15]*3
        assert d['spectrum']=={'negative_modes':0,'skipped_modes':3}
        if hashes is None:hashes=d['source_sha256']
        assert d['source_sha256']==hashes
        records=d['records'];assert len(records)==6
        assert all(r['compile_seconds']<=.001 for r in records)
        times={}
        for kernel in ('F1','F2'):
            selected=sorted((r for r in records if r['kernel']==kernel),key=lambda r:r['repetition'])
            assert [r['repetition'] for r in selected]==[1,2,3]
            times[kernel]=np.array([r['seconds'] for r in selected])
            assert np.all(np.isfinite(times[kernel])) and np.all(times[kernel]>0)
        total=times['F1']+times['F2']
        memory=max(r['process_memory_bytes']['VmHWM'] for r in records)
        rows.append(dict(case=name,n=d['primitive_atoms'],n_ibz=d['n_ibz'],
            mean_seconds=float(total.mean()),std_seconds=float(total.std(ddof=1)),
            repetitions_seconds=total.tolist(),kernel_repetitions_seconds={k:v.tolist() for k,v in times.items()},
            peak_process_rss_bytes=memory,peak_process_rss_GB=memory/1e9,interaction_blocks=d['interaction_blocks']))
    return rows,hashes

def fit_trend(rows,fixed_power=None):
    x=np.log([r['n'] for r in rows]);y=np.log([r['mean_seconds'] for r in rows])
    p,loga=np.polyfit(x,y,1);residual=y-(loga+p*x)
    gp=p if fixed_power is None else fixed_power
    ga=np.exp(loga) if fixed_power is None else np.exp(np.mean(y-gp*x))
    sizes=sorted(set(r['n'] for r in rows))
    per_size=[np.mean([np.log(r['mean_seconds']) for r in rows if r['n']==n]) for n in sizes]
    return dict(empirical_exponent=float(p),empirical_prefactor_seconds=float(np.exp(loga)),
        log_space_r_squared=float(1-np.sum(residual**2)/np.sum((y-y.mean())**2)),
        exponent_equal_weight_per_size=float(np.polyfit(np.log(sizes),per_size,1)[0]),
        guide_exponent=float(gp),guide_prefactor_seconds=float(ga),observations=len(rows),
        fit_definition='Unweighted least squares of log(mean F1+F2 seconds) on log(primitive atoms); one observation per material.',
        interpretation='Descriptive across heterogeneous materials, not asymptotic complexity; no normalization.')

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--runtime-only',action='store_true',help='Export a standalone runtime panel with color bar')
    group=parser.add_mutually_exclusive_group()
    group.add_argument('--guide-power',type=float);group.add_argument('--no-guide',action='store_true')
    args=parser.parse_args()
    rows,hashes=load_data()
    show_guide=args.guide_power is not None and not args.no_guide
    fit=fit_trend(rows,args.guide_power) if show_guide else None
    style=json.loads((ROOT/'style.json').read_text());plt.rcParams.update(style['rcParams'])
    out=ROOT/'figures';out.mkdir(exist_ok=True)
    norm=Normalize(120,512);cmap=plt.get_cmap('viridis')
    if args.runtime_only:
        fig,ax=plt.subplots(figsize=style['single_size_inches'],layout='constrained')
        axes=np.array([ax])
    else:
        fig,axes=plt.subplots(1,2,figsize=style['combined_size_inches'],layout='constrained')
    for ax,letter,title in zip(axes,'ab',[r'$F_1+F_2$','Peak memory (40 workers)']):
        ax.set(xscale='log',yscale='log',xlim=(.78,21),xlabel=r'Primitive cell atoms, $N$')
        if not args.runtime_only:
            ax.set_title(title,pad=14)
            ax.text(0,1.035,f'({letter})',transform=ax.transAxes,fontsize=23,fontweight='bold')
        ax.xaxis.set_major_locator(FixedLocator([1,2,4,8,16]))
        ax.xaxis.set_major_formatter(FixedFormatter(['1','2','4','8','16']))
        ax.xaxis.set_minor_locator(FixedLocator([]))
        ax.tick_params(which='both',direction='in',top=True,right=True);ax.grid(False)
    axes[0].set(ylabel=r'$F_1$ & $F_2$ total runtime [s]',ylim=(1.5,6500))
    axes[0].yaxis.set_major_locator(LogLocator(base=10))
    axes[0].yaxis.set_major_formatter(LogFormatterMathtext(base=10))
    axes[0].yaxis.set_minor_locator(LogLocator(base=10,subs=np.arange(2,10)))
    axes[0].yaxis.set_minor_formatter(NullFormatter())
    if not args.runtime_only:
        axes[1].set(yscale='linear',ylabel='Peak Memory -- 40 workers [GB]',ylim=(0,7.2))
        axes[1].yaxis.set_major_locator(FixedLocator([0,2,4,6]))
        axes[1].yaxis.set_major_formatter(FixedFormatter(['0','2','4','6']))
        axes[1].yaxis.set_minor_locator(FixedLocator([]))
    if show_guide:
        x=np.geomspace(1,16,200)
        label=('Empirical' if args.guide_power is None else 'Reference')+rf': $\propto N^{{{fit["guide_exponent"]:.1f}}}$'
        axes[0].plot(x,fit['guide_prefactor_seconds']*x**fit['guide_exponent'],
                     '--',color='.45',lw=1.7,label=label,zorder=1)
        axes[0].legend(loc='upper left',frameon=False,fontsize=16,handlelength=2.1)
    for r in rows:
        color=cmap(norm(r['n_ibz']))
        axes[0].errorbar(r['n'],r['mean_seconds'],yerr=r['std_seconds'],fmt='o',
            ms=style['marker_size'],color=color,mec='black',mew=1.1,ecolor='.2',elinewidth=1.5,capsize=5,zorder=3)
        if not args.runtime_only:
            axes[1].plot(r['n'],r['peak_process_rss_GB'],'o',ms=style['marker_size'],color=color,mec='black',mew=1.1,zorder=3)
        if r['case'] in LABELS:
            dx,dy=style.get('label_offsets',{}).get('total',{}).get(r['case'],OFFSETS[r['case']])
            axes[0].annotate(LABELS[r['case']],(r['n'],r['mean_seconds']),xytext=(dx,dy),
                textcoords='offset points',ha='right' if dx<0 else 'left',va='center',
                fontsize=style['annotation_size'],zorder=4,
                bbox=dict(facecolor='white',edgecolor='none',alpha=.9,pad=.3),
                arrowprops=dict(arrowstyle='-',color='.4',lw=.7))
    cb=fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),ax=axes.tolist(),label=r'$N_{\mathrm{IBZ}}$',
                   ticks=sorted(set(r['n_ibz'] for r in rows)),fraction=.035,pad=.035,aspect=25)
    cb.ax.tick_params(labelsize=18,width=1.4,length=6);cb.outline.set_linewidth(1.4)
    stem='total_runtime' if args.runtime_only else 'total_time_peak_memory'
    for ext in ('png','pdf','svg'):
        fig.savefig(out/f'{stem}.{ext}',dpi=300,bbox_inches='tight',pad_inches=.04)
    fig.savefig(out/f'{stem}_preview.png',dpi=130,bbox_inches='tight',pad_inches=.04)
    plt.close(fig)
    summary=dict(cases=CASES,rows=rows,trends={'total':fit} if show_guide else {},guide_shown=show_guide,
        guide_type='fixed_power_reference' if show_guide else 'none',
        full_mesh=[15]*3,workers=40,blas_threads=1,quantum=True,repetitions=3,source_sha256=hashes,
        error_bars='Sample standard deviation of three paired F1+F2 totals; every warmed run retained.',
        total_time='Sum of separately timed F1 and F2 calls matched by repetition; includes fused S/Cv.',
        memory='Maximum recorded process VmHWM, divided by 1e9 for decimal GB; includes initialization, compilation, warmup, both kernels, shared data and per-worker buffers for 40 Julia threads in one process. No multiplication or division by worker count.',
        axis_scales=dict(atom_count='log',runtime='log',memory='linear'),
        labels='Selected materials are labeled; all 18 materials plotted at true atom counts. Some memory markers overlap.',
        software=dict(python=platform.python_version(),numpy=np.__version__,matplotlib=matplotlib.__version__))
    summary['figure']=stem
    (ROOT/('runtime_summary.json' if args.runtime_only else 'summary.json')).write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(dict(cases=len(rows),guide_shown=show_guide),indent=2))

if __name__=='__main__':main()
