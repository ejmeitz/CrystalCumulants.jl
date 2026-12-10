"""Publication-style raw F1/F2 timing figures; no per-atom/IBZ normalization."""
from pathlib import Path
import json,tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import FixedLocator,FixedFormatter
ROOT=Path(__file__).resolve().parent
CASES=['LJ_Ar_primitive','LJ_Ne_primitive','beta_Zr','SW_Si_primitive','MgO','LJ_Ar_conventional','GaN_wurtzite','LiCoO2','SnSe']
LABELS={'LJ_Ar_primitive':'LJ Ar','LJ_Ne_primitive':'LJ Ne','beta_Zr':r'$\beta$-Zr','SW_Si_primitive':'SW Si','MgO':'MgO',
        'LJ_Ar_conventional':'LJ Ar (conv.)','GaN_wurtzite':'GaN','LiCoO2':r'LiCoO$_2$','SnSe':'SnSe'}
def main():
    out=ROOT/'final';out.mkdir(exist_ok=True)
    rows=[]
    for name in CASES:
        d=tomllib.loads((out/f'{name}.toml').read_text())
        assert d['status']=='complete' and d['threads']==40 and d['full_mesh']==[15,15,15]
        for k in ('F1','F2'):
            samples=[r for r in d['records'] if r['kernel']==k]
            assert len(samples)==3 and max(r['compile_seconds'] for r in samples)<=.001
            times=np.array([r['seconds'] for r in samples])
            rows.append(dict(case=name,kernel=k,atoms=d['atoms'],primitive_atoms=d['primitive_atoms'],n_ibz=d['n_ibz'],
                mean_seconds=float(times.mean()),median_seconds=float(np.median(times)),std_seconds=float(times.std(ddof=1)),
                repetitions_seconds=times.tolist(),max_compile_seconds=max(r['compile_seconds'] for r in samples),
                max_gc_seconds=max(r['gc_seconds'] for r in samples),
                mean_allocated_bytes=float(np.mean([r['allocated_bytes'] for r in samples])),
                peak_RSS_bytes=max(r['process_memory_bytes']['VmHWM'] for r in samples),interaction_blocks=d['interaction_blocks']))
    (out/'timing_summary.json').write_text(json.dumps(dict(rows=rows,full_mesh=[15,15,15],workers=40,quantum=True,
        error_bars='sample standard deviation of three warmed deterministic repetitions',
        ordinate='raw elapsed seconds',abscissa='atoms in benchmark cell; LJ conventional has four atoms but one primitive atom'),indent=2)+'\n')
    report=['# F1/F2 computational-cost benchmark','',
        'Nine IFC sets; quantum F1/F2 kernels; full 15 x 15 x 15 grid; 40 physical CPU workers; one BLAS thread. Times are raw wall seconds (mean +/- sample SD of three warmed repetitions).', '',
        '| Dataset | Cell atoms | Primitive atoms | N_IBZ | F1 (s) | F2 (s) |',
        '|---|---:|---:|---:|---:|---:|']
    for name in CASES:
        r1=next(r for r in rows if r['case']==name and r['kernel']=='F1')
        r2=next(r for r in rows if r['case']==name and r['kernel']=='F2')
        report.append(f"| {name} | {r1['atoms']} | {r1['primitive_atoms']} | {r1['n_ibz']} | {r1['mean_seconds']:.3f} +/- {r1['std_seconds']:.3f} | {r2['mean_seconds']:.3f} +/- {r2['std_seconds']:.3f} |")
    variable=[r for r in rows if r['std_seconds']/r['mean_seconds']>.1]
    if variable:
        report += ['', '## Observed timing variation', '']
        for r in variable:
            values=', '.join(f'{x:.2f}' for x in r['repetitions_seconds'])
            report.append(f"- {r['case']} {r['kernel']}: {values} s; sample SD is {100*r['std_seconds']/r['mean_seconds']:.1f}% of the mean. Maximum reported compilation {r['max_compile_seconds']:.6f} s and GC {r['max_gc_seconds']:.3f} s. All repetitions are retained; the source of the remaining variation is not established by this benchmark.")
    report += ['', '## Interpretation and validation', '',
        '- The four-atom LJ cell is conventional; every other plotted cell is primitive. Conventional eight-atom silicon and CsPbBr3 are excluded.',
        '- All cases pass classical and quantum F/S/Cv comparison against the original reference kernels on a 3^3 grid, plus a 15^3 harmonic-spectrum check: no negative modes and only three acoustic modes skipped.',
        '- Each full-grid kernel is warmed before three timed calls. Accepted calls contain at most 1 ms reported compilation. The result files retain warmups, any rejected calls, all timed calls, allocations, and source/input hashes.',
        '- The kernels also return S and Cv. Timings include internal covariance/eigenvector preparation, Fourier transforms and allocations; file loading, phonon construction and occupation precomputation are excluded.',
        '- Error bars are run-to-run timing SD, not stochastic free-energy uncertainty or confidence intervals. No times are divided by atom count, workers or N_IBZ.',
        '- These material-specific inputs vary in symmetry, cutoff and stored interaction count as well as atom count. The plot characterizes practical cost; it is not a controlled determination of a universal atom-count exponent.',
        '- New beta-Zr and MgO fits are accepted for timing, not as physically cutoff-converged models. beta-Zr retains a large force-fit residual; see evidence and the preparation README.',
        '- VmHWM records the entire process, including reference validation. It should not be presented as isolated production-kernel memory.', '',
        'See F1_scaling.*, F2_scaling.* and F1_F2_scaling.* for figures; timing_summary.json for compact data; individual TOML files for full records.']
    (out/'RESULTS.md').write_text('\n'.join(report)+'\n')
    plt.rcParams.update({'font.size':11,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42})
    norm=Normalize(min(r['n_ibz'] for r in rows),max(r['n_ibz'] for r in rows));cmap=plt.get_cmap('viridis')
    # Keep labels at the measured height; use opposite sides for close F2 pairs.
    lower=min(r['mean_seconds']-r['std_seconds'] for r in rows)
    upper=max(r['mean_seconds']+r['std_seconds'] for r in rows)
    padding=(upper/lower)**.09
    limits=(lower/padding,upper*padding)
    def panel(ax,kernel):
        for r in [r for r in rows if r['kernel']==kernel]:
            color=cmap(norm(r['n_ibz']));x=r['atoms'];y=r['mean_seconds']
            marker='D' if r['case']=='LJ_Ar_conventional' else 'o'
            ax.errorbar(x,y,yerr=r['std_seconds'],fmt=marker,ms=7,color=color,mec='#333333',mew=.7,capsize=3,zorder=3)
            dx,dy=(9,0)
            if r['case']=='SnSe':dx,dy=(-10,10)
            if kernel=='F2':
                if r['case']=='MgO':dx,dy=(-12,-8)
                elif r['case']=='SW_Si_primitive':dx,dy=(12,8)
                elif r['case']=='GaN_wurtzite':dx,dy=(-12,-8)
                elif r['case']=='LJ_Ar_conventional':dx,dy=(12,3)
                elif r['case']=='LiCoO2':dx,dy=(10,10)
            ax.annotate(LABELS[r['case']],(x,y),xytext=(dx,dy),textcoords='offset points',
                ha='right' if dx<0 else 'left',va='center',fontsize=9,
                arrowprops=dict(arrowstyle='-',color='#777777',lw=.5) if dy else None)
        ax.set(xscale='log',yscale='log',xlabel='Atoms in benchmark cell',ylabel='Elapsed time (s)',title=rf'$F_{kernel[-1]}$',xlim=(.8,10.7))
        ax.xaxis.set_major_locator(FixedLocator([1,2,4,8]));ax.xaxis.set_major_formatter(FixedFormatter(['1','2','4','8']))
        ax.xaxis.set_minor_locator(FixedLocator([]));ax.grid(axis='y',which='major',alpha=.2)
        ax.set_ylim(*limits)
    footer='Quantum kernels · 15 × 15 × 15 grid · 40 workers · mean ± SD, 3 warmed runs\nDiamond marker: conventional LJ cell; all other cells are primitive.'
    for k in ('F1','F2'):
        fig,ax=plt.subplots(figsize=(7.6,5.5),layout='constrained');panel(ax,k)
        fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),ax=ax,label=r'$N_{\mathrm{IBZ}}$',ticks=sorted(set(r['n_ibz'] for r in rows)))
        fig.supxlabel(footer,fontsize=9)
        for ext in ('png','pdf','svg'):fig.savefig(out/f'{k}_scaling.{ext}',dpi=220)
        plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(13,5.4),layout='constrained')
    for ax,k in zip(axes,('F1','F2')):panel(ax,k)
    fig.colorbar(ScalarMappable(norm=norm,cmap=cmap),ax=axes.tolist(),label=r'$N_{\mathrm{IBZ}}$',ticks=sorted(set(r['n_ibz'] for r in rows)))
    fig.supxlabel(footer,fontsize=9)
    for ext in ('png','pdf','svg'):fig.savefig(out/f'F1_F2_scaling.{ext}',dpi=220)
    plt.close(fig)
    print(json.dumps(rows,indent=2))
if __name__=='__main__':main()
