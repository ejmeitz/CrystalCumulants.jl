"""Replot the seventeen primitive-cell benchmarks using only this folder's data.

python plot.py                 # empirical log-log trend, default
python plot.py --guide-power 2 # fixed N^2 reference, fitted vertical offset
python plot.py --no-guide      # measured data only
"""
from pathlib import Path
import argparse, json, platform, tomllib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.cm import ScalarMappable
from matplotlib.ticker import FixedLocator, FixedFormatter, LogLocator, LogFormatterMathtext, NullFormatter

ROOT = Path(__file__).resolve().parent
CASES = ['LJ_Ar_primitive', 'LJ_Ne_primitive', 'beta_Zr', 'SW_Si_primitive',
         'MgO', 'GaN_wurtzite', 'LiCoO2', 'SnSe', 'BeTe','CaF2','LiYS2','Li4NCl',
         'Cu3VSe4','CuAlSe2','Rb2AlTlH6','MgAl2O4','CuSbS2']
LABELS = {'LJ_Ar_primitive': 'LJ Ar', 'LJ_Ne_primitive': 'LJ Ne',
          'beta_Zr': r'$\beta$-Zr', 'SW_Si_primitive': 'SW Si', 'MgO': 'MgO',
          'GaN_wurtzite': 'GaN', 'LiCoO2': r'LiCoO$_2$', 'SnSe': 'SnSe',
          'BeTe':'BeTe','CaF2':r'CaF$_2$','LiYS2':r'LiYS$_2$','Li4NCl':r'Li$_4$NCl',
          'Cu3VSe4':r'Cu$_3$VSe$_4$','CuAlSe2':r'CuAlSe$_2$',
          'Rb2AlTlH6':r'Rb$_2$AlTlH$_6$','MgAl2O4':r'MgAl$_2$O$_4$','CuSbS2':r'CuSbS$_2$'}

def load_data():
    rows = []
    hashes = None
    for name in CASES:
        d = tomllib.loads((ROOT/'data'/f'{name}.toml').read_text())
        assert d['status'] == 'complete' and d['atoms'] == d['primitive_atoms']
        assert d['threads'] == 40 and d['blas_threads'] == 1 and d['full_mesh'] == [15]*3
        assert d['spectrum'] == {'negative_modes': 0, 'skipped_modes': 3}
        if hashes is None: hashes = d['source_sha256']
        assert d['source_sha256'] == hashes
        for kernel in ('F1', 'F2'):
            records = [r for r in d['records'] if r['kernel'] == kernel]
            assert sorted(r['repetition'] for r in records) == [1, 2, 3]
            assert all(r['compile_seconds'] <= .001 for r in records)
            times = np.array([r['seconds'] for r in records])
            assert np.all(np.isfinite(times)) and np.all(times > 0)
            rows.append(dict(case=name, kernel=kernel, n=d['primitive_atoms'], n_ibz=d['n_ibz'],
                mean_seconds=float(times.mean()), std_seconds=float(times.std(ddof=1)),
                repetitions_seconds=times.tolist(), interaction_blocks=d['interaction_blocks']))
    return rows

def fit_trends(rows, fixed_power=None):
    fits = {}
    for kernel in ('F1', 'F2'):
        selected = [r for r in rows if r['kernel'] == kernel]
        x = np.log([r['n'] for r in selected]); y = np.log([r['mean_seconds'] for r in selected])
        p, log_a = np.polyfit(x, y, 1)
        residual = y - (log_a + p*x)
        if fixed_power is None:
            guide_p, guide_a = p, np.exp(log_a)
        else:
            guide_p, guide_a = fixed_power, np.exp(np.mean(y-fixed_power*x))
        sizes = sorted(set(r['n'] for r in selected))
        per_size = [np.mean([np.log(r['mean_seconds']) for r in selected if r['n'] == n]) for n in sizes]
        equal_size_p = np.polyfit(np.log(sizes), per_size, 1)[0]
        fits[kernel] = dict(empirical_exponent=float(p), empirical_prefactor_seconds=float(np.exp(log_a)),
            log_space_r_squared=float(1-np.sum(residual**2)/np.sum((y-y.mean())**2)),
            exponent_equal_weight_per_size=float(equal_size_p), guide_exponent=float(guide_p),
            guide_prefactor_seconds=float(guide_a), observations=len(selected),
            fit_definition='Unweighted least squares of log(mean wall seconds) on log(primitive atoms); one observation per material.',
            interpretation='Descriptive guide for heterogeneous datasets, not an asymptotic complexity estimate; no normalization by N_IBZ or atoms.')
    return fits

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    group = parser.add_mutually_exclusive_group()
    group.add_argument('--guide-power', type=float, help='Use a fixed reference exponent instead of the fitted trend')
    group.add_argument('--no-guide', action='store_true')
    args = parser.parse_args()
    rows = load_data(); fits = fit_trends(rows, args.guide_power)
    out = ROOT/'figures'; out.mkdir(exist_ok=True)
    style = json.loads((ROOT/'style.json').read_text())
    plt.rcParams.update(style['rcParams'])
    norm = Normalize(120, 512); cmap = plt.get_cmap('viridis')
    ticks = sorted(set(r['n_ibz'] for r in rows))
    ymin = min(r['mean_seconds']-r['std_seconds'] for r in rows)
    ymax = max(r['mean_seconds']+r['std_seconds'] for r in rows)
    padding = (ymax/ymin)**.09
    limits = (ymin/padding, ymax*padding)

    def panel(ax, kernel, letter):
        if not args.no_guide:
            x = np.geomspace(1, 16, 200); fit = fits[kernel]
            label = ('Empirical' if args.guide_power is None else 'Reference') + rf': $\propto N^{{{fit["guide_exponent"]:.1f}}}$'
            ax.plot(x, fit['guide_prefactor_seconds']*x**fit['guide_exponent'],
                    '--', color='0.45', lw=1.7, label=label, zorder=1)
            ax.legend(loc='upper left', frameon=False, fontsize=15, handlelength=2.1, borderaxespad=.7)
        for r in [r for r in rows if r['kernel'] == kernel]:
            color = cmap(norm(r['n_ibz']))
            ax.errorbar(r['n'], r['mean_seconds'], yerr=r['std_seconds'], fmt='o',
                ms=style['marker_size'], color=color, mec='black', mew=1.1,
                ecolor='0.2', elinewidth=1.2, capsize=4, zorder=3)
            dx, dy = 14, 0
            if r['n']>=10: dx,dy=-15,0
            if r['case'] == 'SnSe': dx, dy = -15,18
            if kernel == 'F2':
                if r['case'] == 'MgO': dx, dy = 16, -20
                elif r['case'] == 'SW_Si_primitive': dx, dy = 16, 18
                elif r['case'] == 'GaN_wurtzite': dx, dy = 14, -6
                elif r['case'] == 'LiCoO2': dx, dy = 14, 7
            override=style.get('label_offsets',{}).get(kernel,{}).get(r['case'])
            if override is not None:dx,dy=override
            ax.annotate(LABELS[r['case']], (r['n'], r['mean_seconds']), xytext=(dx, dy),
                textcoords='offset points', ha='right' if dx < 0 else 'left', va='center',
                fontsize=style['annotation_size'], zorder=4,
                bbox=dict(facecolor='white', edgecolor='none', alpha=.9, pad=.3),
                arrowprops=dict(arrowstyle='-', color='0.4', lw=.7) if dy else None)
        ax.set(xscale='log', yscale='log', xlim=(.76, 21), ylim=limits,
               xlabel=r'Primitive-cell atoms, $N$', ylabel='Run time (s)')
        ax.set_title(rf'$F_{kernel[-1]}$', fontsize=24, pad=13)
        ax.text(0, 1.035, f'({letter})', transform=ax.transAxes, fontsize=23, fontweight='bold')
        ax.xaxis.set_major_locator(FixedLocator([1,2,4,8,16]))
        ax.xaxis.set_major_formatter(FixedFormatter(['1','2','4','8','16']))
        ax.xaxis.set_minor_locator(FixedLocator([]))
        powers=np.arange(np.floor(np.log10(limits[0])),np.ceil(np.log10(limits[1]))+1)
        ax.yaxis.set_major_locator(FixedLocator(10.**powers))
        ax.yaxis.set_major_formatter(LogFormatterMathtext(base=10))
        ax.yaxis.set_minor_locator(LogLocator(base=10, subs=np.arange(2,10)))
        ax.yaxis.set_minor_formatter(NullFormatter())
        ax.tick_params(which='both', direction='in', top=True, right=True, labelleft=True)
        ax.grid(False)

    def colorbar(fig, axes):
        cb = fig.colorbar(ScalarMappable(norm=norm,cmap=cmap), ax=axes,
                         label=r'$N_{\mathrm{IBZ}}$', ticks=ticks, fraction=.045, pad=.035, aspect=25)
        cb.ax.tick_params(labelsize=18, width=1.4, length=6)
        cb.outline.set_linewidth(1.4)

    def save(fig, stem):
        for ext in ('pdf','svg','png'):
            fig.savefig(out/f'{stem}.{ext}', dpi=300, bbox_inches='tight', pad_inches=.04)
        plt.close(fig)

    for kernel, letter in zip(('F1','F2'), ('a','b')):
        fig, ax = plt.subplots(figsize=style['single_size_inches'], layout='constrained')
        panel(ax, kernel, letter); colorbar(fig, ax); save(fig, f'{kernel}_scaling')
    fig, axes = plt.subplots(1,2, figsize=style['combined_size_inches'], layout='constrained')
    for ax, kernel, letter in zip(axes, ('F1','F2'), ('a','b')): panel(ax, kernel, letter)
    colorbar(fig, axes.tolist()); save(fig, 'F1_F2_scaling')
    summary = dict(cases=CASES, rows=rows, trends=fits, guide_shown=not args.no_guide,
        guide_type='empirical' if args.guide_power is None else 'fixed_power_reference',
        full_mesh=[15]*3, workers=40, blas_threads=1, quantum=True, repetitions=3,
        error_bars='Sample standard deviation of three warmed runs; all runs retained.',
        software=dict(python=platform.python_version(), numpy=np.__version__, matplotlib=matplotlib.__version__))
    (ROOT/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(fits,indent=2))

if __name__ == '__main__': main()
