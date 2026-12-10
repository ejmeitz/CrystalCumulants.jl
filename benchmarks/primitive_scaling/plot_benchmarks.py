"""Raw wall-time panels, shared IBZ colorbar, three repetitions per case."""
from pathlib import Path
import csv, json, statistics, tomllib
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D

ROOT = Path(__file__).resolve().parent
NAMES = ["LJ_Ar_primitive","SW_Si_primitive","LJ_Ar_conventional","GaN_wurtzite","SW_Si_conventional"]
HELD = json.loads((ROOT/"held_cases.json").read_text()) if (ROOT/"held_cases.json").exists() else {}
NAMES = [name for name in NAMES if name not in HELD]
LABELS = {"LJ_Ar_primitive":"LJ Ar", "LJ_Ar_conventional":"LJ Ar (conv.)",
          "SW_Si_primitive":"SW Si", "SW_Si_conventional":"SW Si (conv.)", "GaN_wurtzite":"GaN"}

def main():
    raw = []
    summary = []
    for name in NAMES:
        path = ROOT/"runs/benchmark"/name/"results.toml"
        if not path.exists():
            continue
        case = tomllib.loads(path.read_text())
        for record in case.get("records",[]):
            raw.append(dict(case=name,atoms=case["atoms"],n_ibz=case["n_ibz"],
                kernel=record["kernel"],repetition=record["repetition"],seconds=record["seconds"],
                allocated_bytes=record["allocated_bytes"],gc_seconds=record["gc_seconds"],
                compile_seconds=record.get("compile_seconds",0)))
        for kernel in ("F1","F2"):
            values = [r["seconds"] for r in raw if r["case"]==name and r["kernel"]==kernel]
            if values:
                summary.append(dict(case=name,atoms=case["atoms"],primitive_atoms=case["primitive_atoms"],
                    n_ibz=case["n_ibz"],kernel=kernel,repetitions=len(values),
                    mean_seconds=statistics.mean(values),std_seconds=statistics.stdev(values) if len(values)>1 else 0.,
                    min_seconds=min(values),max_seconds=max(values),conventional=case["conventional"],
                    julia_threads=case["julia_threads"],blas_threads=case["blas_threads"]))
    complete = len(summary)==2*len(NAMES) and all(r["repetitions"]==3 for r in summary)
    out = ROOT/"final"
    out.mkdir(exist_ok=True)
    report = dict(complete=complete,held_cases=HELD,full_mesh=[15,15,15],normalization="none",summary=summary,raw=raw,
        uncertainty="sample standard deviation of three repeated wall-time measurements; deterministic kernels",
        timing_scope="production F1/F2 routines including fused S/Cv, Fourier transforms and allocations; excluding input preparation, phonons, occupations and compilation")
    (out/"benchmark_results.json").write_text(json.dumps(report,indent=2)+"\n")
    if not summary:
        return
    for filename,rows in [("benchmark_raw.csv",raw),("benchmark_summary.csv",summary)]:
        with (out/filename).open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=list(rows[0]))
            writer.writeheader();writer.writerows(rows)
    plt.rcParams.update({"font.size":11,"axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"svg.fonttype":"none"})
    fig,axes=plt.subplots(1,2,figsize=(10,4.4),sharey=True,layout="constrained")
    norm=Normalize(120,216)
    cmap=plt.get_cmap("viridis")
    for ax,kernel in zip(axes,("F1","F2")):
        for row in summary:
            if row["kernel"]!=kernel:
                continue
            color=cmap(norm(row["n_ibz"]))
            marker="D" if row["conventional"] else "o"
            ax.errorbar(row["atoms"],row["mean_seconds"],yerr=row["std_seconds"],
                fmt=marker,color=color,markeredgecolor="black",markersize=8,capsize=4,elinewidth=1.3,zorder=3)
            if row["atoms"]==8:
                offset=(-8,9);ha="right"
            elif row["case"]=="GaN_wurtzite":
                offset=(7,11);ha="left"
            elif row["case"]=="LJ_Ar_conventional":
                offset=(7,-17);ha="left"
            else:
                offset=(7,7);ha="left"
            ax.annotate(LABELS[row["case"]],(row["atoms"],row["mean_seconds"]),
                xytext=offset,textcoords="offset points",ha=ha,fontsize=9)
        ax.set_xscale("log",base=2);ax.set_yscale("log")
        ax.set_xticks([1,2,4,8],["1","2","4","8"])
        ax.set_xlim(.83,10)
        ax.set_xlabel("Atoms in computational cell")
        ax.set_title(r"$F_1$" if kernel=="F1" else r"$F_2$")
        ax.grid(True,which="major",alpha=.18)
    axes[0].set_ylabel("Wall time (s)")
    means=[r["mean_seconds"] for r in summary]
    axes[0].set_ylim(min(means)/1.8,max(means)*1.9)
    fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cmap),ax=axes,label=r"$N_{\mathrm{IBZ}}$",ticks=[120,216],shrink=.85)
    handles=[Line2D([],[],marker="o",ls="",color="gray",markeredgecolor="black",label="Primitive cell"),
             Line2D([],[],marker="D",ls="",color="gray",markeredgecolor="black",label="Conventional cell")]
    axes[1].legend(handles=handles,loc="lower right",fontsize=9,frameon=False)
    subtitle="15×15×15 full grid · 40 physical CPU cores · mean ± SD, three repetitions"
    if not complete:
        subtitle="IN PROGRESS — "+subtitle
    fig.suptitle(subtitle,fontsize=10)
    stem="f1_f2_scaling" if complete else "f1_f2_scaling_partial"
    for ext in ("png","pdf","svg"):
        fig.savefig(out/f"{stem}.{ext}",dpi=300)
    plt.close(fig)
    print(f"Saved {stem}; complete={complete}",flush=True)

if __name__=="__main__":
    main()
