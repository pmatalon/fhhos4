#!/usr/bin/env python3
"""The figures of the library's performance page (library/doc/performance.md), from a cluster round's results
(scripts/cluster/run.pbs): MPI weak and strong scaling (steps weak, strongnodes) and OpenMP strong and weak scaling on
one node (step omp), the degrees k = 0, 1, 2 side by side. Strong scaling: the speedup over each curve's first point
(its fewest cores), the dashed lines the ideal one.

Usage: plot_curves.py <output dir> <results dir>...
Each results directory: results/<tree>-<job> of a job (its weak/, strongnodes/, omp/); the points of a curve may come from
several jobs (run.pbs's PMIN: those of one node in a job of one node). Writes mpi_weak.svg, mpi_strong.svg and
openmp.svg. Needs matplotlib.
"""
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

from plot_scaling import parse_summary

DEGREES = {0: "#257de0", 1: "#f47230", 2: "#00b894"}  # the first three categorical slots: distinct in all pairs
INK, INK_2, GRID, IDEAL, SURFACE = "#191919", "#666666", "#e6e6e6", "#a3a3a3", "#ffffff"
PHASES = (("Setup", 2), ("Solve", 3))
CORES_PER_NODE = 128  # the MPI runs: one process per core of whole `par` nodes (run.pbs, CPUS)

plt.rcParams.update({
    "font.size": 9, "text.color": INK, "axes.labelcolor": INK_2, "axes.edgecolor": INK_2,
    "xtick.color": INK_2, "ytick.color": INK_2, "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "legend.frameon": False,
    "figure.facecolor": SURFACE, "axes.facecolor": SURFACE, "savefig.facecolor": SURFACE, "svg.fonttype": "none",
})


def cases(directories, step, pattern):
    """{match groups (ints): rows of parse_summary()} of the cases of a step, its directory names matching pattern, the
    rows of a case in several directories together."""
    found = {}
    for directory in directories:
        for summary in sorted((directory / step).glob("*/summary.txt")):
            m = re.fullmatch(pattern, summary.parent.name)
            if m:
                found.setdefault(tuple(int(g) for g in m.groups()), []).extend(parse_summary(summary))
    return found


def log2_x(ax, ticks):
    ax.set_xscale("log", base=2)
    ax.set_xticks(ticks, [f"{t // 1024}k" if t >= 1024 and t % 1024 == 0 else str(t) for t in ticks])
    ax.minorticks_off()


def log2_y(ax):
    """A speedup axis in powers of 2, as the cores: the ideal speedup is the diagonal."""
    ax.set_yscale("log", base=2)
    low, high = ax.get_ylim()
    ticks = [2.0 ** i for i in range(math.floor(math.log2(low)), math.floor(math.log2(high)) + 1)]
    ax.set_yticks(ticks, [f"{t:g}" for t in ticks])
    ax.set_ylim(low, high)
    ax.minorticks_off()


def line(ax, points, k, label=None):
    if points:
        x, y = zip(*sorted(points))
        ax.plot(x, y, "-", color=DEGREES[k], lw=2, marker="o", ms=5, mec=SURFACE, mew=1, label=label)


def speedup(ax, points, k, label):
    """Strong scaling: the speedup of the times over the first point (the fewest cores), and the ideal one dashed."""
    (x0, y0), *_ = sorted(points)
    xs = sorted(x for x, _ in points)
    line(ax, [(x, y0 / y) for x, y in points], k, label)
    ax.plot(xs, [x / x0 for x in xs], "--", color=IDEAL, lw=1, zorder=0)


def node_boundary(ax, cores_per_node):
    ax.axvline(cores_per_node, color=IDEAL, lw=0.8, zorder=0)
    ax.annotate("1 node", (cores_per_node, 1), xycoords=("data", "axes fraction"), xytext=(-3, -2),
                textcoords="offset points", ha="right", va="top", fontsize=7.5, color=INK_2)


def mpi_weak(directories, out):
    weak = cases(directories, "weak", r"k(\d)_p(\d+)_n(\d+)")
    if not weak:
        return False
    fig, axes = plt.subplots(1, 3, figsize=(11.5, 3.4), constrained_layout=True)
    processes = sorted({p for _, p, _ in weak})
    for ax, (phase, i) in zip(axes, PHASES + (("Iterations", 4),)):
        for k in DEGREES:
            points = [(p, rows[-1][i]) for (kk, p, _), rows in weak.items() if kk == k and rows]
            line(ax, points, k, f"k = {k}")
        log2_x(ax, processes)
        ax.set_ylim(0, None)
        ax.set_xlabel("MPI processes (one core each)")
        ax.set_ylabel(f"{phase} (s)" if i != 4 else "FCG iterations")
        ax.set_title(phase, loc="left", fontsize=10)
        if i != 4:
            node_boundary(ax, CORES_PER_NODE)
    axes[0].legend(fontsize=8, loc="upper left")
    fig.savefig(out, metadata={"Date": None})  # no date: the same figures give the same files
    plt.close(fig)
    return True


def mpi_strong(directories, out):
    strong = cases(directories, "strongnodes", r"k(\d)n(\d+)")
    if not strong:
        return False
    fig, axes = plt.subplots(1, 2, figsize=(8, 3.4), constrained_layout=True)
    processes = sorted({r[0] for rows in strong.values() for r in rows})
    for ax, (phase, i) in zip(axes, PHASES):
        for (k, n), rows in sorted(strong.items()):
            speedup(ax, [(r[0], r[i]) for r in rows], k, f"k = {k}, n = {n} (from {min(r[0] for r in rows)})")
        log2_x(ax, processes)
        log2_y(ax)
        ax.set_xlabel(f"MPI processes (one core each, {CORES_PER_NODE} per node)")
        node_boundary(ax, CORES_PER_NODE)
        ax.set_ylabel(f"{phase} speedup over the fewest processes")
        ax.set_title(phase, loc="left", fontsize=10)
    axes[0].legend(fontsize=8)
    fig.savefig(out, metadata={"Date": None})  # no date: the same figures give the same files
    plt.close(fig)
    return True


def openmp(directories, out):
    # The solver's threads in the directory's name (-solver-threads): the summary gives those of the assembly
    strong = cases(directories, "omp", r"strong_k(\d)n(\d+)_t(\d+)")
    weak = cases(directories, "omp", r"weak_k(\d)_t(\d+)_n(\d+)")
    if not strong:
        return False
    fig, axes = plt.subplots(2, 2, figsize=(8, 6.4), constrained_layout=True)
    threads = sorted({t for *_, t in strong})
    for col, (phase, i) in enumerate(PHASES):
        ax = axes[0][col]
        for k, n in sorted({(k, n) for k, n, _ in strong}):
            points = [(t, rows[-1][i]) for (kk, nn, t), rows in strong.items() if (kk, nn) == (k, n) and rows]
            speedup(ax, points, k, f"k = {k}, n = {n}")
        log2_x(ax, threads)
        log2_y(ax)
        ax.set_title(f"{phase}, strong scaling", loc="left", fontsize=10)
        ax.set_ylabel(f"{phase} speedup over 1 thread")
        ax = axes[1][col]
        for k in DEGREES:
            points = [(t, rows[-1][i]) for (kk, t, _), rows in weak.items() if kk == k and rows]
            line(ax, points, k, f"k = {k}")
        log2_x(ax, threads)
        ax.set_ylim(0, None)
        ax.set_title(f"{phase}, weak scaling", loc="left", fontsize=10)
        ax.set_ylabel(f"{phase} (s)")
        ax.set_xlabel("OpenMP threads (one process, one core each)")
    axes[0][0].legend(fontsize=8)
    axes[1][0].legend(fontsize=8, loc="upper left")
    fig.savefig(out, metadata={"Date": None})  # no date: the same figures give the same files
    plt.close(fig)
    return True


def main():
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    out = Path(sys.argv[1])
    out.mkdir(parents=True, exist_ok=True)
    directories = [Path(d) for d in sys.argv[2:]]
    for directory in directories:
        if not directory.is_dir():
            sys.exit(f"{directory}: not a directory")
    for name, plot in (("mpi_weak", mpi_weak), ("mpi_strong", mpi_strong), ("openmp", openmp)):
        if plot(directories, out / f"{name}.svg"):
            print(out / f"{name}.svg")


if __name__ == "__main__":
    main()
