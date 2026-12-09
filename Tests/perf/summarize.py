#!/usr/bin/env python3
"""Tabulate the runs made by perlmutter_phase1.sh.

    python3 Tests/perf/summarize.py <workdir>/runs

Each run directory is <arch>_<case>_<config>_<variant>/log with a TinyProfiler table; the
Evolve inclusive time is the metric. The variants are the revision labels given to the
driver (the first is the baseline) plus <baseline>_j16 on CPU. The fcompare logs
(<arch>_<case>_<config>_fcompare_<variant>.log) give the bitwise verdict against the
baseline.

When the runs include a size scan (-z, cases upw<NX>x<NY>x<NZ>), the table adds the
seconds per cell-step of every variant, and a second table per revision compares the best
CPU configuration with the GPU node at each size. These figures leave out the last
plotfile write, which REMORA makes inside Evolve: they subtract one call's share of the
inclusive REMORA::WritePlotFile() time (its total over its calls, which are the plotfile at
initialization, outside Evolve, and the last one, of the same size). Cells come from
remora.n_cell in the case's inputs (<case>_<arch>.in), steps from the "Coarse STEP n
ends." lines of the run's log; a run with fewer steps than remora.max_step, or with no
TinyProfiler table, is flagged. Multilevel cases get no cell-step figure. The GPU memory
is the largest peak in-use size of The_Arena (device memory in CUDA builds) over the
ranks, from the arena report AMReX prints at the end of a GPU run.
"""
import glob
import os
import re
import sys

SCAN_CASE = re.compile(r"upw(\d+)x(\d+)x(\d+)$")
TILE_SPEC = re.compile(r"(j\d+|i\d+|\d+x\d+|none)$")


def evolve_time(log):
    """Evolve time from the inclusive TinyProfiler table; failing that, the run's total."""
    t = None
    total = None
    incl = False
    try:
        with open(log) as f:
            for line in f:
                if "Incl. Min" in line:          # TinyProfiler prints the exclusive table first
                    incl = True
                elif incl and t is None and line.startswith("REMORA::Evolve()"):
                    t = float(line.split()[-2])  # first row only: GPU builds add a memory table after
                elif "TinyProfiler total time" in line:
                    total = float(line.split()[-1])
    except (OSError, ValueError):
        pass
    if t is None and total is not None:
        print(f"note: {log}: no inclusive Evolve line, using the TinyProfiler total")
        t = total
    return t


def log_extras(log):
    """Level-0 steps taken, peak in-use MiB of The_Arena on the busiest rank, and the
    inclusive REMORA::WritePlotFile() time and call count, from a log."""
    ext = {"steps": 0, "mem": None, "plot": None, "plot_calls": None}
    arena = re.compile(r"\[The +Arena\] max space \(MB\) used +spread across MPI: "
                       r"\[(\d+) \.\.\. (\d+)\]")
    incl = False
    try:
        with open(log) as f:
            for line in f:
                if line.startswith("Coarse STEP") and "ends." in line:
                    ext["steps"] += 1
                elif "Incl. Min" in line:
                    incl = True
                elif incl and ext["plot"] is None and line.startswith("REMORA::WritePlotFile()"):
                    parts = line.split()
                    ext["plot"], ext["plot_calls"] = float(parts[-2]), int(parts[1])
                else:
                    m = arena.match(line)
                    if m:
                        ext["mem"] = int(m.group(2))
    except (OSError, ValueError):
        pass
    return ext


def case_inputs(runs, case, arch):
    """(cells, max_step) of a case from its inputs; cells is None for a multilevel case."""
    for name in (f"{case}_{arch}.in", f"{case}.in"):
        path = os.path.join(runs, name)
        if not os.path.exists(path):
            continue
        keys = {}
        for line in open(path):
            parts = line.split("#")[0].split("=")
            if len(parts) == 2:
                keys[parts[0].strip()] = parts[1].split()
        try:
            nstep = int(keys["remora.max_step"][0])
        except (KeyError, ValueError, IndexError):
            nstep = None
        try:
            if int(keys.get("amr.max_level", ["0"])[0]) > 0:
                return None, nstep
            nx, ny, nz = (int(v) for v in keys["remora.n_cell"][:3])
        except (KeyError, ValueError):
            return None, nstep
        return nx * ny * nz, nstep
    return None, None


def main(runs):
    rows = {}
    extras = {}
    variants = []
    for d in sorted(glob.glob(os.path.join(runs, "*_*_*_*"))):
        m = re.match(r"(cpu|gpu)_([A-Za-z0-9]+)_([A-Za-z0-9]+)_(\w+)$", os.path.basename(d))
        if not m or not os.path.exists(os.path.join(d, "log")):
            continue
        arch, case, cfg, var = m.groups()
        if var.endswith("_nsys"):   # profiled runs (-N) are slowed by the profiler
            continue
        rows.setdefault((arch, case, cfg), {})[var] = evolve_time(os.path.join(d, "log"))
        extras[(arch, case, cfg, var)] = log_extras(os.path.join(d, "log"))
        if var not in variants:
            variants.append(var)
    if not rows:
        print("no runs found under", runs)
        return
    # the baseline is the variant that has a fcompare log for every other one
    base = next((v for v in variants
                 if glob.glob(os.path.join(runs, f"*_fcompare_*.log")) and
                 not glob.glob(os.path.join(runs, f"*_fcompare_{v}.log"))), variants[0])
    others = [v for v in variants if v != base]
    scan = any(SCAN_CASE.match(case) for (_, case, _) in rows)
    info = {(arch, case): case_inputs(runs, case, arch) for (arch, case, _) in rows}

    def fmt(x):
        return f"{x:9.2f}" if x is not None else f"{'--':>9}"

    def fmt_e(x):
        return f"{x:9.2e}" if x is not None else f"{'--':>9}"

    def verdict(fcl):
        # IDENTICAL, the largest relative difference fcompare reported, or DIFFER when the
        # log has no table (a run that did not finish).
        if not os.path.exists(fcl):
            return "-"
        text = open(fcl).read()
        if "AGREE" in text:
            return "IDENTICAL"
        worst = None
        for ln in text.splitlines():
            parts = ln.split()
            if len(parts) == 3 and parts[0] != "level":
                try:
                    rel = float(parts[2])
                except ValueError:
                    continue
                worst = rel if worst is None else max(worst, rel)
        return f"{worst:.1e}" if worst is not None else "DIFFER"

    wc = max([10] + [len(case) for (_, case, _) in rows])
    head = f"{'arch':4} {'case':{wc}} {'config':7} {base:>9}"
    for v in others:
        head += f" {v:>9} {'/'+base:>7} {'bitwise':>9}"
    order = list(rows)
    if scan:
        for v in [base] + others:
            head += f" {v+' s/cs-plt':>{max(9, len(v) + 9)}}"
        # sizes in numerical order within each architecture
        first = {k: i for i, k in enumerate(order)}
        order.sort(key=lambda k: (k[0], size_key(k[1], info.get((k[0], k[1]))), first[k]))
    print(head)
    run = Runs(rows, extras, info)
    for (arch, case, cfg) in order:
        t = rows[(arch, case, cfg)]
        line = f"{arch:4} {case:{wc}} {cfg:7} {fmt(t.get(base))}"
        for v in others:
            ratio = (f"{t[v]/t[base]:7.2f}" if t.get(v) and t.get(base) else f"{'--':>7}")
            fcl = os.path.join(runs, f"{arch}_{case}_{cfg}_fcompare_{v}.log")
            line += f" {fmt(t.get(v))} {ratio} {verdict(fcl):>9}"
        if scan:
            for v in [base] + others:
                line += f" {fmt_e(run.per_cell_step(arch, case, cfg, v)):>{max(9, len(v) + 9)}}"
        print(line)
    if scan:
        print("s/cs-plt: Evolve seconds per cell and step, less the last plotfile write")
        revs = [v for v in [base] + others
                if not any(v == f"{l}_{s}" for l in variants if l != v
                           for s in [v[len(l) + 1:]] if TILE_SPEC.match(s))]
        scan_table(run, revs, info, fmt, fmt_e)


def size_key(case, inp):
    """Sort key putting cases in order of cell count, then of NX, NY, NZ."""
    m = SCAN_CASE.match(case)
    if m:
        nx, ny, nz = (int(g) for g in m.groups())
        return (0, nx * ny * nz, nx, ny, nz, case)
    cells = inp[0] if inp and inp[0] else 0
    return (0, cells, 0, 0, 0, case) if cells else (1, 0, 0, 0, 0, case)


class Runs:
    """Run times with the last plotfile write taken out, and each run's state."""

    def __init__(self, rows, extras, info):
        self.rows, self.extras, self.info = rows, extras, info

    def net(self, arch, case, cfg, var):
        """Evolve less one WritePlotFile() call; the full Evolve when the region is absent."""
        t = self.rows.get((arch, case, cfg), {}).get(var)
        ext = self.extras.get((arch, case, cfg, var))
        if t is None or not ext:
            return None
        if ext["plot"] is not None and ext["plot_calls"]:
            t -= ext["plot"] / ext["plot_calls"]
        return t

    def state(self, arch, case, cfg, var):
        """None for a complete run, else a description of what went wrong."""
        if (arch, case, cfg) not in self.rows or var not in self.rows[(arch, case, cfg)]:
            return "missing"
        if self.rows[(arch, case, cfg)][var] is None:
            return "failed, no TinyProfiler table"
        steps = self.extras[(arch, case, cfg, var)]["steps"]
        nstep = self.info.get((arch, case), (None, None))[1]
        if nstep and steps < nstep:
            return f"stopped after {steps} of {nstep} steps"
        return None

    def per_cell_step(self, arch, case, cfg, var):
        """Evolve seconds per cell and step less the last plotfile write, or None."""
        t = self.net(arch, case, cfg, var)
        steps = self.extras.get((arch, case, cfg, var), {}).get("steps")
        n = self.info.get((arch, case), (None, None))[0]
        return t / (n * steps) if t and steps and n else None


def scan_table(run, revs, info, fmt, fmt_e):
    """CPU node against GPU node for every single-level Upwelling case, smallest first."""
    rows = run.rows

    def cells(c):
        return (info.get(("cpu", c)) or (None,))[0] or (info.get(("gpu", c)) or (None,))[0]

    cases = sorted({case for (_, case, _) in rows
                    if (SCAN_CASE.match(case) or case == "upwelling") and cells(case)},
                   key=lambda c: size_key(c, (cells(c), None)))
    wc = max([10] + [len(c) for c in cases])
    for v in revs:
        print(f"\nsize scan, revision {v}: Evolve s less the last plotfile write; "
              "CPU = fastest of the CPU configurations")
        print(f"{'case':{wc}} {'Mcells':>8} {'steps':>5} {'CPU-plt':>9} {'config':>7}"
              f" {'GPU-plt':>9} {'CPU/GPU':>7} {'GPU s/cs-plt':>12} {'GPU MiB':>8}")
        notes = []
        for case in cases:
            cfgs = [cfg for (arch, c, cfg) in rows if arch == "cpu" and c == case]
            cpu, bad = [], []
            for cfg in cfgs:
                st = run.state("cpu", case, cfg, v)
                if st is None:
                    cpu.append((run.net("cpu", case, cfg, v), cfg))
                elif st != "missing":
                    bad.append(cfg)
                    notes.append(f"! cpu {case} {cfg} {v}: {st}")
            tc, best = min(cpu) if cpu else (None, "--")
            if bad:
                best += "!"
            gcfg = next((cfg for (arch, c, cfg) in rows if arch == "gpu" and c == case), None)
            gst = run.state("gpu", case, gcfg, v) if gcfg else "missing"
            tg = run.net("gpu", case, gcfg, v) if gst is None else None
            if gst not in (None, "missing"):
                notes.append(f"! gpu {case} {gcfg} {v}: {gst}")
            ext = run.extras.get(("gpu", case, gcfg, v)) if gcfg else None
            if ext is None and cpu:
                ext = run.extras.get(("cpu", case, best.rstrip("!"), v))
            steps = ext["steps"] if ext else None
            mem = ext["mem"] if ext else None
            ratio = f"{tc/tg:7.2f}" if tc and tg else f"{'--':>7}"
            gcs = run.per_cell_step("gpu", case, gcfg, v) if tg else None
            gpu_col = fmt(tg) if gst in (None, "missing") else f"{'failed':>9}"
            print(f"{case:{wc}} {cells(case)/1e6:8.1f} {steps if steps else '--':>5} {fmt(tc)}"
                  f" {best:>7} {gpu_col} {ratio} {fmt_e(gcs):>12}"
                  f" {mem if mem is not None else '--':>8}")
        for n in notes:
            print(n)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
