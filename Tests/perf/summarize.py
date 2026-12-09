#!/usr/bin/env python3
"""Tabulate the runs made by perlmutter_phase1.sh.

    python3 Tests/perf/summarize.py <workdir>/runs

Each run directory is <arch>_<case>_<config>_<variant>/log with a TinyProfiler table; the
Evolve inclusive time is the metric. The variants are the revision labels given to the
driver (the first is the baseline) plus <baseline>_j16 on CPU. The fcompare logs
(<arch>_<case>_<config>_fcompare_<variant>.log) give the bitwise verdict against the
baseline.

When the runs include a size scan (-z, cases upw<NX>x<NY>x<NZ>), the table adds the
Evolve seconds per cell-step of every variant, and a second table compares the best CPU
configuration with the GPU node at each size. Cells come from remora.n_cell in the case's
inputs (<case>_<arch>.in), steps from the "Coarse STEP n ends." lines of the run's log;
multilevel cases get no cell-step figure. The GPU memory is the largest peak in-use size
of The_Arena (device memory in CUDA builds) over the ranks, from the arena report AMReX
prints at the end of a GPU run.
"""
import glob
import os
import re
import sys

SCAN_CASE = re.compile(r"upw\d+x\d+x\d+$")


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
    """(level-0 steps taken, peak in-use MiB of The_Arena on the busiest rank) from a log."""
    steps = 0
    mem = None
    arena = re.compile(r"\[The +Arena\] max space \(MB\) used +spread across MPI: "
                       r"\[(\d+) \.\.\. (\d+)\]")
    try:
        with open(log) as f:
            for line in f:
                if line.startswith("Coarse STEP") and "ends." in line:
                    steps += 1
                else:
                    m = arena.match(line)
                    if m:
                        mem = int(m.group(2))
    except OSError:
        pass
    return (steps or None), mem


def case_cells(runs, case, arch):
    """Cells of a single-level case from remora.n_cell in its inputs; None if multilevel."""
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
            if int(keys.get("amr.max_level", ["0"])[0]) > 0:
                return None
            nx, ny, nz = (int(v) for v in keys["remora.n_cell"][:3])
        except (KeyError, ValueError):
            return None
        return nx * ny * nz
    return None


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
    cells = {(arch, case): case_cells(runs, case, arch) for (arch, case, _) in rows}

    def fmt(x):
        return f"{x:9.2f}" if x is not None else f"{'--':>9}"

    def per_cell_step(arch, case, cfg, var):
        """Evolve seconds per cell and step of one run, or None."""
        t = rows.get((arch, case, cfg), {}).get(var)
        steps = extras.get((arch, case, cfg, var), (None, None))[0]
        n = cells.get((arch, case))
        return t / (n * steps) if t and steps and n else None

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
    if scan:
        for v in [base] + others:
            head += f" {v+' s/cs':>{max(9, len(v) + 5)}}"
    print(head)
    for (arch, case, cfg), t in rows.items():
        line = f"{arch:4} {case:{wc}} {cfg:7} {fmt(t.get(base))}"
        for v in others:
            ratio = (f"{t[v]/t[base]:7.2f}" if t.get(v) and t.get(base) else f"{'--':>7}")
            fcl = os.path.join(runs, f"{arch}_{case}_{cfg}_fcompare_{v}.log")
            line += f" {fmt(t.get(v))} {ratio} {verdict(fcl):>9}"
        if scan:
            for v in [base] + others:
                line += f" {fmt_e(per_cell_step(arch, case, cfg, v)):>{max(9, len(v) + 5)}}"
        print(line)
    if scan:
        scan_table(rows, extras, cells, base, others, per_cell_step, fmt, fmt_e)


def scan_table(rows, extras, cells, base, others, per_cell_step, fmt, fmt_e):
    """CPU node against GPU node for every single-level Upwelling case, smallest first."""
    cases = sorted({case for (_, case, _) in rows
                    if (SCAN_CASE.match(case) or case == "upwelling")
                    and (cells.get(("cpu", case)) or cells.get(("gpu", case)))},
                   key=lambda c: cells.get(("cpu", c)) or cells.get(("gpu", c)))
    gpu_vars = {v for (arch, case, _), t in rows.items() if arch == "gpu" and case in cases
                for v in t}
    revs = [v for v in [base] + others if v in gpu_vars] or [base] + others
    wc = max([10] + [len(c) for c in cases])
    for v in revs:
        print(f"\nsize scan, revision {v}: Evolve s; CPU = fastest of the CPU configurations")
        print(f"{'case':{wc}} {'Mcells':>8} {'steps':>5} {'CPU':>9} {'config':>7} {'GPU':>9}"
              f" {'CPU/GPU':>7} {'GPU s/cs':>9} {'GPU MiB':>8}")
        for case in cases:
            cpu = [(t[v], cfg) for (arch, c, cfg), t in rows.items()
                   if arch == "cpu" and c == case and t.get(v)]
            tc, best = min(cpu) if cpu else (None, "--")
            gpu = [(t[v], cfg) for (arch, c, cfg), t in rows.items()
                   if arch == "gpu" and c == case and t.get(v)]
            tg, gcfg = gpu[0] if gpu else (None, None)
            # CPU logs have no arena report, so mem stays None without a GPU run
            ext = extras.get(("gpu", case, gcfg, v)) if gpu else extras.get(("cpu", case, best, v))
            steps, mem = ext or (None, None)
            n = cells.get(("cpu", case)) or cells.get(("gpu", case))
            ratio = f"{tc/tg:7.2f}" if tc and tg else f"{'--':>7}"
            gcs = per_cell_step("gpu", case, gcfg, v) if gpu else None
            print(f"{case:{wc}} {n/1e6:8.1f} {steps if steps else '--':>5} {fmt(tc)} {best:>7}"
                  f" {fmt(tg)} {ratio} {fmt_e(gcs)} {mem if mem is not None else '--':>8}")


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else ".")
