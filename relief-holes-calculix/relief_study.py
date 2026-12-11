"""The design question: a plate needs a 10 mm hole, and the hole's stress concentration
(Kt about 3.2) limits its fatigue life. Can extra, smaller holes drilled on the load axis
either side of it lower the peak stress, and where should they go?

Sweeps relief-hole diameter da and spacing s (centre to centre), runs CalculiX for each,
and maps the peak von Mises stress anywhere in the plate (including the relief holes).
    python relief_study.py          (~5 min on 4 cores)
"""
import itertools, json
from multiprocessing import Pool
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from kt import ReliefModel, run_case

plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 160, "figure.facecolor": "white"})
D = 10.0
DA = np.round(np.arange(0.2, 1.01, 0.1) * D, 2)        # relief hole diameter, mm
S = np.round(np.arange(1.0, 3.01, 0.25) * D, 2)        # centre distance, mm
MIN_LIG = 0.1 * D                                      # metal left between the holes

def evaluate(args):
    da, s = args
    if s - D / 2 - da / 2 < MIN_LIG:
        return None
    r = run_case(ReliefModel(d=D, s=s, da=da))
    return dict(da=float(da), s=float(s), kt=r["kt"])

if __name__ == "__main__":
    base = run_case(ReliefModel(d=D))["kt"]
    with Pool(4) as p:
        rows = [r for r in p.map(evaluate, itertools.product(DA, S)) if r]
    best = min(rows, key=lambda r: r["kt"])
    summary = dict(kt_no_relief=base, best=best, reduction_pct=100 * (1 - best["kt"] / base),
                   fatigue_note="stress-life slope b ~ -0.1 for steel: life ratio ~ (1/(1-r))^(1/0.1)")
    print(json.dumps(summary, indent=2))
    json.dump(dict(summary=summary, cases=rows), open("figures/relief_study.json", "w"), indent=2)

    grid = np.full((DA.size, S.size), np.nan)
    for r in rows:
        grid[list(DA).index(r["da"]), list(S).index(r["s"])] = r["kt"]
    fig = plt.figure(figsize=(11, 4.2)); gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.05])
    a = fig.add_subplot(gs[0])
    pc = a.pcolormesh(S / D, DA / D, 100 * (1 - grid / base), cmap="RdBu", vmin=-20, vmax=20, shading="nearest")
    a.plot(best["s"] / D, best["da"] / D, "k*", ms=14)
    a.set_xlabel("Relief-hole spacing s / d"); a.set_ylabel("Relief-hole diameter da / d")
    a.set_title("Peak-stress reduction (%); blank = holes too close"); fig.colorbar(pc, ax=a, shrink=0.85)
    b = fig.add_subplot(gs[1])
    r0 = run_case(ReliefModel(d=D)); r1 = run_case(ReliefModel(d=D, s=best["s"], da=best["da"]))
    lv = np.linspace(0, base, 31)
    for rr, sign in ((r0, -1), (r1, 1)):
        tri = mtri.Triangulation(rr["nodes"][:, 0], sign * rr["nodes"][:, 1], rr["elems"][:, :3])
        cf = b.tricontourf(tri, rr["vm"] / 100.0, lv, cmap="inferno", extend="max")
    b.set_xlim(0, 45); b.set_aspect("equal"); b.axhline(0, color="w", lw=0.8)
    b.text(44, -23, f"no relief holes: Kt = {base:.2f}", color="w", ha="right", fontsize=9)
    b.text(44, 21, f"with relief holes: Kt = {best['kt']:.2f}", color="w", ha="right", fontsize=9)
    b.set_xlabel("x (mm), load along x"); b.set_ylabel("y (mm)")
    b.set_title("σ_vm / σ_nominal around the hole (quarter models, mirrored)")
    fig.colorbar(cf, ax=b, shrink=0.85)
    fig.tight_layout(); fig.savefig("figures/relief_study.png")
