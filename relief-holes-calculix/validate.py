"""Check the CalculiX model with no relief holes against Heywood's formula for a finite-width
plate with a central hole, over d/W = 0.1 ... 0.5, plus a mesh study at d/W = 0.2.
    python validate.py      (~1 min)
"""
import json
from multiprocessing import Pool
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from kt import ReliefModel, run_case

plt.rcParams.update({"font.size": 9.5, "axes.spines.top": False, "axes.spines.right": False,
                     "savefig.dpi": 160, "figure.facecolor": "white"})
BLUE, ORANGE = "#0b6e8a", "#c2410c"

def heywood(dW):
    return (2 + (1 - dW) ** 3) / (1 - dW)          # Kt referred to gross stress

def kt_case(dW):
    return dW, run_case(ReliefModel(d=dW * 50.0))["kt_sx"]

def mesh_case(div):
    m = ReliefModel(h_hole=10.0 / div)
    r = run_case(m); return div, len(r["elems"]), r["kt_sx"]

if __name__ == "__main__":
    with Pool(4) as p:
        kts = p.map(kt_case, [0.1, 0.2, 0.3, 0.4, 0.5])
        mesh = p.map(mesh_case, [10, 20, 40, 80])
    rows = [dict(d_over_W=d, kt_ccx=round(k, 3), kt_heywood=round(heywood(d), 3),
                 diff_pct=round(100 * (k - heywood(d)) / heywood(d), 2)) for d, k in kts]
    mrows = [dict(elements_per_diameter=dv, elements=n, kt=round(k, 4)) for dv, n, k in mesh]
    for r in rows + mrows: print(r)
    json.dump(dict(kt_vs_heywood=rows, mesh_study_dW_0_2=mrows), open("figures/validation.json", "w"), indent=2)
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.5))
    dd = np.linspace(0.05, 0.55, 50)
    a.plot(dd, heywood(dd), color=ORANGE, label="Heywood formula")
    a.plot([r["d_over_W"] for r in rows], [r["kt_ccx"] for r in rows], "o", color=BLUE, label="CalculiX, CPS6")
    a.set_xlabel("Hole diameter / plate width"); a.set_ylabel("Kt (gross)"); a.set_title("Stress concentration factor")
    a.grid(alpha=.4); a.legend(frameon=False)
    b.semilogx([m["elements"] for m in mrows], [m["kt"] for m in mrows], "o-", color=BLUE, label="CalculiX")
    b.axhline(heywood(0.2), ls="--", color=ORANGE, label="Heywood")
    b.set_xlabel("Elements (quarter model)"); b.set_ylabel("Kt"); b.set_title("Mesh study, d/W = 0.2"); b.grid(alpha=.4, which="both"); b.legend(frameon=False)
    fig.tight_layout(); fig.savefig("figures/validation.png")
