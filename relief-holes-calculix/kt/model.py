"""Quarter-symmetry plate in tension with a central hole and optional stress-relief holes on
the loading axis, meshed with gmsh and solved with CalculiX (ccx).

Geometry (full plate): width W, length 2*Lh, main hole diameter d at the centre, two relief
holes of diameter da centred on the load axis at +/- s from the centre. Only the quarter
x >= 0, y >= 0 is modelled, with symmetry on x = 0 and y = 0.
Elements: CPS6 (6-node plane-stress triangles). Load: uniform tension sigma0 on x = Lh.
"""
from dataclasses import dataclass
import os, re, subprocess, tempfile
import numpy as np
import gmsh


@dataclass
class ReliefModel:
    W: float = 50.0          # mm plate width
    Lh: float = 100.0        # mm half-length
    d: float = 10.0          # mm main hole diameter
    t: float = 1.0           # mm thickness
    E: float = 210e3         # MPa
    nu: float = 0.3
    sigma0: float = 100.0    # MPa remote (gross) stress
    s: float = 0.0           # relief-hole centre distance from main-hole centre (0 = none)
    da: float = 0.0          # relief-hole diameter
    h_hole: float = None     # element size on hole edges (default d/40)
    h_far: float = None      # element size far away (default W/10)

    def mesh(self):
        h_hole = self.h_hole or self.d / 40; h_far = self.h_far or self.W / 10
        gmsh.initialize(); gmsh.option.setNumber("General.Terminal", 0); gmsh.model.add("q")
        occ = gmsh.model.occ
        plate = occ.addRectangle(0, 0, 0, self.Lh, self.W / 2)
        cut = [(2, occ.addDisk(0, 0, 0, self.d / 2, self.d / 2))]
        if self.s > 0 and self.da > 0:
            cut.append((2, occ.addDisk(self.s, 0, 0, self.da / 2, self.da / 2)))
        occ.cut([(2, plate)], cut); occ.synchronize()
        holes = []
        for _, c in gmsh.model.getEntities(1):
            x0, y0, _, x1, y1, _ = gmsh.model.getBoundingBox(1, c)
            straight = (np.isclose(y0, y1) or np.isclose(x0, x1))
            if not straight:
                holes.append(c)
        f = gmsh.model.mesh.field
        dist = f.add("Distance"); f.setNumbers(dist, "CurvesList", holes); f.setNumber(dist, "Sampling", 300)
        th = f.add("Threshold"); f.setNumber(th, "InField", dist)
        f.setNumber(th, "SizeMin", h_hole); f.setNumber(th, "SizeMax", h_far)
        f.setNumber(th, "DistMin", 0.05 * self.d); f.setNumber(th, "DistMax", 2.5 * self.d)
        f.setAsBackgroundMesh(th)
        for k in ("MeshSizeExtendFromBoundary", "MeshSizeFromPoints", "MeshSizeFromCurvature"):
            gmsh.option.setNumber(f"Mesh.{k}", 0)
        gmsh.model.mesh.generate(2); gmsh.model.mesh.setOrder(2)
        tags, xyz, _ = gmsh.model.mesh.getNodes()
        nodes = xyz.reshape(-1, 3)[:, :2]; idx = {t: i for i, t in enumerate(tags)}
        et, _, en = gmsh.model.mesh.getElements(2)
        conn = np.vectorize(idx.get)(en[list(et).index(9)].reshape(-1, 6))
        gmsh.finalize()
        used = np.unique(conn); remap = -np.ones(len(nodes), int); remap[used] = np.arange(len(used))
        return nodes[used], remap[conn]

    def write_inp(self, path, nodes, elems):
        """CalculiX input. Node and element numbers start at 1."""
        L = []
        L.append("*HEADING\nQuarter plate with hole(s) in tension")
        L.append("*NODE, NSET=NALL")
        L += [f"{i+1}, {x:.9g}, {y:.9g}, 0" for i, (x, y) in enumerate(nodes)]
        L.append("*ELEMENT, TYPE=CPS6, ELSET=EALL")
        # gmsh T6 order (corners, then mid-sides 0-1, 1-2, 2-0) matches CalculiX/Abaqus CPS6
        L += [f"{k+1}, " + ", ".join(str(n + 1) for n in e) for k, e in enumerate(elems)]
        def nset(name, ids):
            L.append(f"*NSET, NSET={name}")
            ids = [i + 1 for i in ids]
            L.extend(", ".join(map(str, ids[j:j + 12])) for j in range(0, len(ids), 12))
        x0 = np.where(np.isclose(nodes[:, 0], 0))[0]
        y0 = np.where(np.isclose(nodes[:, 1], 0))[0]
        right = np.where(np.isclose(nodes[:, 0], self.Lh))[0]
        nset("XSYM", x0); nset("YSYM", y0)
        L.append("*MATERIAL, NAME=STEEL\n*ELASTIC\n" + f"{self.E:g}, {self.nu:g}")
        L.append(f"*SOLID SECTION, ELSET=EALL, MATERIAL=STEEL\n{self.t:g}")
        L.append("*STEP\n*STATIC")
        L.append("*BOUNDARY\nXSYM, 1, 1\nYSYM, 2, 2")
        # consistent nodal forces for a uniform traction on the quadratic edge x = Lh
        f = _edge_forces(nodes, elems, set(right.tolist()), self.sigma0 * self.t)
        L.append("*CLOAD")
        L += [f"{n + 1}, 1, {fx:.9g}" for n, fx in f.items()]
        L.append("*NODE FILE\nU, S")
        L.append("*END STEP")
        open(path, "w").write("\n".join(L) + "\n")


def _edge_forces(nodes, elems, ids, q):
    f = {}
    for e in elems:
        for a, b, m in ((e[0], e[1], e[3]), (e[1], e[2], e[4]), (e[2], e[0], e[5])):
            if a in ids and b in ids and m in ids:
                Ls = np.linalg.norm(nodes[a] - nodes[b])
                for n, w in ((a, 1 / 6), (b, 1 / 6), (m, 2 / 3)):
                    f[n] = f.get(n, 0.0) + q * Ls * w
    return f


def read_frd_stress(path, n_nodes):
    """Nodal stresses (SXX, SYY, SZZ, SXY, SYZ, SZX) from a CalculiX .frd file."""
    S = np.zeros((n_nodes, 6)); inside = False
    with open(path) as fh:
        for line in fh:
            if line.startswith(" -4  STRESS"):
                inside = True; continue
            if inside:
                if line.startswith(" -3"):
                    break
                if line.startswith(" -1"):
                    nid = int(line[3:13])
                    vals = [float(line[13 + 12 * k: 25 + 12 * k]) for k in range(6)]
                    S[nid - 1] = vals
    return S


def run_case(model, workdir=None, keep=False):
    """Mesh, solve with ccx, and return dict with nodes, elems, von Mises and Kt."""
    nodes, elems = model.mesh()
    wd = workdir or tempfile.mkdtemp(prefix="ccx_")
    os.makedirs(wd, exist_ok=True)
    inp = os.path.join(wd, "plate.inp")
    model.write_inp(inp, nodes, elems)
    r = subprocess.run(["ccx", "-i", "plate"], cwd=wd, capture_output=True, text=True,
                       env={**os.environ, "OMP_NUM_THREADS": "1"})
    if r.returncode != 0 or "error" in r.stdout.lower():
        raise RuntimeError(r.stdout[-2000:])
    S = read_frd_stress(os.path.join(wd, "plate.frd"), len(nodes))
    sx, sy, sz, txy = S[:, 0], S[:, 1], S[:, 2], S[:, 3]
    vm = np.sqrt(0.5 * ((sx - sy) ** 2 + (sy - sz) ** 2 + (sz - sx) ** 2) + 3 * txy ** 2)
    if not keep and workdir is None:
        import shutil; shutil.rmtree(wd)
    return dict(nodes=nodes, elems=elems, vm=vm, sx=sx, kt=float(vm.max() / model.sigma0),
                kt_sx=float(sx.max() / model.sigma0))
