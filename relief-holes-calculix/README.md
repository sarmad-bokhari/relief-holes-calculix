# Stress-Relief Holes: lowering stress concentration with CalculiX

A hole in a loaded plate concentrates stress about three times, and that peak sets the part's fatigue life. A counter-intuitive fix is to **drill more holes**: small relief holes on the load line either side of the main hole smooth the flow of stress around it. This project uses **CalculiX** (open-source FEA) to find out how much this helps and where the relief holes should go.

![Peak-stress reduction map and stress fields](figures/relief_study.png)

**Result:** two relief holes of **0.9 d** diameter, centred **1.25 d** from the main hole (3 mm of metal between them), cut the peak stress by **17 %** (Kt 3.14 → 2.62). For steel, where fatigue life scales roughly with stress to the power −10, that is a several-fold life increase on paper. Small relief holes (below 0.4 d) do almost nothing, and the benefit fades as they move away.

## The engineering problem

| | |
|---|---|
| Plate | 50 mm wide, 200 mm long, steel (E = 210 GPa, ν = 0.3) |
| Main hole | d = 10 mm at the centre (d/W = 0.2) |
| Load | Uniform tension, 100 MPa gross |
| Relief holes | Two, on the load axis, diameter 0.2 d to 1.0 d, centre spacing 1.0 d to 3.0 d |
| Constraint | At least 0.1 d of metal between relief hole and main hole |
| Measure | Peak von Mises stress anywhere in the plate ÷ nominal stress (so a relief hole that becomes the new hot spot is counted) |

## Method

* Quarter model with symmetry on both axes; gmsh mesh refined around every hole (element size d/40 on the hole edges)
* CalculiX `ccx` 2.21, CPS6 6-node plane-stress triangles, linear static step; input deck written by `kt/model.py`
* Uniform tension applied as consistent nodal forces on the quadratic end edge
* Nodal stresses read back from the `.frd` result file
* 79 geometrically valid cases, run 4 at a time

## Validation

### Kt vs Heywood's formula (no relief holes)

| d / W | Kt (σ_xx), CalculiX | Kt, Heywood | Difference |
|---:|---:|---:|---:|
| 0.1 | 3.055 | 3.032 | 0.8 % |
| 0.2 | 3.162 | 3.140 | 0.7 % |
| 0.3 | 3.380 | 3.347 | 1.0 % |
| 0.4 | 3.751 | 3.693 | 1.6 % |
| 0.5 | 4.349 | 4.250 | 2.3 % |

Heywood's formula is an empirical fit, so agreement within 1 to 2 % is the expected level. The same geometry in my own Python T6 solver (Project 2, *Lightweight Bracket*) gives a von Mises Kt within 0.5 % of CalculiX (3.152 vs 3.139).

### Mesh study (d/W = 0.2)

| Hole-edge element size | Elements | Kt |
|---:|---:|---:|
| d/10 | 1,522 | 3.109 |
| d/20 | 3,401 | 3.153 |
| d/40 | 8,049 | 3.162 |
| d/80 | 21,196 | 3.165 |

The design study uses d/40: within 0.1 % of the finest mesh.

![Validation](figures/validation.png)

## Limitations

* Uniaxial tension only: relief holes on the load axis help under tension along that axis, but can hurt under biaxial or shear loading
* Linear elastic, 2D plane stress
* The fatigue gain is indicative; a real assessment needs the material's S-N curve, notch sensitivity and surface finish

## Run it

Needs CalculiX (`ccx` on the PATH; on Ubuntu or WSL: `sudo apt install calculix-ccx`).

```bash
pip install -r requirements.txt
python validate.py        # Heywood and mesh checks (~1 min)
python relief_study.py    # 79-case sweep and figure (~2 min on 4 cores)
```

## Project structure

```
kt/model.py        geometry, gmsh mesh, CalculiX deck writer, .frd reader, run_case()
validate.py        Kt vs Heywood, mesh study
relief_study.py    relief-hole sweep and figures
```

## About

Mechanical engineer working in FEA (CalculiX, Python), CFD and numerical simulation. I take on stress analysis projects. Contact: [Fiver Link](https://www.fiverr.com/sarmadbokhari)
