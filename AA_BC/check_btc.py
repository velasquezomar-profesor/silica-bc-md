#!/usr/bin/env python3
"""Comprobacion estructural de un BTC (cation bencetonio) + Cl- en agua (AA_BC/btc_agua).

Usa solo el soluto (md.xtc se guarda sin agua) y la topologia de md.tpr para los enlaces.
Para cada fotograma calcula Rg y dimension maxima del BTC (atomos pesados), el enlace mas largo
del BTC (debe ser < 0.2 nm si la molecula esta intacta) y la distancia N+...Cl-.

Uso:  python3 -I check_btc.py --tpr md.tpr --xtc md.xtc [--begin 5000] [--out check_btc.csv]
"""
import argparse
import sys

import numpy as np
import MDAnalysis as mda
from MDAnalysis.lib.distances import distance_array, calc_bonds

ap = argparse.ArgumentParser()
ap.add_argument("--tpr", required=True)
ap.add_argument("--xtc", required=True)
ap.add_argument("--begin", type=float, default=0.0, help="ps desde donde promediar")
ap.add_argument("--out", default="check_btc.csv")
a = ap.parse_args()

full = mda.Universe(a.tpr)
solu = full.select_atoms("not resname WAT SOL HOH")
if len(solu) == 0:
    sys.exit("no hay soluto")
u = mda.Merge(solu)
u.load_new(a.xtc)
btc = u.select_atoms("resname BTC")
cl = u.select_atoms("resname Cl* CL*")
if len(btc) == 0 or len(cl) != 1:
    sys.exit(f"se esperaba 1 BTC y 1 Cl-: BTC={len(btc)}, Cl={len(cl)}")
heavy = btc.select_atoms("not name H*")
nit = btc.select_atoms("name N1")
bonds = np.array([[b.atoms[0].index, b.atoms[1].index] for b in btc.bonds])
if len(bonds) == 0:
    sys.exit("la topologia no trae enlaces")

rows = []
for ts in u.trajectory:
    if ts.time < a.begin:
        continue
    box = ts.dimensions
    # molecula entera: desenvolver respecto al primer atomo
    p = btc.positions.copy()
    ref = p[0]
    d = p - ref
    d -= box[:3] * np.round(d / box[:3])
    p = ref + d
    idx = {at.index: i for i, at in enumerate(btc.atoms)}
    hp = np.array([p[idx[i]] for i in heavy.indices])
    c = hp.mean(axis=0)
    rg = np.sqrt(((hp - c) ** 2).sum(axis=1).mean())
    dmax = distance_array(hp, hp).max()
    bl = np.linalg.norm(p[[idx[i] for i in bonds[:, 0]]] - p[[idx[i] for i in bonds[:, 1]]], axis=1)
    dn = calc_bonds(nit.positions[0], cl.positions[0], box=box)
    dmin = distance_array(cl.positions, p, box=box).min()
    rows.append((ts.time, rg / 10, dmax / 10, bl.max() / 10, dn / 10, dmin / 10))

arr = np.array(rows)
np.savetxt(a.out, arr, delimiter=",", header="t_ps,Rg_nm,Dmax_nm,enlace_max_nm,d_N_Cl_nm,d_Cl_BTC_min_nm", comments="")
t0, t1 = arr[0, 0] / 1000, arr[-1, 0] / 1000
print(f"{len(arr)} fotogramas ({t0:.1f}-{t1:.1f} ns), BTC {len(btc)} atomos ({len(heavy)} pesados), {len(bonds)} enlaces")
for k, nom in enumerate(["Rg (nm)", "Dmax (nm)", "enlace mas largo (nm)", "d(N+, Cl-) (nm)", "Cl- a atomo mas cercano (nm)"], start=1):
    v = arr[:, k]
    print(f"  {nom:30s} media {v.mean():.3f}  sd {v.std():.3f}  min {v.min():.3f}  max {v.max():.3f}")
print(f"  enlace mas largo en todo el tramo: {arr[:,3].max():.3f} nm -> {'INTEGRO' if arr[:,3].max() < 0.2 else 'REVISAR: enlace roto o estirado'}")
print(f"  fotogramas con Cl- a < 0.4 nm de algun atomo del BTC: {100*(arr[:,5] < 0.4).mean():.1f} %")
print(f"CSV: {a.out}")
