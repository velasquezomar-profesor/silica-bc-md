#!/usr/bin/env python3
"""Un BTC (Martini 3, mapeo v2 de 11 cuentas) + 1 Cl- en agua W, para validar el modelo grueso contra la referencia atomistica.

Escribe en --out: btc.itp, system.gro, topol.top, em.mdp, md.mdp. Los parametros de enlaces y angulos salen de las
distribuciones de AA_BC/mapeo_btc.py --mapeo v2 (valores de partida, k limitado a 17000 kJ/mol/nm2 en enlaces); los anillos
usan las restricciones de BENZ de Martini 3 (0.290 nm), porque el centro de masa de pares de atomos da 0.22 nm.
Tipos de cuenta de partida: cola C1, anillos TC5, etoxi SN3ar (como el glime DXE), amonio Q2 (como TMA y la cabeza del CTAB).

Uso:  python3 build_btc_cg.py --ff ../../ff --ini btc_M3v2_cg.gro --out base [--T1 C1 --T2 C1 --Q Q2 --E SN3ar --ring TC5 --ringlen 0.29 --ns 200]
"""
import argparse
import os
import shutil

import numpy as np

# cuenta: (atomo del anillo/cadena, masa Martini por tamano)
MASA = {"R": 72.0, "S": 54.0, "T": 36.0}


def tam(t):
    return "T" if t.startswith("T") else "S" if t.startswith("S") else "R"


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ff", required=True, help="carpeta con martini_v3.0.0*.itp")
    ap.add_argument("--ini", required=True, help="btc_M3v2_cg.gro (11 cuentas, de mapeo_btc.py --mapeo v2)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--T1", default="C1")
    ap.add_argument("--T2", default="C1")
    ap.add_argument("--ring", default="TC5", help="tipo de las 6 cuentas de anillo")
    ap.add_argument("--E", default="SN3ar", help="tipo de E1 y E2")
    ap.add_argument("--Q", default="Q2")
    ap.add_argument("--ringlen", type=float, default=0.290, help="restriccion entre cuentas de anillo (nm)")
    ap.add_argument("--kmax", type=float, default=17000.0)
    ap.add_argument("--T", type=float, default=298.0)
    ap.add_argument("--ns", type=float, default=200.0)
    ap.add_argument("--dt", type=float, default=0.020)
    ap.add_argument("--seed", type=int, default=1)
    a = ap.parse_args()

    names = ["T1", "T2", "A1", "A2", "A3", "E1", "E2", "Q", "B1", "B2", "B3"]
    tipos = {"T1": a.T1, "T2": a.T2, "A1": a.ring, "A2": a.ring, "A3": a.ring, "E1": a.E, "E2": a.E, "Q": a.Q,
             "B1": a.ring, "B2": a.ring, "B3": a.ring}
    carga = {n: 0.0 for n in names}
    carga["Q"] = 1.0
    ix = {n: i + 1 for i, n in enumerate(names)}
    # enlaces flexibles (media nm, k de la inversion de Boltzmann limitado) y angulos (grados, k) de mapeo_btc.py --mapeo v2
    bonds = [("T1", "T2", 0.329, 17000), ("T2", "A1", 0.246, 17000), ("A2", "E1", 0.279, 7674), ("E1", "E2", 0.299, 4995),
             ("E2", "Q", 0.278, 11867), ("Q", "B1", 0.289, 6498)]
    rings = [("A1", "A2"), ("A2", "A3"), ("A3", "A1"), ("B1", "B2"), ("B2", "B3"), ("B3", "B1")]
    angles = [("T1", "T2", "A1", 84.2, 471), ("T2", "A1", "A2", 165.0, 1385), ("T2", "A1", "A3", 104.6, 1999),
              ("A1", "A2", "E1", 164.5, 76), ("A3", "A2", "E1", 107.0, 57), ("A2", "E1", "E2", 124.8, 32),
              ("E1", "E2", "Q", 118.9, 26), ("E2", "Q", "B1", 112.7, 16), ("Q", "B1", "B2", 149.0, 152), ("Q", "B1", "B3", 102.5, 142)]
    os.makedirs(a.out, exist_ok=True)

    L = ["; BTC (benzetonio), Martini 3, mapeo v2 de 11 cuentas; parametros de partida de la referencia atomistica",
         "[ moleculetype ]", "BTC 1", "", "[ atoms ]"]
    for n in names:
        L.append(f"{ix[n]} {tipos[n]} 1 BTC {n} {ix[n]} {carga[n]:.1f} {MASA[tam(tipos[n])]}")
    L += ["", "[ constraints ]"] + [f"{ix[i]} {ix[j]} 1 {a.ringlen:.3f}" for i, j in rings]
    L += ["", "[ bonds ]"] + [f"{ix[i]} {ix[j]} 1 {d:.3f} {min(k, a.kmax):.0f}" for i, j, d, k in bonds]
    L += ["", "[ angles ]"] + [f"{ix[i]} {ix[j]} {ix[k]} 2 {th:.1f} {kk:.0f}" for i, j, k, th, kk in angles]
    L += ["", "[ exclusions ]", "; A1 A2 A3 y B1 B2 B3 ya quedan excluidos por las restricciones (nrexcl 1)"]
    open(f"{a.out}/btc.itp", "w").write("\n".join(L) + "\n")

    # coordenadas: BTC de la trayectoria mapeada, centrado; luego red de W
    xyz = []
    for ln in open(a.ini).read().splitlines()[2:2 + len(names)]:
        xyz.append([float(ln[20:28]), float(ln[28:36]), float(ln[36:44])])
    xyz = np.array(xyz)
    xyz -= xyz.mean(axis=0)
    A_LAT = 8.357 ** (-1 / 3)
    n = 11
    box = n * A_LAT
    xyz += box / 2
    g = (np.arange(n) + 0.5) * A_LAT
    sitios = np.array([[x, y, z] for x in g for y in g for z in g])
    d = sitios[:, None, :] - xyz[None, :, :]
    d -= box * np.round(d / box)
    libre = np.linalg.norm(d, axis=2).min(axis=1) > 0.42
    sitios = sitios[libre]
    rng = np.random.default_rng(a.seed)
    k = rng.integers(len(sitios))
    cl = sitios[k]
    sitios = np.delete(sitios, k, axis=0)

    gro = ["BTC + CL + W", f"{len(names) + 1 + len(sitios)}"]
    at = 0
    for nm, p in zip(names, xyz):
        at += 1
        gro.append(f"{1:5d}{'BTC':<5s}{nm:>5s}{at:5d}{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}")
    at += 1
    gro.append(f"{2:5d}{'CL':<5s}{'CL':>5s}{at:5d}{cl[0]:8.3f}{cl[1]:8.3f}{cl[2]:8.3f}")
    for i, p in enumerate(sitios):
        at += 1
        gro.append(f"{3 + i:5d}{'W':<5s}{'W':>5s}{at % 100000:5d}{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}")
    gro.append(f"{box:10.5f}{box:10.5f}{box:10.5f}")
    open(f"{a.out}/system.gro", "w").write("\n".join(gro) + "\n")

    top = f"""#include "martini_v3.0.0.itp"
#include "martini_v3.0.0_ions_v1.itp"
#include "martini_v3.0.0_solvents_v1.itp"
#include "btc.itp"

[ system ]
BTC Martini 3 en agua

[ molecules ]
BTC 1
CL 1
W {len(sitios)}
"""
    open(f"{a.out}/topol.top", "w").write(top)
    for f in ("martini_v3.0.0.itp", "martini_v3.0.0_ions_v1.itp", "martini_v3.0.0_solvents_v1.itp"):
        shutil.copy(os.path.join(a.ff, f), a.out)

    common = f"""cutoff-scheme            = Verlet
coulombtype              = reaction-field
rcoulomb                 = 1.1
epsilon_r                = 15
epsilon_rf               = 0
vdw_type                 = cutoff
vdw-modifier             = Potential-shift-verlet
rvdw                     = 1.1
verlet-buffer-tolerance  = 0.005
"""
    open(f"{a.out}/em.mdp", "w").write("integrator = steep\nemtol = 100\nnsteps = 5000\n" + common)
    nsteps = int(a.ns * 1000 / a.dt)
    open(f"{a.out}/md.mdp", "w").write(f"""integrator               = md
dt                       = {a.dt}
nsteps                   = {nsteps}
nstxout-compressed       = 500
nstenergy                = 500
nstlog                   = 50000
tcoupl                   = v-rescale
tc-grps                  = System
tau_t                    = 1.0
ref_t                    = {a.T}
pcoupl                   = c-rescale
pcoupltype               = isotropic
tau_p                    = 4.0
compressibility          = 3e-4
ref_p                    = 1.0
gen-vel                  = yes
gen-temp                 = {a.T}
gen-seed                 = {a.seed}
constraints              = none
constraint-algorithm     = lincs
nstcomm                  = 100
comm-mode                = Linear
""" + common)
    print(f"{a.out}: BTC 11 cuentas + CL + {len(sitios)} W, caja {box:.3f} nm, {a.ns} ns a dt {a.dt} ps ({nsteps} pasos)")


if __name__ == "__main__":
    main()
