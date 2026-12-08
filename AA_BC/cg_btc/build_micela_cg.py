#!/usr/bin/env python3
"""Una micela de BC preformada (Martini 3, mapeo v2) + monomeros libres + contraiones en agua W.

Coloca --n BTC con la cabeza Q hacia afuera sobre una esfera (orientados con conformeros de btc_conformeros.xyz), --nlibres
BTC al azar en el agua, un Cl- por BTC, --nacl M de NaCl, y rellena la caja con una red de W (4 H2O por cuenta). Escribe en --out:
btc.itp, system.gro, soluto.gro (solo BTC e iones, para el analisis), topol.top, index.ndx (Soluto, W), em.mdp, eq1.mdp,
eq2.mdp, md.mdp y run.sh.

Concentracion total = (n + nlibres) / (0.6022 * V[nm3]) M. Ejemplo para 0.010 M con 60 + 15 BTC: caja de 23.2 nm.

Uso:  python3 build_micela_cg.py --ff ../../ff --out micela_60 --n 60 --nlibres 15 --box 23.2 --nacl 0.010 --ns 5000
"""
import argparse
import os
import shutil

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NAMES = ["T1", "T2", "A1", "A2", "A3", "E1", "E2", "Q", "B1", "B2", "B3"]
A_LAT = 8.357 ** (-1 / 3)


def masa(t):
    return 36.0 if t.startswith("T") else 54.0 if t.startswith("S") else 72.0


def rot_a_b(a, b):
    """Rotacion que lleva el vector unitario a sobre el b."""
    c = float(a @ b)
    if c < -1 + 1e-9:  # antiparalelos: media vuelta alrededor de un eje perpendicular
        p = np.cross(a, [1.0, 0.0, 0.0])
        if np.linalg.norm(p) < 1e-6:
            p = np.cross(a, [0.0, 1.0, 0.0])
        p /= np.linalg.norm(p)
        return 2 * np.outer(p, p) - np.eye(3)
    v = np.cross(a, b)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])
    return np.eye(3) + K + K @ K / (1 + c)


def rot_eje(u, ang):
    K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    return np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * K @ K


def fibonacci(n):
    k = np.arange(n) + 0.5
    phi = np.arccos(1 - 2 * k / n)
    th = np.pi * (1 + 5 ** 0.5) * k
    return np.stack([np.cos(th) * np.sin(phi), np.sin(th) * np.sin(phi), np.cos(phi)], axis=1)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ff", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--n", type=int, default=60, help="BTC en la micela inicial")
    ap.add_argument("--nlibres", type=int, default=15, help="BTC libres al azar")
    ap.add_argument("--box", type=float, default=23.2, help="arista de la caja (nm), se ajusta a la red de W")
    ap.add_argument("--nacl", type=float, default=0.010, help="NaCl (M)")
    ap.add_argument("--rq", type=float, default=2.4, help="radio inicial de las cabezas Q (nm)")
    ap.add_argument("--ns", type=float, default=5000.0)
    ap.add_argument("--T", type=float, default=298.0)
    ap.add_argument("--seed", type=int, default=1)
    # tipos y parametros: los mismos que build_btc_cg.py
    ap.add_argument("--T1", default="C1")
    ap.add_argument("--T2", default="C1")
    ap.add_argument("--ring", default="TC5")
    ap.add_argument("--E", default="SN3ar")
    ap.add_argument("--Q", default="Q2")
    ap.add_argument("--ringlen", type=float, default=0.290)
    ap.add_argument("--kmax", type=float, default=17000.0)
    a = ap.parse_args()
    rng = np.random.default_rng(a.seed)
    os.makedirs(a.out, exist_ok=True)

    # --- btc.itp (mismos parametros que build_btc_cg.py)
    tipos = {"T1": a.T1, "T2": a.T2, "A1": a.ring, "A2": a.ring, "A3": a.ring, "E1": a.E, "E2": a.E, "Q": a.Q,
             "B1": a.ring, "B2": a.ring, "B3": a.ring}
    ix = {n: i + 1 for i, n in enumerate(NAMES)}
    bonds = [("T1", "T2", 0.329, 17000), ("T2", "A1", 0.246, 17000), ("A2", "E1", 0.279, 7674), ("E1", "E2", 0.299, 4995),
             ("E2", "Q", 0.278, 11867), ("Q", "B1", 0.289, 6498)]
    rings = [("A1", "A2"), ("A2", "A3"), ("A3", "A1"), ("B1", "B2"), ("B2", "B3"), ("B3", "B1")]
    angles = [("T1", "T2", "A1", 84.2, 471), ("T2", "A1", "A2", 165.0, 1385), ("T2", "A1", "A3", 104.6, 1999),
              ("A1", "A2", "E1", 164.5, 76), ("A3", "A2", "E1", 107.0, 57), ("A2", "E1", "E2", 124.8, 32),
              ("E1", "E2", "Q", 118.9, 26), ("E2", "Q", "B1", 112.7, 16), ("Q", "B1", "B2", 149.0, 152), ("Q", "B1", "B3", 102.5, 142)]
    L = ["; BTC (benzetonio), Martini 3, mapeo v2 de 11 cuentas", "[ moleculetype ]", "BTC 1", "", "[ atoms ]"]
    for n in NAMES:
        L.append(f"{ix[n]} {tipos[n]} 1 BTC {n} {ix[n]} {1.0 if n == 'Q' else 0.0:.1f} {masa(tipos[n])}")
    L += ["", "[ constraints ]"] + [f"{ix[i]} {ix[j]} 1 {a.ringlen:.3f}" for i, j in rings]
    L += ["", "[ bonds ]"] + [f"{ix[i]} {ix[j]} 1 {d:.3f} {min(k, a.kmax):.0f}" for i, j, d, k in bonds]
    L += ["", "[ angles ]"] + [f"{ix[i]} {ix[j]} {ix[k]} 2 {th:.1f} {kk:.0f}" for i, j, k, th, kk in angles]
    open(f"{a.out}/btc.itp", "w").write("\n".join(L) + "\n")

    # --- conformeros
    xyz = np.loadtxt(os.path.join(HERE, "btc_conformeros.xyz")).reshape(-1, 11, 3)
    iq, it1, it2 = NAMES.index("Q"), NAMES.index("T1"), NAMES.index("T2")

    def colocar(conf, q_pos, direccion_cola):
        """Rota el conformero para que la cola apunte a direccion_cola (unitario) y deja Q en q_pos, con giro al azar."""
        c = xyz[conf]
        eje = 0.5 * (c[it1] + c[it2]) - c[iq]
        eje /= np.linalg.norm(eje)
        R = rot_a_b(eje, direccion_cola)
        R = rot_eje(direccion_cola, rng.uniform(0, 2 * np.pi)) @ R
        p = (c - c[iq]) @ R.T
        return p + q_pos

    n = int(round(a.box / A_LAT))
    box = n * A_LAT
    centro = np.full(3, box / 2)
    moleculas = []
    for u in fibonacci(a.n):
        moleculas.append(colocar(rng.integers(len(xyz)), centro + a.rq * u, -u))
    # libres: al azar, a mas de 1.0 nm de todo lo colocado
    solutos = np.vstack(moleculas) if moleculas else np.zeros((0, 3))
    for _ in range(a.nlibres):
        for intento in range(10000):
            q = rng.uniform(0, box, 3)
            u = rng.normal(size=3)
            u /= np.linalg.norm(u)
            m = colocar(rng.integers(len(xyz)), q, u)
            d = m[:, None, :] - solutos[None, :, :]
            d -= box * np.round(d / box)
            if len(solutos) == 0 or np.linalg.norm(d, axis=2).min() > 1.0:
                moleculas.append(m)
                solutos = np.vstack([solutos, m])
                break
        else:
            raise SystemExit("no se pudo colocar un BTC libre")
    nbtc = len(moleculas)

    # --- iones: un Cl- por BTC + NaCl
    vol = box ** 3
    nsal = int(round(a.nacl * 0.6022 * vol))
    ncl, nna = nbtc + nsal, nsal

    sitios = (np.arange(n) + 0.5) * A_LAT
    sitios = np.array([[x, y, z] for x in sitios for y in sitios for z in sitios])
    d = sitios[:, None, :] - solutos[None, ::4, :]  # cada 4 cuentas basta para el filtro de contacto
    d -= box * np.round(d / box)
    libre = np.linalg.norm(d, axis=2).min(axis=1) > 0.45
    sitios = sitios[libre]
    rng.shuffle(sitios)
    pos_cl, pos_na, sitios = sitios[:ncl], sitios[ncl:ncl + nna], sitios[ncl + nna:]

    # --- escritura
    def linea(res, rn, an, at, p):
        return f"{res % 100000:5d}{rn:<5s}{an:>5s}{at % 100000:5d}{p[0]:8.3f}{p[1]:8.3f}{p[2]:8.3f}"

    sol = []
    at = res = 0
    for m in moleculas:
        res += 1
        for nm, p in zip(NAMES, m):
            at += 1
            sol.append(linea(res, "BTC", nm, at, p % box))
    for p in pos_cl:
        res += 1
        at += 1
        sol.append(linea(res, "CL", "CL", at, p))
    for p in pos_na:
        res += 1
        at += 1
        sol.append(linea(res, "NA", "NA", at, p))
    nsol = at
    agua = []
    for p in sitios:
        res += 1
        at += 1
        agua.append(linea(res, "W", "W", at, p))
    pie = f"{box:10.5f}{box:10.5f}{box:10.5f}"
    open(f"{a.out}/system.gro", "w").write("\n".join([f"BTC micela {a.n}+{a.nlibres}", f"{at}"] + sol + agua + [pie]) + "\n")
    open(f"{a.out}/soluto.gro", "w").write("\n".join(["soluto", f"{nsol}"] + sol + [pie]) + "\n")
    open(f"{a.out}/topol.top", "w").write(f"""#include "martini_v3.0.0.itp"
#include "martini_v3.0.0_ions_v1.itp"
#include "martini_v3.0.0_solvents_v1.itp"
#include "btc.itp"

[ system ]
BTC micela Martini 3

[ molecules ]
BTC {nbtc}
CL {ncl}
NA {nna}
W {len(sitios)}
""")
    def grupo(f, nombre, ini, fin):
        f.write(f"[ {nombre} ]\n")
        for k in range(ini, fin + 1, 15):
            f.write(" ".join(str(i) for i in range(k, min(k + 15, fin + 1))) + "\n")

    with open(f"{a.out}/index.ndx", "w") as f:
        grupo(f, "System", 1, at)
        grupo(f, "Soluto", 1, nsol)
        grupo(f, "W", nsol + 1, at)
    for fn in ("martini_v3.0.0.itp", "martini_v3.0.0_ions_v1.itp", "martini_v3.0.0_solvents_v1.itp"):
        shutil.copy(os.path.join(a.ff, fn), a.out)

    common = """cutoff-scheme            = Verlet
coulombtype              = reaction-field
rcoulomb                 = 1.1
epsilon_r                = 15
epsilon_rf               = 0
vdw_type                 = cutoff
vdw-modifier             = Potential-shift-verlet
rvdw                     = 1.1
verlet-buffer-tolerance  = 0.005
"""
    open(f"{a.out}/em.mdp", "w").write("integrator = steep\nemtol = 200\nnsteps = 20000\nemstep = 0.001\n" + common)

    def md(dt, ns, ptau, extra=""):
        return f"""integrator               = md
dt                       = {dt}
nsteps                   = {int(ns * 1000 / dt)}
nstxout-compressed       = {int(round(50.0 / dt))}
compressed-x-grps        = Soluto
nstenergy                = 5000
nstlog                   = 50000
tcoupl                   = v-rescale
tc-grps                  = System
tau_t                    = 1.0
ref_t                    = {a.T}
pcoupl                   = c-rescale
pcoupltype               = isotropic
tau_p                    = {ptau}
compressibility          = 3e-4
ref_p                    = 1.0
nstcomm                  = 100
comm-mode                = Linear
{extra}""" + common
    open(f"{a.out}/eq1.mdp", "w").write(md(0.005, 0.1, 10.0, f"gen-vel = yes\ngen-temp = {a.T}\ngen-seed = {a.seed}\n"))
    open(f"{a.out}/eq2.mdp", "w").write(md(0.010, 1.0, 10.0))
    open(f"{a.out}/md.mdp", "w").write(md(0.020, a.ns, 4.0))
    run = """#!/bin/sh
# EM + dos equilibraciones (dt 5 y 10 fs) + produccion (dt 20 fs). MDRUN_FLAGS="-ntmpi 1 -ntomp 10" por defecto.
set -e
FLAGS="${MDRUN_FLAGS:--ntmpi 1 -ntomp 10}"
gmx grompp -f em.mdp -c system.gro -p topol.top -n index.ndx -o em.tpr -maxwarn 1
gmx mdrun $FLAGS -deffnm em
gmx grompp -f eq1.mdp -c em.gro -p topol.top -n index.ndx -o eq1.tpr -maxwarn 1
gmx mdrun $FLAGS -deffnm eq1
gmx grompp -f eq2.mdp -c eq1.gro -t eq1.cpt -p topol.top -n index.ndx -o eq2.tpr -maxwarn 1
gmx mdrun $FLAGS -deffnm eq2
gmx grompp -f md.mdp -c eq2.gro -t eq2.cpt -p topol.top -n index.ndx -o md.tpr -maxwarn 1
gmx mdrun $FLAGS -deffnm md
"""
    open(f"{a.out}/run.sh", "w").write(run)
    os.chmod(f"{a.out}/run.sh", 0o755)
    cdens = nbtc / (0.6022 * vol)
    print(f"{a.out}: {nbtc} BTC ({a.n} en la micela + {a.nlibres} libres), {ncl} Cl-, {nna} Na+, {len(sitios)} W; caja {box:.2f} nm; "
          f"BTC {1000 * cdens:.2f} mM, NaCl {1000 * nsal / (0.6022 * vol):.2f} mM; {at} cuentas; produccion {a.ns} ns")


if __name__ == "__main__":
    main()
