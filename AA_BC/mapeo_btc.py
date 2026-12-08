#!/usr/bin/env python3
"""Mapeo Martini 3 del cation bencetonio (BTC) sobre la trayectoria atomistica y distribuciones de referencia.

Aplica el mapeo de 11 cuentas (centro de masa de los atomos pesados y sus H) a md.xtc de AA_BC/btc_agua
y calcula, para cada enlace, angulo y diedro de la molecula CG, su distribucion en la simulacion atomistica.
Con ellas se eligen longitudes de enlace, constantes y angulos de equilibrio del modelo CG y se comparan
despues con la simulacion CG de una sola molecula.

Cuentas v1 (atomos pesados de md.tpr; con --mapeo v2, C19 pasa de B1 a Q):
  T1 C1 C2 C3 C4 | T2 C5 C6 C7 C8 | A1 C9 C10 | A2 C11 C12 | A3 C26 C27   (anillo del fenoxi, A1 lleva la cola, A2 el etoxi)
  E1 O1 C13 C14 | E2 O2 C15 C16 | Q N1 C17 C18 | B1 C19 C20 C21 | B2 C22 C23 | B3 C24 C25   (bencilo, B1 lleva el CH2)

Salidas (prefijo --out):  <out>_cg.gro, <out>_cg.xtc (trayectoria mapeada), <out>_enlaces.csv, <out>_angulos.csv,
<out>_diedros.csv (histogramas) y una tabla en pantalla con media, desviacion, moda y k de Boltzmann.

Uso:  python3 -I mapeo_btc.py --tpr md.tpr --xtc md.xtc --begin 5000 --out btc_M3 [--mapeo v2]
"""
import argparse
import sys

import numpy as np
import MDAnalysis as mda

V1 = {
    "T1": ["C1", "C2", "C3", "C4"],
    "T2": ["C5", "C6", "C7", "C8"],
    "A1": ["C9", "C10"],
    "A2": ["C11", "C12"],
    "A3": ["C26", "C27"],
    "E1": ["O1", "C13", "C14"],
    "E2": ["O2", "C15", "C16"],
    "Q": ["N1", "C17", "C18"],
    "B1": ["C19", "C20", "C21"],
    "B2": ["C22", "C23"],
    "B3": ["C24", "C25"],
}
# v2: el CH2 bencilico (C19) pasa a la cuenta Q (N+, 2 metilos, CH2: 4 atomos pesados como la colina)
# y el anillo del bencilo queda en 3 pares simetricos.
V2 = dict(V1)
V2["Q"] = ["N1", "C17", "C18", "C19"]
V2["B1"] = ["C20", "C21"]
MAPEOS = {"v1": V1, "v2": V2}
BONDS = [("T1", "T2"), ("T2", "A1"), ("A1", "A2"), ("A2", "A3"), ("A3", "A1"), ("A2", "E1"), ("E1", "E2"),
         ("E2", "Q"), ("Q", "B1"), ("B1", "B2"), ("B2", "B3"), ("B3", "B1")]
ANGLES = [("T1", "T2", "A1"), ("T2", "A1", "A2"), ("T2", "A1", "A3"), ("A1", "A2", "E1"), ("A3", "A2", "E1"),
          ("A2", "E1", "E2"), ("E1", "E2", "Q"), ("E2", "Q", "B1"), ("Q", "B1", "B2"), ("Q", "B1", "B3")]
DIHEDRALS = [("T1", "T2", "A1", "A2"), ("A1", "A2", "E1", "E2"), ("A2", "E1", "E2", "Q"),
             ("E1", "E2", "Q", "B1"), ("E2", "Q", "B1", "B2")]
KT = 0.0083144626 * 298.0  # kJ/mol a 298 K


def angulo(a, b, c):
    u, v = a - b, c - b
    cos = (u * v).sum(-1) / (np.linalg.norm(u, axis=-1) * np.linalg.norm(v, axis=-1))
    return np.degrees(np.arccos(np.clip(cos, -1, 1)))


def diedro(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1n = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - (b0 * b1n).sum(-1, keepdims=True) * b1n
    w = b2 - (b2 * b1n).sum(-1, keepdims=True) * b1n
    x = (v * w).sum(-1)
    y = (np.cross(b1n, v) * w).sum(-1)
    return np.degrees(np.arctan2(y, x))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--tpr", required=True)
    ap.add_argument("--xtc", required=True)
    ap.add_argument("--begin", type=float, default=0.0, help="ps desde donde analizar")
    ap.add_argument("--out", default="btc_M3")
    ap.add_argument("--mapeo", choices=sorted(MAPEOS), default="v1", help="v1 = mapeo aprobado; v2 = C19 en la cuenta Q")
    a = ap.parse_args()
    BEADS = MAPEOS[a.mapeo]
    ORDER = list(BEADS)

    full = mda.Universe(a.tpr)
    u = mda.Merge(full.select_atoms("not resname WAT SOL HOH"))
    u.load_new(a.xtc)
    btc = u.select_atoms("resname BTC")
    if len(btc) == 0:
        sys.exit("no hay resname BTC")

    # cada atomo -> cuenta (los H heredan la cuenta de su atomo pesado)
    pesado = {n: b for b, ns in BEADS.items() for n in ns}
    if sorted(pesado) != sorted(n for n in btc.names if not n.startswith("H")):
        sys.exit("el mapeo no cubre exactamente los atomos pesados del BTC")
    cuenta = np.empty(len(btc), dtype=int)
    for i, at in enumerate(btc.atoms):
        padre = at.name if not at.name.startswith("H") else [x.name for x in at.bonded_atoms if not x.name.startswith("H")][0]
        cuenta[i] = ORDER.index(pesado[padre])
    m = btc.masses
    mb = np.bincount(cuenta, m, minlength=len(ORDER))
    print(f"masas de las cuentas (u): " + ", ".join(f"{b} {x:.1f}" for b, x in zip(ORDER, mb)) + f"; total {mb.sum():.1f}")

    cg = mda.Universe.empty(len(ORDER), n_residues=1, atom_resindex=[0] * len(ORDER), trajectory=True)
    cg.add_TopologyAttr("name", ORDER)
    cg.add_TopologyAttr("resname", ["BTC"])
    cg.add_TopologyAttr("resid", [1])
    coords, tiempos = [], []
    for ts in u.trajectory:
        if ts.time < a.begin:
            continue
        box = ts.dimensions[:3]
        p = btc.positions.astype(float)
        d = p - p[0]
        p = p[0] + d - box * np.round(d / box)
        c = np.stack([np.bincount(cuenta, m * p[:, k], minlength=len(ORDER)) for k in range(3)], axis=1) / mb[:, None]
        coords.append(c)
        tiempos.append(ts.time)
    X = np.array(coords) / 10.0  # nm, (fotogramas, cuentas, 3)
    if len(X) == 0:
        sys.exit("ningun fotograma en el rango pedido")
    ix = {b: i for i, b in enumerate(ORDER)}

    # trayectoria CG para ver el mapeo en VMD/PyMOL y comparar luego con la simulacion CG
    cg.atoms.positions = X[0] * 10.0
    cg.dimensions = u.trajectory.ts.dimensions
    cg.atoms.write(a.out + "_cg.gro")
    with mda.Writer(a.out + "_cg.xtc", len(ORDER)) as w:
        for c, t in zip(X, tiempos):
            cg.atoms.positions = c * 10.0
            cg.trajectory.ts.time = t
            cg.trajectory.ts.dimensions = u.trajectory.ts.dimensions
            w.write(cg.atoms)

    print(f"\n{len(X)} fotogramas ({tiempos[0] / 1000:.1f}-{tiempos[-1] / 1000:.1f} ns)")
    print(f"\n{'enlace':8s} {'media nm':>9s} {'sd nm':>7s} {'moda nm':>8s} {'k=kT/sd^2 (kJ/mol/nm2)':>24s}")
    filas = []
    for b1, b2 in BONDS:
        d = np.linalg.norm(X[:, ix[b1]] - X[:, ix[b2]], axis=1)
        h, e = np.histogram(d, bins=np.arange(d.min() - 0.01, d.max() + 0.01, 0.005), density=True)
        moda = 0.5 * (e[h.argmax()] + e[h.argmax() + 1])
        print(f"{b1+'-'+b2:8s} {d.mean():9.3f} {d.std():7.3f} {moda:8.3f} {KT / d.std() ** 2:24.0f}")
        for hh, ee in zip(h, e[:-1]):
            filas.append((b1 + "-" + b2, ee + 0.0025, hh))
    np.savetxt(a.out + "_enlaces.csv", np.array(filas, dtype=object), fmt="%s", delimiter=",", header="enlace,d_nm,densidad", comments="")

    print(f"\n{'angulo':12s} {'media deg':>10s} {'sd deg':>7s} {'moda deg':>9s} {'k=kT/sd^2 (kJ/mol/rad2)':>25s}")
    filas = []
    for t in ANGLES:
        th = angulo(*(X[:, ix[b]] for b in t))
        h, e = np.histogram(th, bins=np.arange(0, 181, 2.0), density=True)
        moda = 0.5 * (e[h.argmax()] + e[h.argmax() + 1])
        print(f"{'-'.join(t):12s} {th.mean():10.1f} {th.std():7.1f} {moda:9.1f} {KT / np.radians(th.std()) ** 2:25.0f}")
        for hh, ee in zip(h, e[:-1]):
            filas.append(("-".join(t), ee + 1.0, hh))
    np.savetxt(a.out + "_angulos.csv", np.array(filas, dtype=object), fmt="%s", delimiter=",", header="angulo,grados,densidad", comments="")

    print(f"\n{'diedro':16s} {'trans (|phi|>120)':>18s} {'gauche +':>9s} {'gauche -':>9s}")
    filas = []
    for t in DIHEDRALS:
        ph = diedro(*(X[:, ix[b]] for b in t))
        trans = (np.abs(ph) > 120).mean()
        gp, gm = ((ph > 0) & (ph <= 120)).mean(), ((ph < 0) & (ph >= -120)).mean()
        print(f"{'-'.join(t):16s} {100 * trans:17.1f}% {100 * gp:8.1f}% {100 * gm:8.1f}%")
        h, e = np.histogram(ph, bins=np.arange(-180, 181, 10.0), density=True)
        for hh, ee in zip(h, e[:-1]):
            filas.append(("-".join(t), ee + 5.0, hh))
    np.savetxt(a.out + "_diedros.csv", np.array(filas, dtype=object), fmt="%s", delimiter=",", header="diedro,grados,densidad", comments="")

    mt = mb / mb.sum()
    cen = (X * mt[None, :, None]).sum(axis=1)
    rg = np.sqrt(((X - cen[:, None, :]) ** 2 * mt[None, :, None]).sum(axis=(1, 2)))
    dmax = np.linalg.norm(X[:, :, None, :] - X[:, None, :, :], axis=-1).max(axis=(1, 2))
    print(f"\nRg de las cuentas: {rg.mean():.3f} +- {rg.std():.3f} nm; dimension maxima entre cuentas: {dmax.mean():.2f} +- {dmax.std():.2f} nm")
    print(f"salidas: {a.out}_cg.gro, {a.out}_cg.xtc, {a.out}_enlaces.csv, {a.out}_angulos.csv, {a.out}_diedros.csv")


if __name__ == "__main__":
    main()
