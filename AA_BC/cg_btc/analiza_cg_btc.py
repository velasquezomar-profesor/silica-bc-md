#!/usr/bin/env python3
"""Compara el BTC Martini 3 (11 cuentas, mapeo v2) con la referencia atomistica (mapeo_btc.py --mapeo v2, 5-50 ns).

Lee el .gro del sistema y md.xtc de build_btc_cg.py y muestra, junto a los valores atomisticos: enlaces flexibles, angulos,
fraccion trans de los diedros, Rg y dimension maxima de las cuentas, y la distancia Q...Cl-.
Los enlaces de anillo no se comparan: la restriccion de Martini 3 (0.29 nm) difiere del centro de masa atomistico (0.22 nm),
por lo que Rg y dimension maxima del modelo grueso pueden salir algo mayores (unos pocos %).

Uso:  python3 -I analiza_cg_btc.py --gro system.gro --xtc md.xtc [--begin 20000]
"""
import argparse
import sys

import numpy as np
import MDAnalysis as mda

NAMES = ["T1", "T2", "A1", "A2", "A3", "E1", "E2", "Q", "B1", "B2", "B3"]
MASA_AA = np.array([57.1, 56.1, 25.0, 25.0, 26.0, 44.1, 44.1, 58.1, 25.0, 26.0, 26.0])  # masas del mapeo v2 (para Rg)
BONDS = [("T1", "T2", 0.329, 0.006), ("T2", "A1", 0.246, 0.005), ("A2", "E1", 0.279, 0.018), ("E1", "E2", 0.299, 0.022),
         ("E2", "Q", 0.278, 0.014), ("Q", "B1", 0.289, 0.020)]
ANGLES = [("T1", "T2", "A1", 84.2, 4.2), ("T2", "A1", "A2", 165.0, 2.4), ("T2", "A1", "A3", 104.6, 2.0),
          ("A1", "A2", "E1", 164.5, 10.3), ("A3", "A2", "E1", 107.0, 12.0), ("A2", "E1", "E2", 124.8, 16.0),
          ("E1", "E2", "Q", 118.9, 17.8), ("E2", "Q", "B1", 112.7, 22.5), ("Q", "B1", "B2", 149.0, 7.3), ("Q", "B1", "B3", 102.5, 7.6)]
DIEDROS = [("A1", "A2", "E1", "E2", 36.0), ("A2", "E1", "E2", "Q", 9.0), ("E1", "E2", "Q", "B1", 27.5), ("E2", "Q", "B1", "B2", 45.6)]
RG_AA, DMAX_AA = (0.467, 0.072), (1.20, 0.26)


def angulo(a, b, c):
    u, v = a - b, c - b
    cos = (u * v).sum(-1) / (np.linalg.norm(u, axis=-1) * np.linalg.norm(v, axis=-1))
    return np.degrees(np.arccos(np.clip(cos, -1, 1)))


def diedro(a, b, c, d):
    b0, b1, b2 = a - b, c - b, d - c
    b1n = b1 / np.linalg.norm(b1, axis=-1, keepdims=True)
    v = b0 - (b0 * b1n).sum(-1, keepdims=True) * b1n
    w = b2 - (b2 * b1n).sum(-1, keepdims=True) * b1n
    return np.degrees(np.arctan2((np.cross(b1n, v) * w).sum(-1), (v * w).sum(-1)))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gro", required=True)
    ap.add_argument("--xtc", required=True)
    ap.add_argument("--begin", type=float, default=0.0, help="ps")
    a = ap.parse_args()
    u = mda.Universe(a.gro, a.xtc)
    btc = u.select_atoms("resname BTC")
    cl = u.select_atoms("resname CL")
    if len(btc) != 11 or len(cl) != 1:
        sys.exit(f"se esperaban 11 cuentas BTC y 1 CL: {len(btc)}, {len(cl)}")
    X, dq, T = [], [], []
    for ts in u.trajectory:
        if ts.time < a.begin:
            continue
        box = ts.dimensions[:3]
        p = btc.positions.astype(float)
        d = p - p[0]
        p = p[0] + d - box * np.round(d / box)
        X.append(p / 10)
        dc = cl.positions[0] - p[NAMES.index("Q")]
        dq.append(np.linalg.norm(dc - box * np.round(dc / box)) / 10)
        T.append(ts.time)
    X, dq = np.array(X), np.array(dq)
    ix = {n: i for i, n in enumerate(NAMES)}
    print(f"{len(X)} fotogramas ({T[0] / 1000:.1f}-{T[-1] / 1000:.1f} ns)")
    print(f"\n{'enlace':8s} {'CG media':>9s} {'CG sd':>7s} | {'AA media':>9s} {'AA sd':>7s}")
    for i, j, m, s in BONDS:
        d = np.linalg.norm(X[:, ix[i]] - X[:, ix[j]], axis=1)
        print(f"{i + '-' + j:8s} {d.mean():9.3f} {d.std():7.3f} | {m:9.3f} {s:7.3f}")
    print(f"\n{'angulo':12s} {'CG media':>9s} {'CG sd':>7s} | {'AA media':>9s} {'AA sd':>7s}")
    for i, j, k, m, s in ANGLES:
        th = angulo(X[:, ix[i]], X[:, ix[j]], X[:, ix[k]])
        print(f"{'-'.join((i, j, k)):12s} {th.mean():9.1f} {th.std():7.1f} | {m:9.1f} {s:7.1f}")
    print(f"\n{'diedro':16s} {'CG % trans':>11s} | {'AA % trans':>11s}")
    for i, j, k, l, tr in DIEDROS:
        ph = diedro(*(X[:, ix[b]] for b in (i, j, k, l)))
        print(f"{'-'.join((i, j, k, l)):16s} {100 * (np.abs(ph) > 120).mean():11.1f} | {tr:11.1f}")
    mt = MASA_AA / MASA_AA.sum()
    cen = (X * mt[None, :, None]).sum(axis=1)
    rg = np.sqrt(((X - cen[:, None, :]) ** 2 * mt[None, :, None]).sum(axis=(1, 2)))
    dmax = np.linalg.norm(X[:, :, None, :] - X[:, None, :, :], axis=-1).max(axis=(1, 2))
    print(f"\nRg cuentas:  CG {rg.mean():.3f} +- {rg.std():.3f} nm | AA {RG_AA[0]:.3f} +- {RG_AA[1]:.3f}")
    print(f"Dmax cuentas: CG {dmax.mean():.2f} +- {dmax.std():.2f} nm | AA {DMAX_AA[0]:.2f} +- {DMAX_AA[1]:.2f}")
    print(f"Q...Cl-: media {dq.mean():.2f} nm, minimo {dq.min():.2f} nm, fotogramas con Q...Cl- < 0.6 nm: {100 * (dq < 0.6).mean():.1f} %")


if __name__ == "__main__":
    main()
