#!/usr/bin/env python3
"""Agregacion de BC en la simulacion de una micela (build_micela_cg.py): tamano, forma y union de contraiones.

Micelas = componentes conexas de BTC cuyas cuentas de cola T1 o T2 estan a <= --cutoff nm (por defecto 0.76, como en CTAB),
con condiciones periodicas; agregados con >= --min-micela BTC. Por fotograma: numero de micelas, BTC en la mayor (Nagg),
BTC libres (en agregados menores), Rg, kappa2 y razones de ejes de la mayor, y los Cl- a <= --rcl nm de alguna cabeza Q de
la mayor (union de contraiones beta = Cl- unidos / Nagg; alfa = 1 - beta). Tabla por ventanas y CSV por fotograma.

Referencias de la literatura para BC en agua o NaCl 0.01 M (20 C): Nagg 52-65, micela oblata de 5.4-5.6 nm, alfa ~0.15.

Uso:  python3 -I analiza_micela.py --gro soluto.gro --xtc md.xtc [--ventana 500] [--step 1] [--out micela.csv]
"""
import argparse
import sys

import numpy as np
import MDAnalysis as mda
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components
from scipy.spatial import cKDTree

NB = 11  # cuentas por BTC; orden T1 T2 A1 A2 A3 E1 E2 Q B1 B2 B3


def fotograma(pos, box, nbtc, cl, cutoff, min_mic, rcl):
    P = pos[: nbtc * NB].reshape(nbtc, NB, 3)
    ref = P[:, :1, :]
    d = P - ref
    P = ref + d - box * np.round(d / box)           # moleculas enteras
    cen = P.mean(axis=1)
    colas = np.mod(P[:, :2, :].reshape(-1, 3), box)
    colas[colas >= box] = 0.0
    mol = np.repeat(np.arange(nbtc), 2)
    pares = cKDTree(colas, boxsize=box).query_pairs(cutoff, output_type="ndarray")
    a, b = mol[pares[:, 0]], mol[pares[:, 1]]
    k = a != b
    g = coo_matrix((np.ones(k.sum(), dtype=np.int8), (a[k], b[k])), shape=(nbtc, nbtc)).tocsr()
    ncomp, lab = connected_components(g, directed=False)
    tam = np.bincount(lab, minlength=ncomp)
    grandes = np.where(tam >= min_mic)[0]
    libres = int(tam[tam < min_mic].sum())
    if len(grandes) == 0:
        return len(grandes), 0, libres, np.nan, np.nan, np.nan, np.nan, 0
    c = grandes[np.argmax(tam[grandes])]
    miembros = np.where(lab == c)[0]
    bfs, pred = breadth_first_order(g, miembros[0], directed=False, return_predecessors=True)
    U = np.empty((nbtc, 3))
    U[bfs[0]] = cen[bfs[0]]
    for j in bfs[1:]:
        U[j] = cen[j] - box * np.round((cen[j] - U[pred[j]]) / box)
    pts = np.vstack([P[j] + (U[j] - cen[j]) for j in miembros])
    pts -= pts.mean(axis=0)
    S = pts.T @ pts / len(pts)
    l1, l2, l3 = np.linalg.eigvalsh(S)
    s = l1 + l2 + l3
    kap2 = 1.0 - 3.0 * (l1 * l2 + l2 * l3 + l3 * l1) / s ** 2
    # Cl- a <= rcl de alguna cabeza Q de la micela (con la imagen periodica)
    q = np.mod(np.array([P[j, 7] for j in miembros]), box)
    q[q >= box] = 0.0
    dd, _ = cKDTree(q, boxsize=box).query(np.mod(cl, box), k=1)
    unidos = int((dd <= rcl).sum())
    return len(grandes), len(miembros), libres, np.sqrt(s), kap2, np.sqrt(l3 / l1), np.sqrt(l3 / l2), unidos


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gro", required=True, help="soluto.gro de build_micela_cg.py")
    ap.add_argument("--xtc", required=True)
    ap.add_argument("--cutoff", type=float, default=0.76)
    ap.add_argument("--min-micela", type=int, default=10)
    ap.add_argument("--rcl", type=float, default=0.65, help="distancia Q...Cl- de union (nm)")
    ap.add_argument("--ventana", type=float, default=500.0, help="ns")
    ap.add_argument("--begin", type=float, default=0.0, help="ns")
    ap.add_argument("--step", type=int, default=1)
    ap.add_argument("--out", default="micela.csv")
    a = ap.parse_args()

    u = mda.Universe(a.gro, a.xtc)
    nbtc = len(u.select_atoms("resname BTC")) // NB
    cl_idx = u.select_atoms("resname CL").indices
    if nbtc == 0 or len(cl_idx) == 0:
        sys.exit("no hay BTC o CL")
    filas = []
    for ts in u.trajectory[:: a.step]:
        t = ts.time / 1000.0
        if t < a.begin:
            continue
        box = ts.dimensions[:3] / 10.0
        pos = ts.positions / 10.0
        filas.append((t,) + fotograma(pos, box, nbtc, pos[cl_idx], a.cutoff, a.min_micela, a.rcl))
    X = np.array(filas, dtype=float)
    np.savetxt(a.out, X, delimiter=",", comments="",
               header="t_ns,n_micelas,Nagg_mayor,BTC_libres,Rg_nm,kappa2,ejes_l3_l1,ejes_l3_l2,Cl_unidos")
    print(f"{nbtc} BTC, {len(cl_idx)} Cl-, {len(X)} fotogramas ({X[0, 0]:.1f}-{X[-1, 0]:.1f} ns)")
    print(f"\n{'ventana (ns)':>14s} {'micelas':>8s} {'Nagg':>6s} {'min-max':>8s} {'libres':>7s} {'Rg':>6s} {'kappa2':>7s} {'l3/l1':>6s} {'beta':>6s}")
    w = a.ventana
    for ini in np.arange(np.floor(X[0, 0] / w) * w, X[-1, 0], w):
        s = X[(X[:, 0] >= ini) & (X[:, 0] < ini + w)]
        if len(s) == 0:
            continue
        ok = s[:, 2] > 0
        beta = np.nanmean(s[ok, 8] / s[ok, 2]) if ok.any() else np.nan
        print(f"{ini:6.0f}-{ini + w:<7.0f} {s[:, 1].mean():8.2f} {s[:, 2].mean():6.1f} {int(s[:, 2].min()):3d}-{int(s[:, 2].max()):<4d} "
              f"{s[:, 3].mean():7.1f} {np.nanmean(s[:, 4]):6.2f} {np.nanmean(s[:, 5]):7.3f} {np.nanmean(s[:, 6]):6.2f} {beta:6.2f}")
    print(f"\nCSV por fotograma: {a.out}")
    print("referencias (BC, agua o NaCl 0.01 M): Nagg 52-65; alfa ~0.15 (beta ~0.85); kappa2 0 = esfera, ~0.25 elipsoide 2:1:1")


if __name__ == "__main__":
    main()
