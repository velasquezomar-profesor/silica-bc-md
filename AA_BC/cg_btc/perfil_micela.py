#!/usr/bin/env python3
"""Perfiles radiales alrededor de la micela mayor de BC (build_micela_cg.py): colas, cabezas Q, Cl- y Na+.

Por fotograma (desde --begin ns) toma la micela mayor (BTC conectados por T1/T2 a <= 0.76 nm, con PBC), la centra en su
centro de masa de cuentas, y acumula: (1) numero medio de cuentas por capa radial de 0.25 nm para colas (T1,T2), cabezas Q,
Cl- y Na+; (2) fraccion de Cl- cuya cabeza Q mas cercana (de la micela) esta a <= r, para r de 0.4 a 1.2 nm, es decir,
beta en funcion del radio de corte; (3) radio medio de las colas y de las cabezas Q (grosor de la micela).

Uso:  python3 -I perfil_micela.py --gro soluto.gro --xtc md.xtc --begin 1000 [--step 5]
"""
import argparse
import sys

import numpy as np
import MDAnalysis as mda
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components
from scipy.spatial import cKDTree

NB = 11  # T1 T2 A1 A2 A3 E1 E2 Q B1 B2 B3


def mayor(pos, box, nbtc, cutoff=0.76, min_mic=10):
    P = pos[: nbtc * NB].reshape(nbtc, NB, 3)
    ref = P[:, :1, :]
    d = P - ref
    P = ref + d - box * np.round(d / box)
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
    if tam.max() < min_mic:
        return None
    miembros = np.where(lab == np.argmax(tam))[0]
    bfs, pred = breadth_first_order(g, miembros[0], directed=False, return_predecessors=True)
    U = np.empty((nbtc, 3))
    U[bfs[0]] = cen[bfs[0]]
    for j in bfs[1:]:
        U[j] = cen[j] - box * np.round((cen[j] - U[pred[j]]) / box)
    Pm = np.array([P[j] + (U[j] - cen[j]) for j in miembros])   # (n, 11, 3) continuo
    return miembros, Pm


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--gro", required=True)
    ap.add_argument("--xtc", required=True)
    ap.add_argument("--begin", type=float, default=0.0, help="ns")
    ap.add_argument("--end", type=float, default=1e12, help="ns")
    ap.add_argument("--step", type=int, default=5)
    ap.add_argument("--dr", type=float, default=0.25)
    ap.add_argument("--rmax", type=float, default=4.5)
    a = ap.parse_args()

    u = mda.Universe(a.gro, a.xtc)
    nbtc = len(u.select_atoms("resname BTC")) // NB
    cl = u.select_atoms("resname CL").indices
    na = u.select_atoms("resname NA").indices
    if nbtc == 0 or len(cl) == 0:
        sys.exit("no hay BTC o CL")
    edges = np.arange(0, a.rmax + a.dr, a.dr)
    H = {k: np.zeros(len(edges) - 1) for k in ("cola", "Q", "Cl", "Na")}
    rcorte = np.arange(0.4, 1.25, 0.1)
    beta = np.zeros(len(rcorte))
    rt, rq, nag, nf = [], [], [], 0
    for ts in u.trajectory[:: a.step]:
        t = ts.time / 1000.0
        if t < a.begin or t > a.end:
            continue
        box = ts.dimensions[:3] / 10.0
        pos = ts.positions / 10.0
        r = mayor(pos, box, nbtc)
        if r is None:
            continue
        miembros, Pm = r
        centro = Pm.reshape(-1, 3).mean(axis=0)

        def dist(X):
            d = X - centro
            d -= box * np.round(d / box)
            return np.linalg.norm(d, axis=1)

        dt = dist(Pm[:, :2, :].reshape(-1, 3))
        dq = dist(Pm[:, 7, :])
        dcl = dist(pos[cl])
        dna = dist(pos[na]) if len(na) else np.array([])
        H["cola"] += np.histogram(dt, edges)[0]
        H["Q"] += np.histogram(dq, edges)[0]
        H["Cl"] += np.histogram(dcl, edges)[0]
        H["Na"] += np.histogram(dna, edges)[0]
        rt.append(np.sqrt((dt ** 2).mean()))
        rq.append(dq.mean())
        nag.append(len(miembros))
        # Cl- vs Q mas cercana de la micela
        q = np.mod(Pm[:, 7, :], box)
        q[q >= box] = 0.0
        dd, _ = cKDTree(q, boxsize=box).query(np.mod(pos[cl], box), k=1)
        beta += np.array([(dd <= x).sum() for x in rcorte]) / len(miembros)
        nf += 1
    if nf == 0:
        sys.exit("sin fotogramas")
    print(f"{nf} fotogramas; Nagg medio {np.mean(nag):.1f}; radio rms de colas {np.mean(rt):.2f} nm; "
          f"radio medio de cabezas Q {np.mean(rq):.2f} nm")
    print("\nCl- unidos / Nagg segun el radio de corte a la cabeza Q mas cercana (beta; en la literatura ~0.85):")
    print("  r (nm):  " + "  ".join(f"{x:5.2f}" for x in rcorte))
    print("  beta:    " + "  ".join(f"{x:5.2f}" for x in beta / nf))
    print(f"\ncuentas por capa de {a.dr} nm alrededor del centro de la micela (media por fotograma):")
    print(f"{'r (nm)':>8s} {'colas':>7s} {'Q':>7s} {'Cl-':>7s} {'Na+':>7s}   conc. Cl- (mM)  conc. Na+ (mM)")
    for i in range(len(edges) - 1):
        vol = 4.0 / 3.0 * np.pi * (edges[i + 1] ** 3 - edges[i] ** 3)
        cc = H["Cl"][i] / nf / vol / 0.6022
        cn = H["Na"][i] / nf / vol / 0.6022
        print(f"{edges[i]:4.2f}-{edges[i + 1]:<4.2f} {H['cola'][i] / nf:7.1f} {H['Q'][i] / nf:7.1f} {H['Cl'][i] / nf:7.1f} "
              f"{H['Na'][i] / nf:7.1f}   {cc*1000:11.0f} {cn*1000:15.0f}")


if __name__ == "__main__":
    main()
