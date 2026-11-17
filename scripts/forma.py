#!/usr/bin/env python3
"""Forma de las micelas de CTAB: radio de giro, anisotropia relativa y razon de ejes.

Las micelas se definen igual que en agregacion.py (componentes conexas de cuentas de
cola T2-T5 a <= --cutoff, con condiciones periodicas; tamano >= --min-micela). Cada
micela se "desenvuelve" a traves de la caja siguiendo el grafo de contactos y con todas
sus cuentas CTAB (cabeza y cola, masa igual) se calcula el tensor de giro, con
autovalores l1 <= l2 <= l3 (nm^2):

  Rg      = sqrt(l1 + l2 + l3)
  kappa2  = 1 - 3 (l1 l2 + l2 l3 + l3 l1) / (l1 + l2 + l3)^2     (0 esfera ... 1 varilla)
  l3/l1   -> razon de ejes principales  sqrt(l3/l1)               (1 esfera)
  l3/l2   -> sqrt(l3/l2): ~1 si es prolata (varilla), >1 si es achatada o triaxial

Referencias de un elipsoide con ejes 1:1:a:   a=1 -> kappa2=0;  a=2 -> 0.25;  a=3 -> 0.53.
Con ~1000 cuentas por micela, el ruido de una esfera real da kappa2 ~ 0.02-0.08 y razon 1.1-1.3.

Salida: tabla por rango de tamano (promediada sobre los fotogramas con el numero de micelas
mas frecuente) y CSV por micela y fotograma.

Uso:
  python3 scripts/forma.py --top S0a/ctab_6wt_r1/npt.gro --traj S0a/ctab_6wt_r1/md.xtc --begin 5500
"""
import argparse
import sys
from collections import Counter

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import breadth_first_order, connected_components
from scipy.spatial import cKDTree

TAIL = ("T2", "T3", "T4", "T5")


def forma_fotograma(pos, box, mol, n_mol, is_tail, first, cnt, cutoff, min_mic):
    """Devuelve lista de (N, Rg, kappa2, sqrt(l3/l1), sqrt(l3/l2)) por micela, ordenada por N descendente.

    pos (cuentas CTAB, nm), mol = indice de molecula por cuenta, first = indice de la primera cuenta de cada molecula.
    """
    # moleculas enteras: cada cuenta a la imagen mas cercana a la primera de su molecula
    ref = pos[first[mol]]
    d = pos - ref
    pos = ref + d - box * np.round(d / box)
    cen = np.stack([np.bincount(mol, pos[:, k], minlength=n_mol) for k in range(3)], axis=1) / cnt[:, None]

    tp = np.mod(pos[is_tail], box)
    tp[tp >= box] = 0.0
    tm = mol[is_tail]
    tree = cKDTree(tp, boxsize=box)
    pares = tree.query_pairs(cutoff, output_type="ndarray")
    if len(pares) == 0:
        return []
    a, b = tm[pares[:, 0]], tm[pares[:, 1]]
    k = a != b
    a, b = a[k], b[k]
    g = coo_matrix((np.ones(len(a), dtype=np.int8), (a, b)), shape=(n_mol, n_mol)).tocsr()
    ncomp, lab = connected_components(g, directed=False)
    tam = np.bincount(lab, minlength=ncomp)

    # cuentas de cada molecula (para agrupar rapido)
    orden = np.argsort(mol, kind="stable")
    ini = np.concatenate([[0], np.cumsum(cnt)[:-1]]).astype(int)

    res = []
    for c in np.where(tam >= min_mic)[0]:
        miembros = np.where(lab == c)[0]
        bfs, pred = breadth_first_order(g, miembros[0], directed=False, return_predecessors=True)
        U = np.empty((n_mol, 3))
        U[bfs[0]] = cen[bfs[0]]
        for j in bfs[1:]:
            p = pred[j]
            U[j] = cen[j] - box * np.round((cen[j] - U[p]) / box)
        pts = []
        for j in miembros:
            idx = orden[ini[j]:ini[j] + cnt[j]]
            pts.append(pos[idx] + (U[j] - cen[j]))
        pts = np.vstack(pts)
        pts = pts - pts.mean(axis=0)
        S = pts.T @ pts / len(pts)
        l1, l2, l3 = np.linalg.eigvalsh(S)
        s = l1 + l2 + l3
        kap2 = 1.0 - 3.0 * (l1 * l2 + l2 * l3 + l3 * l1) / s ** 2
        res.append((len(miembros), np.sqrt(s), kap2, np.sqrt(l3 / l1), np.sqrt(l3 / l2)))
    res.sort(key=lambda r: -r[0])
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--top", required=True, help="topologia con nombres (npt.gro)")
    ap.add_argument("--traj", help="trayectoria (md.xtc); si falta usa solo --top")
    ap.add_argument("--cutoff", type=float, default=0.76, help="corte cola-cola en nm (0.76)")
    ap.add_argument("--min-micela", type=int, default=10)
    ap.add_argument("--begin", type=float, default=0.0, help="ns desde donde analizar")
    ap.add_argument("--end", type=float, default=None)
    ap.add_argument("--step", type=int, default=1, help="usar 1 de cada k fotogramas")
    ap.add_argument("--out", default="forma.csv")
    a = ap.parse_args()

    import MDAnalysis as mda

    u = mda.Universe(a.top, a.traj) if a.traj else mda.Universe(a.top)
    sel = u.select_atoms("resname CTAB")
    if len(sel) == 0:
        sys.exit("no hay resname CTAB")
    names = sel.names
    is_tail = np.isin(names, TAIL)
    _, mol = np.unique(sel.resindices, return_inverse=True)
    n_mol = mol.max() + 1
    cnt = np.bincount(mol, minlength=n_mol)
    first = np.concatenate([[0], np.cumsum(cnt)[:-1]]).astype(int)
    if not (np.diff(mol) >= 0).all():
        sys.exit("las cuentas de cada molecula deben ser contiguas")

    marcos, tiempos = [], []
    for ts in u.trajectory[::a.step]:
        t_ns = ts.time / 1000.0
        if t_ns < a.begin or (a.end is not None and t_ns > a.end):
            continue
        box = ts.dimensions[:3] / 10.0
        marcos.append(forma_fotograma(sel.positions / 10.0, box, mol, n_mol, is_tail, first, cnt,
                                      a.cutoff, a.min_micela))
        tiempos.append(t_ns)
    if not tiempos:
        sys.exit("ningun fotograma en el rango pedido")

    with open(a.out, "w") as f:
        f.write("t_ns,rango,N,Rg_nm,kappa2,ejes_l3_l1,ejes_l3_l2\n")
        for t, m in zip(tiempos, marcos):
            for i, r in enumerate(m):
                f.write(f"{t:.3f},{i + 1},{r[0]},{r[1]:.4f},{r[2]:.4f},{r[3]:.4f},{r[4]:.4f}\n")

    moda = Counter(len(m) for m in marcos).most_common(1)[0][0]
    ok = [m for m in marcos if len(m) == moda]
    print(f"{n_mol} CTAB, {len(tiempos)} fotogramas ({tiempos[0]:.1f}-{tiempos[-1]:.1f} ns); "
          f"{moda} micelas en {len(ok)} fotogramas (los demas se omiten del promedio)")
    if moda == 0:
        return
    arr = np.array(ok)  # (fotogramas, micelas, 5)
    med = arr.mean(axis=0)
    dev = arr.std(axis=0)
    print(f"\n{'rango':>5} {'N':>7} {'Rg (nm)':>9} {'kappa2':>13} {'sqrt(l3/l1)':>14} {'sqrt(l3/l2)':>14}")
    for i in range(moda):
        print(f"{i + 1:5d} {med[i, 0]:7.1f} {med[i, 1]:9.2f} "
              f"{med[i, 2]:7.3f}+-{dev[i, 2]:.3f} {med[i, 3]:8.2f}+-{dev[i, 3]:.2f} {med[i, 4]:8.2f}+-{dev[i, 4]:.2f}")
    print(f"\nCSV por micela y fotograma: {a.out}")
    print("referencia: kappa2 0 esfera; 0.25 elipsoide 2:1:1; 0.53 elipsoide 3:1:1 (varilla corta)")


if __name__ == "__main__":
    main()
