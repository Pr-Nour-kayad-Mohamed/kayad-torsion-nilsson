#!/usr/bin/env python3
"""Torsion de Reidemeister tordue sur complexe simplicial 2-tronque (U(1) plat).
Conventions coherentes : (d0 f)_ij = f_j - z_ij f_i ;  (d1 a)_ijk = a_jk - a_ik + z_jk a_ij ;
platitude z_ik = z_ij z_jk  =>  d1 d0 = 0.  Le script verifie d1 d0 = 0, la platitude et chi(K).
La torsion de Reidemeister n'est definie que si le complexe tordu est acyclique, ce qui exige chi(K)=0."""
import numpy as np

def build_complex(V, raw_edges):
    edges = sorted({(min(u, v), max(u, v)) for u, v in raw_edges})
    eid = {e: i for i, e in enumerate(edges)}
    adj = [set() for _ in range(V)]
    for u, v in edges:
        adj[u].add(v); adj[v].add(u)
    tris = [(i, j, k) for (i, j) in edges for k in sorted(adj[i] & adj[j]) if k > j]
    return edges, eid, tris

def phases_from_directed(edges, directed):
    """directed: dict {(a,b): theta} pour des aretes orientees a->b ; renvoie phases sur (min,max)."""
    out = {}
    for (a, b), th in directed.items():
        out[(a, b)] = th if a < b else None
    ph = {}
    for (a, b), th in directed.items():
        ph[(min(a, b), max(a, b))] = th if a < b else -th
    return ph

def operators(V, edges, eid, tris, ph):
    E, T = len(edges), len(tris)
    z = {e: np.exp(1j * ph[e]) for e in edges}
    d0 = np.zeros((E, V), complex); d1 = np.zeros((T, E), complex)
    for r, (u, v) in enumerate(edges):
        d0[r, u] = -z[(u, v)]; d0[r, v] = 1.0
    flat = 0.0
    for r, (i, j, k) in enumerate(tris):
        flat = max(flat, abs(z[(i, j)] * z[(j, k)] - z[(i, k)]))
        d1[r, eid[(j, k)]] = 1.0; d1[r, eid[(i, k)]] = -1.0; d1[r, eid[(i, j)]] = z[(j, k)]
    return d0, d1, flat

def analyse(V, edges, eid, tris, ph, tol=1e-9):
    d0, d1, flat = operators(V, edges, eid, tris, ph)
    chain_err = float(np.linalg.norm(d1 @ d0)) if len(tris) else 0.0
    E, T = len(edges), len(tris)
    L0 = d0.conj().T @ d0
    L1 = d0 @ d0.conj().T + (d1.conj().T @ d1 if T else 0)
    L2 = d1 @ d1.conj().T if T else np.zeros((0, 0))
    def si(L):
        if L.size == 0: return 0, 0.0
        w = np.linalg.eigvalsh(L); p = w[w > tol]
        return int(np.sum(w <= tol)), float(np.sum(np.log(p)))
    b0, l0 = si(L0); b1, l1 = si(L1); b2, l2 = si(L2)
    chi = V - E + T
    acyclic = (b0, b1, b2) == (0, 0, 0)
    return dict(chi=chi, betti_U=(b0, b1, b2), acyclic=acyclic, ln_tau=0.5 * l1 - l2,
                flat_err=flat, chain_err=chain_err)

def ring(n):
    return build_complex(n, [(i, (i + 1) % n) for i in range(n)])

def torus(L):
    idx = lambda x, y: (y % L) * L + (x % L)
    raw = []
    for y in range(L):
        for x in range(L):
            raw += [(idx(x, y), idx(x + 1, y)), (idx(x, y), idx(x, y + 1)), (idx(x, y), idx(x + 1, y + 1))]
    return build_complex(L * L, raw), idx

def ring_phases(n, edges, flux, gauge):
    d = {(i, (i + 1) % n): (gauge[(i + 1) % n] - gauge[i]) for i in range(n)}
    d[(n - 1, 0)] += flux
    return phases_from_directed(edges, d)

def torus_phases(L, edges, idx, a, b, gauge):
    d = {}
    for y in range(L):
        for x in range(L):
            for (dx, dy, th) in ((1, 0, a / L), (0, 1, b / L), (1, 1, (a + b) / L)):
                s, t = idx(x, y), idx(x + dx, y + dy)
                d[(s, t)] = th + gauge[t] - gauge[s]
    return phases_from_directed(edges, d)

if __name__ == "__main__":
    rng = np.random.default_rng(2026)
    print("== Anneau n=14 (chi=0) : tau = |1 - e^{i Phi}| ==")
    n = 14; (edges, eid, tris) = ring(n); g = rng.uniform(-1, 1, n)
    for Phi in (0.0, 0.1, 0.5, 1.0, 2.0, 3.0):
        r = analyse(n, edges, eid, tris, ring_phases(n, edges, Phi, g))
        print(f"Phi={Phi:4.1f} chi={r['chi']} Betti_U={r['betti_U']} ln_tau={r['ln_tau']:+.6f} "
              f"ln|1-e^iPhi|={np.log(abs(1-np.exp(1j*Phi))) if Phi else float('nan'):+.6f} chain_err={r['chain_err']:.1e}")
    print("== Tore triangule 4x4 (chi=0) : tau=1 attendu ==")
    (edges, eid, tris), idx = torus(4); g = rng.uniform(-1, 1, 16)
    for a, b in ((0.7, 0.3), (1.5, 2.2), (3.0, 0.1)):
        r = analyse(16, edges, eid, tris, torus_phases(4, edges, idx, a, b, g))
        print(f"V,E,T=16,{len(edges)},{len(tris)} (a,b)=({a},{b}) chi={r['chi']} Betti_U={r['betti_U']} ln_tau={r['ln_tau']:+.2e} flat={r['flat_err']:.1e} chain_err={r['chain_err']:.1e}")
    print("== IEEE 14-bus (20 branches) ==")
    ieee = [(0,1),(0,4),(1,2),(1,3),(1,4),(2,3),(3,4),(3,6),(3,8),(4,5),(5,10),(5,11),(5,12),(6,7),(6,8),(8,9),(8,13),(9,10),(11,12),(12,13)]
    edges, eid, tris = build_complex(14, ieee)
    r = analyse(14, edges, eid, tris, {e: 0.0 for e in edges})
    print("V,E,T =", 14, len(edges), len(tris), "chi =", r['chi'], "Betti non tordus =", r['betti_U'])
    print("=> chi != 0 : aucun fibre plat U(1) ne rend ce complexe acyclique ; torsion de Reidemeister non definie.")
