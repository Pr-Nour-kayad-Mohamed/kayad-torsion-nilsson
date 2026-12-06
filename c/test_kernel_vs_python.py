#!/usr/bin/env python3
"""Compare grid_torsion_kernel.c (gcc, -fsanitize optionnel) au module Python de reference. Usage : python3 test_kernel_vs_python.py"""
import subprocess, sys, os, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(here, "..", "code"))
import grid_torsion_monitor as G
exe = os.path.join(here, "gtk_test")
cmd = ["gcc", "-O1", "-g", "-fsanitize=address,undefined", "-fno-sanitize-recover=all", "-std=c99", "-Wall", "-Wextra",
       "-DGRID_TORSION_MAIN", "-o", exe, os.path.join(here, "grid_torsion_kernel.c"), "-lm"]
assert subprocess.run(cmd).returncode == 0, "compilation"
def run_c(V, edges, eid, tris, ph):
    L = [f"{V} {len(edges)} {len(tris)}"] + [f"{u} {v} {np.cos(ph[(u,v)]):.17g} {np.sin(ph[(u,v)]):.17g}" for (u, v) in edges]
    L += [f"{i} {j} {k} {eid[(i,j)]} {eid[(j,k)]} {eid[(i,k)]}" for (i, j, k) in tris]
    p = subprocess.run([exe], input="\n".join(L) + "\n", capture_output=True, text=True); o = p.stdout.split()
    assert p.returncode == 0, p.stderr
    return int(o[0]), tuple(map(int, o[1:4])), float(o[4])
rng = np.random.default_rng(7); worst = 0.0; n_ok = 0
def check(name, V, ed, ei, tr, ph):
    global worst, n_ok
    a = G.analyse(V, ed, ei, tr, ph); rc, b, lt = run_c(V, ed, ei, tr, ph)
    assert b == a["betti_U"], (name, b, a["betti_U"])
    assert rc == (0 if a["acyclic"] else 1), (name, rc)
    if rc == 0: worst = max(worst, abs(lt - a["ln_tau"]))
    n_ok += 1; print(f"{name:28s} rc={rc} Betti_U={b} ln_tau_C={lt:+.10f} ln_tau_Py={a['ln_tau']:+.10f}")
ed, ei, tr = G.ring(14)
for Phi in (0.0, 0.1, 0.5, 1.0, 2.0, 3.0): check(f"ring14 Phi={Phi}", 14, ed, ei, tr, G.ring_phases(14, ed, Phi, rng.uniform(-1, 1, 14)))
(ed, ei, tr), idx = G.torus(4)
for a_, b_ in ((0.7, 0.3), (1.5, 2.2), (3.0, 0.1), (0.0, 0.0)): check(f"torus4 ({a_},{b_})", 16, ed, ei, tr, G.torus_phases(4, ed, idx, a_, b_, rng.uniform(-1, 1, 16)))
ieee = [(0,1),(0,4),(1,2),(1,3),(1,4),(2,3),(3,4),(3,6),(3,8),(4,5),(5,10),(5,11),(5,12),(6,7),(6,8),(8,9),(8,13),(9,10),(11,12),(12,13)]
ed, ei, tr = G.build_complex(14, ieee); g = rng.uniform(-1, 1, 14)
check("ieee14 jauge pure", 14, ed, ei, tr, {e: g[e[1]] - g[e[0]] for e in ed})
ed, ei, tr = G.ring(64); check("ring64 (taille max)", 64, ed, ei, tr, G.ring_phases(64, ed, 1.234, rng.uniform(-1, 1, 64)))
bad = [("u>=v", "3 3 0\n1 0 1 0\n0 2 1 0\n1 2 1 0\n"), ("V>NMAX", "65 1 0\n0 1 1 0\n"), ("non plat", "3 3 1\n0 1 1 0\n1 2 1 0\n0 2 0 1\n0 1 2 0 1 2\n")]
for name, s in bad:
    o = subprocess.run([exe], input=s, capture_output=True, text=True).stdout.split(); assert o[0] == "2", (name, o); print(f"entree invalide {name:10s} -> rc=2")
print(f"OK : {n_ok} cas compares, ecart max |ln_tau_C - ln_tau_Py| = {worst:.2e}")
os.remove(exe)
