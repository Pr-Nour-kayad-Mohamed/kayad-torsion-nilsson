#!/usr/bin/env python3
"""Audit elementaire de codes CSS (HX, HZ) : commutation, k = n - rang_F2(HX) - rang_F2(HZ), poids.
NB : aucun test de 2-torsion n'est fait ici ; il exige un complexe de chaines entier avec d d = 0 sur Z."""
import numpy as np

def rank_gf2(M):
    M = (np.asarray(M, dtype=np.uint8) & 1).copy(); r = 0
    for c in range(M.shape[1]):
        piv = np.nonzero(M[r:, c])[0]
        if piv.size == 0: continue
        p = r + piv[0]; M[[r, p]] = M[[p, r]]
        rows = np.nonzero(M[:, c])[0]
        for i in rows:
            if i != r: M[i] ^= M[r]
        r += 1
        if r == M.shape[0]: break
    return r

def audit_css(HX, HZ, name="code"):
    HX = np.asarray(HX, dtype=np.int64) & 1; HZ = np.asarray(HZ, dtype=np.int64) & 1
    assert HX.shape[1] == HZ.shape[1]
    n = HX.shape[1]; rx, rz = rank_gf2(HX), rank_gf2(HZ)
    return dict(name=name, n=n, commute=bool(np.all((HX @ HZ.T) % 2 == 0)), rank_X=rx, rank_Z=rz, k=n - rx - rz,
                max_row_weight=int(max(HX.sum(1).max(), HZ.sum(1).max())),
                max_col_weight=int(max(HX.sum(0).max(), HZ.sum(0).max())))

def toric(L):
    n, m = 2 * L * L, L * L
    HX = np.zeros((m, n), int); HZ = np.zeros((m, n), int)
    h = lambda x, y: (y % L) * L + (x % L); v = lambda x, y: L * L + (y % L) * L + (x % L)
    for y in range(L):
        for x in range(L):
            i = y * L + x
            for e in (h(x, y), h(x - 1, y), v(x, y), v(x, y - 1)): HX[i, e] = 1
            for e in (h(x, y), h(x, y + 1), v(x, y), v(x + 1, y)): HZ[i, e] = 1
    return HX, HZ

if __name__ == "__main__":
    H = np.array([[1,0,1,0,1,0,1],[0,1,1,0,0,1,1],[0,0,0,1,1,1,1]])
    print(audit_css(H, H, "Steane [[7,1,3]]"))
    for L in (3, 4, 5):
        print(audit_css(*toric(L), f"Torique {L}x{L}"))
