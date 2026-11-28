"""Specialized W_c: free variables z_1..z_q and root-of-unity orbits (b_i with scale r_i).
Returns an integer polynomial in (z_1..z_q, r_1..r_t)."""
from poly import *
from itertools import combinations
def Wspec(mu, c, q, orbits):
    nv = q + len(orbits)
    num = const(1, nv)
    for m in mu:
        if m > c: continue
        term = {}
        for j in range(q):
            term = padd(term, mono([m if i == j else 0 for i in range(nv)]))
        for i, b in enumerate(orbits):
            if m % b == 0:
                term = padd(term, mono([m if t == q + i else 0 for t in range(nv)], b))
        num = padd(num, pmul(num, term, maxdeg=c), -1)
    # divide by prod (1-z_j) prod (1-r_i^{b_i}) : multiply by geometric series
    res = num
    for j in range(q):
        ser = {tuple(e if t == j else 0 for t in range(nv)): 1 for e in range(c + 1)}
        res = pmul(res, ser, maxdeg=c)
    for i, b in enumerate(orbits):
        ser = {tuple(b * e if t == q + i else 0 for t in range(nv)): 1 for e in range(c // b + 1)}
        res = pmul(res, ser, maxdeg=c)
    return homog(res, c)

def subsets_le(mu, idx, L):
    """all subsets K of index list idx with sum <= L"""
    out = []
    def rec(i, s, K):
        if i == len(idx):
            out.append(tuple(K)); return
        rec(i + 1, s, K)
        if s + mu[idx[i]] <= L:
            rec(i + 1, s + mu[idx[i]], K + [idx[i]])
    rec(0, 0, [])
    return out

def T(mu, b, L, exclude=()):
    idx = [i for i in range(len(mu)) if mu[i] % b == 0 and i not in exclude]
    return sum((-b) ** len(K) for K in subsets_le(mu, idx, L))

def S(mu, t):
    if t < 0: return 0
    return sum((-1) ** len(K) for K in subsets_le(mu, list(range(len(mu))), t))
