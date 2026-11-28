"""Tiny multivariate integer polynomial toolkit (dict: exponent tuple -> int)."""
from itertools import product
from math import comb


def padd(a, b, s=1):
    r = dict(a)
    for k, v in b.items():
        r[k] = r.get(k, 0) + s * v
        if r[k] == 0:
            del r[k]
    return r


def pmul(a, b, maxdeg=None):
    r = {}
    for ka, va in a.items():
        da = sum(ka)
        for kb, vb in b.items():
            if maxdeg is not None and da + sum(kb) > maxdeg:
                continue
            k = tuple(x + y for x, y in zip(ka, kb))
            r[k] = r.get(k, 0) + va * vb
    return {k: v for k, v in r.items() if v != 0}


def homog(a, d):
    return {k: v for k, v in a.items() if sum(k) == d}


def const(c, nv):
    return {(0,) * nv: c} if c else {}


def mono(exps, c=1):
    return {tuple(exps): c}


def p_m(m, nv):
    return {tuple(m if j == i else 0 for j in range(nv)): 1 for i in range(nv)}


def h_m(m, nv):
    if m < 0:
        return {}
    res = {}

    def rec(i, left, cur):
        if i == nv - 1:
            res[tuple(cur + [left])] = 1
            return
        for e in range(left + 1):
            rec(i + 1, left - e, cur + [e])
    if nv == 0:
        return {(): 1} if m == 0 else {}
    rec(0, m, [])
    return res


def W(mu, c, nv):
    """W_c(y_1..y_nv) = degree-c part of prod_i (1 - p_{mu_i}(y)) / prod_j (1 - y_j)."""
    num = const(1, nv)
    for m in mu:
        if m > c:
            continue  # term p_m has degree > c, irrelevant
        num = padd(num, pmul(num, p_m(m, nv), maxdeg=c), -1)
    res = {}
    for k, v in num.items():
        d = sum(k)
        if d > c:
            continue
        for k2 in h_m(c - d, nv):
            kk = tuple(x + y for x, y in zip(k, k2))
            res[kk] = res.get(kk, 0) + v
    return {k: v for k, v in res.items() if v != 0}


def det(M):
    n = len(M)
    if n == 0:
        return None
    if n == 1:
        return M[0][0]
    tot = {}
    for j in range(n):
        minor = [row[:j] + row[j + 1:] for row in M[1:]]
        d = det(minor)
        if not M[0][j] or not d:
            continue
        tot = padd(tot, pmul(M[0][j], d), -1 if j % 2 else 1)
    return tot


def schur(lam, nv):
    lam = [x for x in lam if x > 0]
    if len(lam) > nv:
        return {}
    if not lam:
        return const(1, nv)
    L = len(lam)
    M = [[h_m(lam[i] - i + j, nv) for j in range(L)] for i in range(L)]
    return det(M)


def evalp(a, pt):
    tot = 0
    for k, v in a.items():
        t = v
        for x, e in zip(pt, k):
            t *= x ** e
        tot += t
    return tot
