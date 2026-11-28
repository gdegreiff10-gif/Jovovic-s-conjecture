"""Columns of the S_n character table via the Murnaghan-Nakayama rule.

col(mu) returns dict {lambda: chi^lambda(mu)} with only nonzero entries.
Partitions are weakly decreasing tuples without zeros.
"""
from functools import lru_cache


def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield ()
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield (k,) + rest


def add_strips(lam, m):
    """All (nu, sign) with nu/lam a border strip of size m."""
    L = len(lam) + m  # enough room
    lam_p = list(lam) + [0] * (L - len(lam))
    beta = [lam_p[i] + (L - 1 - i) for i in range(L)]  # strictly decreasing
    bset = set(beta)
    out = []
    for idx, b in enumerate(beta):
        t = b + m
        if t in bset:
            continue
        # beads strictly between b and t
        between = sum(1 for c in beta if b < c < t)
        newbeta = sorted([c for c in beta if c != b] + [t], reverse=True)
        nu = tuple(newbeta[i] - (L - 1 - i) for i in range(L))
        nu = tuple(x for x in nu if x > 0)
        out.append((nu, -1 if between % 2 else 1))
    return out


@lru_cache(maxsize=None)
def col(mu):
    """Column of the character table indexed by cycle type mu (tuple)."""
    if len(mu) == 0:
        return {(): 1}
    m = mu[0]
    prev = col(mu[1:])
    res = {}
    for tau, c in prev.items():
        for nu, s in add_strips(tau, m):
            res[nu] = res.get(nu, 0) + s * c
    return {k: v for k, v in res.items() if v != 0}


def conj(lam):
    if not lam:
        return ()
    return tuple(sum(1 for x in lam if x > j) for j in range(lam[0]))
