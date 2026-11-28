"""Run the case analysis of Step 3 as a program.

For each mu and each first part a, it decides which lemma certifies that some
row with first part a is nonzero, using only the closed-form values the
lemmas give (subset-sum counts, hook values S(t), and the T(b, L) factors).
It then checks that the certified first parts are exactly all of 1..n except
the two exceptions of Theorem 2. This tests that the case split is complete;
the lemma values themselves are checked in check_lemmas3to7.py.

Usage: python3 check_case_analysis.py [N]     (default N = 45, as in the README)
"""

import sys

def subset_counts(mu, n):
    N = [0] * (n + 1); N[0] = 1
    for m in mu:
        for s in range(n, m - 1, -1):
            N[s] += N[s - m]
    return N

def signed_partial(mu, n):
    # S_t = sum_{K: |mu_K|<=t} (-1)^{|K|} = coeff of eps^t in prod(1-eps^m)/(1-eps)
    f = [0] * (n + 1); f[0] = 1
    for m in mu:
        for s in range(n, m - 1, -1):
            f[s] -= f[s - m]
    S = []; acc = 0
    for t in range(n + 1):
        acc += f[t]; S.append(acc)
    return S

def certify(mu):
    n = sum(mu); m1 = mu.count(1); m2 = mu.count(2)
    cert = {}
    S = signed_partial(mu, n)
    for a in range(1, n + 1):
        c = n - a
        if a == n: cert[a] = "trivial (n)"; continue
        if a == n - 1:
            if m1 != 1: cert[a] = "chi=(m1-1)"
            continue
        if 2 <= c <= a: cert[a] = "A(b=c)"; continue
        if a == 1: cert[a] = "sign"; continue
        if c % 2 == 0: cert[a] = "A(b=2)"; continue
        if a >= 5: cert[a] = "B"; continue
        if a == 2:
            N = subset_counts(mu, n)
            if any(N[s] != 1 for s in range(1, n)): cert[a] = "C(a=2)"
            continue
        if m1 != 1: cert[a] = "D1"; continue
        nu = list(mu); nu.remove(1)
        Nn = subset_counts(nu, n)
        if a == 3:
            if any(Nn[x] + Nn[x + 1] + Nn[x + 2] != 1 for x in range(0, c + 1)): cert[a] = "C(a=3)"; continue
            if m2 == 0 and S[3] != 0: cert[a] = "D3"; continue
            continue
        if a == 4:
            if c % 3 == 0: cert[a] = "A(b=3)"; continue
            if c % 3 == 2 and S[2] != 0: cert[a] = "E-extreme"; continue
            # Lemma C with a=4
            Nr = None
            if m2 >= 1:
                mu2 = list(mu); mu2.remove(2); Nr = subset_counts(mu2, n)
            ok = False
            for s in range(1, n - 2):
                D = sum(Nn[x] for x in (s - 1, s, s + 1, s + 2) if 0 <= x <= n) - (m2 * Nr[s] if m2 else 0)
                if D != 1: ok = True; break
            if ok: cert[a] = "C(a=4)"; continue
            if any(S[t] % 3 != 0 for t in range(c % 3, c + 1, 3)): cert[a] = "E-mod3"; continue
            continue
    return cert

def is_binary(mu):
    return sorted(mu) == [2 ** i for i in range(len(mu))]

if __name__ == "__main__":
    from sn import partitions
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 45
    total_fail = 0
    for n in range(3, N + 1):
        fails = 0; used = {}
        for mu in partitions(n):
            cert = certify(mu)
            missing = sorted(set(range(1, n + 1)) - set(cert))
            expected = ([n - 1] if mu.count(1) == 1 else []) + ([2] if is_binary(mu) and n > 3 else [])
            if missing != sorted(set(expected)):
                fails += 1; print("UNCERTIFIED", n, mu, missing)
            for v in cert.values():
                key = v.split("(")[0].strip()
                used[key] = used.get(key, 0) + 1
        total_fail += fails
        print(f"n = {n}: uncertified beyond the exceptions = {fails}; lemma usage {dict(sorted(used.items()))}", flush=True)
    print("Case analysis check:", "PASS" if total_fail == 0 else f"FAIL ({total_fail})")
    sys.exit(1 if total_fail else 0)
