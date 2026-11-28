"""Check the substitution tests (Step 2, Lemmas 3-7).

Part 1: the root-of-unity substitutions are computed correctly. For small n,
W(c; y) is expanded directly and evaluated at a random point of the form
(z's, orbit O(b, r), ...), and compared with the closed-form series in spec.py.

Part 2: every closed-form coefficient stated in Lemmas 3-7 equals the
coefficient computed by direct expansion:
  Lemma 3: [r^c] W(c; O(b, r)) = T(b, c), and T(b, c) = 1 (mod b)
  Lemma 4: [r^(c-3) s^3] W(c; O(2, r), O(3, s)) = (1 - 3 m_3) T(2, c - 3), nonzero
  Lemma 5: [z r^(c-1)] W(c; z, O(2, r)) = (1 - m_1) T(2, c - 1)
           [z^3 r^(c-3)] = S(3) T(2, c - 3) when m_2 = 0
  Lemma 6: [z^t s^(c-t)] W(c; z, O(3, s)) = S(t) (mod 3), and = S(t) T(3, c - t) for t in {1, 2}
  Lemma 7: the two-variable formula counted from the complement

Usage: python3 check_lemmas3to7.py [N]     (default N = 14, as in the README)
"""
import cmath
import random
import sys
from sn import partitions
from poly import W, evalp
from spec import Wspec, subsets_le, T, S


def part1(nmax=10):
    random.seed(1)
    cnt = 0
    configs = [(0, (2,)), (1, (2,)), (0, (3,)), (1, (3,)), (0, (2, 3)), (2, (2,)), (0, (4,))]
    for n in range(2, nmax + 1):
        for mu in partitions(n):
            for c in range(n):
                a = n - c
                for q, orbits in configs:
                    k = q + sum(orbits)
                    if k > a:
                        continue
                    Wy = W(mu, c, k)
                    zs = [complex(random.random(), random.random()) for _ in range(q)]
                    rs = [complex(random.random(), random.random()) for _ in orbits]
                    pt = list(zs)
                    for b, r in zip(orbits, rs):
                        pt += [r * cmath.exp(2j * cmath.pi * t / b) for t in range(b)]
                    pt += [0] * (k - len(pt))
                    v1 = evalp(Wy, pt)
                    v2 = evalp(Wspec(mu, c, q, orbits), zs + rs)
                    if abs(v1 - v2) > 1e-6 * (1 + abs(v1)):
                        raise SystemExit(f"Part 1 MISMATCH {mu} c={c} q={q} orbits={orbits}")
                    cnt += 1
    print(f"Part 1: {cnt} substitutions agree with direct evaluation", flush=True)


def part2(N):
    bad = 0
    cnt = 0
    for n in range(2, N + 1):
        for mu in partitions(n):
            m = mu.count
            for c in range(n):
                a = n - c
                # Lemma 3
                for b in range(2, a + 1):
                    if c % b == 0:
                        v = Wspec(mu, c, 0, (b,)).get((c,), 0)
                        pred = T(mu, b, c)
                        cnt += 1
                        if v != pred or pred % b != 1 % b:
                            bad += 1; print("Lemma 3", mu, c, b, v, pred)
                # Lemma 4
                if c % 2 == 1 and c >= 3 and a >= 5:
                    v = Wspec(mu, c, 0, (2, 3)).get((c - 3, 3), 0)
                    pred = (1 - 3 * m(3)) * T(mu, 2, c - 3)
                    cnt += 1
                    if v != pred or v == 0:
                        bad += 1; print("Lemma 4", mu, c, v, pred)
                # Lemma 5
                if c % 2 == 1 and a >= 3:
                    P = Wspec(mu, c, 1, (2,))
                    v = P.get((1, c - 1), 0); pred = (1 - m(1)) * T(mu, 2, c - 1)
                    cnt += 1
                    if v != pred:
                        bad += 1; print("Lemma 5a", mu, c, v, pred)
                    if m(2) == 0 and c >= 3:
                        v = P.get((3, c - 3), 0); pred = S(mu, 3) * T(mu, 2, c - 3)
                        cnt += 1
                        if v != pred:
                            bad += 1; print("Lemma 5b", mu, c, v, pred)
                # Lemma 6
                if a >= 4:
                    P = Wspec(mu, c, 1, (3,))
                    for t in range(c % 3, c + 1, 3):
                        v = P.get((t, c - t), 0)
                        cnt += 1
                        if (v - S(mu, t)) % 3 != 0:
                            bad += 1; print("Lemma 6 mod 3", mu, c, t, v, S(mu, t))
                        if t == c % 3 and t in (1, 2):
                            pred = S(mu, t) * T(mu, 3, c - t)
                            cnt += 1
                            if v != pred:
                                bad += 1; print("Lemma 6 exact", mu, c, t, v, pred)
                # Lemma 7
                if a >= 2:
                    P = W(mu, c, 2)
                    l = len(mu)
                    for al in range(c + 1):
                        v = P.get((al, c - al), 0)
                        tot = -1
                        for U in subsets_le(mu, list(range(l)), a - 2):
                            uu = sum(mu[i] for i in U)
                            rest = [i for i in range(l) if i not in U]
                            Ks = subsets_le(mu, rest, al + a - 1 - uu)
                            tot += (-1) ** len(U) * sum(1 for K in Ks if sum(mu[i] for i in K) >= al + 1)
                        pred = (-1) ** l * tot
                        cnt += 1
                        if v != pred:
                            bad += 1; print("Lemma 7", mu, c, al, v, pred)
        print(f"n = {n} done ({cnt} checks so far)", flush=True)
    return cnt, bad


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 14
    part1()
    cnt, bad = part2(N)
    print(f"Lemmas 3-7 check: {cnt} checks,", "PASS" if bad == 0 else f"FAIL ({bad})")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
