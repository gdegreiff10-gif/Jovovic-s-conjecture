"""Check Lemma 1 (the reduction) as an identity of polynomials.

For every mu |- n, every c with a = n - c >= 1, and every k <= min(a, K):

  W(c; y_1..y_k) = (-1)^c * sum_{kappa |- c, kappa_1 <= k}
                       chi^{(a, kappa)}(mu) * s_{kappa'}(y_1..y_k).

The left side is expanded directly from its generating function (poly.W);
the right side uses character values from sn.py and Schur polynomials from
the Jacobi-Trudi determinant.

Usage: python3 check_lemma1.py [N] [K]     (defaults N = 13, K = 5, as in the README)
"""
import sys
from sn import partitions, col, conj
from poly import W, schur, padd


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 13
    KMAX = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    checked = 0
    failures = 0
    for n in range(2, N + 1):
        for mu in partitions(n):
            C = col(mu)
            for c in range(0, n):
                a = n - c
                for k in range(1, min(a, KMAX) + 1):
                    lhs = W(mu, c, k)
                    rhs = {}
                    for kap in partitions(c):
                        if kap and kap[0] > k:
                            continue
                        ch = C.get((a,) + kap, 0)
                        if ch:
                            rhs = padd(rhs, schur(conj(kap), k), ch * (-1) ** c)
                    if lhs != rhs:
                        failures += 1
                        print("MISMATCH", mu, "c =", c, "k =", k)
                    checked += 1
        print(f"n = {n} done ({checked} cases so far)", flush=True)
    print(f"Lemma 1 check: {checked} cases,", "PASS" if failures == 0 else f"FAIL ({failures})")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
