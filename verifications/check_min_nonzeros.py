"""Check Theorem 1 directly: the fewest nonzero entries in a column of the
S_n character table is n - 1, and (for n >= 4) only the column of cycle type
(n-1, 1) attains it.

Usage: python3 check_min_nonzeros.py [N]     (default N = 18, as in the README)
"""
import sys
from sn import partitions, col


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 18
    failures = 0
    for n in range(3, N + 1):
        counts = {mu: len(col(mu)) for mu in partitions(n)}
        m = min(counts.values())
        argmin = sorted(mu for mu, c in counts.items() if c == m)
        ok = (m == n - 1) and (n == 3 or argmin == [(n - 1, 1)])
        if not ok:
            failures += 1
        print(f"n = {n}: fewest nonzero entries = {m} (n - 1 = {n - 1}), "
              f"attained at {argmin}  {'ok' if ok else 'MISMATCH'}", flush=True)
        col.cache_clear()
    print("Minimum check:", "PASS" if failures == 0 else f"FAIL ({failures})")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
