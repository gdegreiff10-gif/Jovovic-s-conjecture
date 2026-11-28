"""Check Theorem 2 against full character-table columns.

Theorem 2: for every mu |- n and every 1 <= a <= n, some lambda |- n with
first part lambda_1 = a has chi^lambda(mu) != 0, except exactly when
  * a = n - 1 and mu has exactly one part equal to 1, or
  * a = 2 and mu = (2^(k-1), ..., 4, 2, 1).

Columns are computed exactly with the Murnaghan-Nakayama rule (sn.py).

Usage: python3 check_theorem2.py [N]     (default N = 22, as in the README)
"""
import sys
from sn import partitions, col


def is_binary(mu):
    return sorted(mu) == [2 ** i for i in range(len(mu))]


def expected_missing(mu):
    n = sum(mu)
    miss = set()
    if mu.count(1) == 1:
        miss.add(n - 1)
    if is_binary(mu):
        miss.add(2)
    return miss


def main():
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 22
    failures = 0
    for n in range(3, N + 1):
        count = 0
        for mu in partitions(n):
            firsts = {lam[0] for lam in col(mu)}
            missing = set(range(1, n + 1)) - firsts
            if missing != expected_missing(mu):
                failures += 1
                print("MISMATCH", n, mu, "missing", sorted(missing),
                      "expected", sorted(expected_missing(mu)))
            count += 1
        col.cache_clear()
        print(f"n = {n}: {count} columns checked", flush=True)
    print("Theorem 2 check:", "PASS" if failures == 0 else f"FAIL ({failures})")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
