"""Check the binary columns mu = (2^(k-1), ..., 4, 2, 1), n = 2^k - 1 (Step 4).

For these columns first parts 2 and n - 1 are missing, so the proof needs one
extra row. It shows first part n - 4 has at least two nonzero rows (k >= 4).
This script checks that directly, and that the column has >= n - 1 nonzero
entries.

Usage: python3 check_binary.py [KMAX]     (default KMAX = 6, i.e. n up to 63)
"""
import sys
from collections import Counter
from sn import col


def main():
    KMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    failures = 0
    for k in range(2, KMAX + 1):
        mu = tuple(2 ** i for i in range(k - 1, -1, -1))
        n = sum(mu)
        S = col(mu)
        firsts = Counter(lam[0] for lam in S)
        missing = sorted(set(range(1, n + 1)) - set(firsts))
        rows_n4 = firsts.get(n - 4, 0) if n > 4 else None
        ok = len(S) >= n - 1 and (k < 4 or rows_n4 >= 2)
        failures += not ok
        print(f"k = {k}, n = {n}: {len(S)} nonzero entries (need >= {n - 1}); "
              f"missing first parts {missing}; rows with first part n - 4: {rows_n4}  "
              f"{'ok' if ok else 'MISMATCH'}", flush=True)
    print("Binary check:", "PASS" if failures == 0 else f"FAIL ({failures})")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
