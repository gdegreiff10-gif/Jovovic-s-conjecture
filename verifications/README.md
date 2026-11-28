# Verifications

These scripts are the computer checks described in the main README's section "How it was checked by computer". They check the proof's statements for small n. They do not replace a proof for all n.

Requirements: Python 3, standard library only. Run each script from inside this folder.

## Scripts

| Script | What it checks | Default range | Runtime |
| --- | --- | --- | --- |
| `check_theorem2.py` | Theorem 2 against full character-table columns: the first parts that never occur in a nonzero row are exactly the two exceptions | every μ with n ≤ 22 | about 12 s |
| `check_min_nonzeros.py` | Theorem 1 directly: the fewest nonzero entries in a column is n − 1, attained only at (n − 1, 1) for n ≥ 4 | n ≤ 18 | about 2 s |
| `check_lemma1.py` | Lemma 1 as a polynomial identity | n ≤ 13, up to 5 variables | about 40 s |
| `check_lemmas3to7.py` | The root-of-unity substitutions, and every closed-form coefficient in Lemmas 3–7 | n ≤ 14 | about 5 min |
| `check_case_analysis.py` | Step 3's case analysis run as a program: it certifies every first part except the two exceptions | every μ with n ≤ 45 | about 30 s |
| `check_binary.py` | The binary columns of Step 4: first part n − 4 has at least two nonzero rows | n = 3, 7, 15, 31, 63 | under 1 s |

Each script takes an optional upper limit as its first argument, for example `python3 check_theorem2.py 24`. Each prints a final line ending in `PASS` or `FAIL` and exits with status 0 on success.

Runtimes were measured on one CPU core; larger limits grow quickly.

## Shared code

- `sn.py` computes a column of the S_n character table exactly with the Murnaghan–Nakayama rule.
- `poly.py` is a small integer-polynomial toolkit. It expands W(c; y₁, …, yₖ) directly from its generating function and builds Schur polynomials from the Jacobi–Trudi determinant.
- `spec.py` computes W(c) after the root-of-unity substitutions of Step 2, and the quantities S(t) and T(b, L).

## Results on Nov 28, 2026

| Script | Final line of output |
| --- | --- |
| `check_theorem2.py` | Theorem 2 check: PASS |
| `check_min_nonzeros.py` | Minimum check: PASS |
| `check_lemma1.py` | Lemma 1 check: 16089 cases, PASS |
| `check_lemmas3to7.py` | Lemmas 3-7 check: 59201 checks, PASS |
| `check_case_analysis.py` | Case analysis check: PASS |
| `check_binary.py` | Binary check: PASS |
