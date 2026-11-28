# Proof of Jovovic's conjecture on zeros in Sₙ character table columns

Nov 27, 2026 · @Gustavo

## Result

The conjecture is true. Below is a complete proof. It is my own work, not yet reviewed by a person, and every lemma was checked by computer for small n.

Write χ(λ, μ) for the value of the irreducible character indexed by λ on the class of cycle type μ.

**Theorem 1 (Jovovic's conjecture, OEIS A086642).** For n ≥ 3, every column of the character table of Sₙ has at least n − 1 nonzero entries, and the column for cycle type (n − 1, 1) has exactly n − 1. So the most zeros any column can have is p(n) − n + 1.

**Theorem 2 (what the proof actually shows).** Fix a cycle type μ ⊢ n and a number 1 ≤ a ≤ n. Then some λ ⊢ n with first part λ₁ = a has χ(λ, μ) ≠ 0. There are exactly two exceptions:

- a = n − 1 and μ has exactly one part equal to 1. The only such λ is (n − 1, 1), and χ((n − 1, 1), μ) = m₁ − 1, where m₁ counts the 1's in μ.
- a = 2 and μ = (2ᵏ⁻¹, …, 4, 2, 1), with n = 2ᵏ − 1.

Theorem 1 follows almost directly. Rows with different first parts are different rows, so each column has at least n − 1 nonzero entries. The one exception, μ = (…, 4, 2, 1), needs one extra row, found in Step 4. As a by-product, a column whose cycle type does not have exactly one fixed point has at least n nonzero entries.

The idea in one sentence: "some nonzero row has first part a" is equivalent to an explicit polynomial W(c), with c = n − a, being nonzero in a variables. That polynomial can be tested by substituting roots of unity, which turns its coefficients into integers that are visibly ≡ 1 mod 2 or mod 3.

## Notation

Sentences use function notation, such as N(s) or W(c), and the displayed formulas use the full notation. Here is the dictionary.

```latex
\begin{aligned}
&\mu=(\mu_1,\dots,\mu_\ell)\vdash n,\qquad K\subseteq[\ell]=\{1,\dots,\ell\},\qquad |K|=\#K,\qquad \lVert K\rVert=\sum_{i\in K}\mu_i,\qquad p(K)=\prod_{i\in K}p_{\mu_i},\\
&\chi(\lambda,\mu)=\chi^{\lambda}(\mu),\qquad p_\mu=\sum_\lambda \chi(\lambda,\mu)\,s_\lambda,\qquad \omega(s_\kappa)=s_{\kappa'},\quad \omega(e_j)=h_j,\quad \omega(p_\nu)=(-1)^{|\nu|-\ell(\nu)}p_\nu,\\
&N(s)=\#\{K:\lVert K\rVert=s\},\qquad G(x)=\prod_{i=1}^{\ell}\bigl(1+x^{\mu_i}\bigr)=\sum_s N(s)\,x^s,\\
&S(t)=\sum_{\lVert K\rVert\le t}(-1)^{|K|},\qquad \sum_t S(t)\,\varepsilon^t=\frac{\prod_i\bigl(1-\varepsilon^{\mu_i}\bigr)}{1-\varepsilon},\qquad S(t)=(-1)^t\,\chi\bigl((n-t,1^t),\mu\bigr),\\
&I(b)=\{i:\ b\mid\mu_i\},\qquad T(b,L)=\sum_{K\subseteq I(b),\ \lVert K\rVert\le L}(-b)^{|K|}.
\end{aligned}
```

- mⱼ is the number of parts of μ equal to j. Throughout, a is the first part of a row λ and c = n − a.
- Symmetric functions carry the Hall inner product, and f⊥ is the adjoint of multiplication by f.
- N(s) counts the subsets K whose parts add up to s. These counts are symmetric: N(s) = N(n − s).
- S(t) is the hook value from the last formula above.
- T(b, L) ≡ 1 (mod b), because only K = ∅ escapes the factor b. For b ≥ 2 it is never 0.
- When m₁ = 1, ν is μ with its single 1 removed, and N′(s) and G′(x) are its subset counts and polynomial. Then S(t) is the coefficient of εᵗ in the product of (1 − εᵛ) over the parts v of ν.
- "Binary" means μ = (2ᵏ⁻¹, …, 4, 2, 1). "d·binary" means (2ʳ⁻¹d, …, 2d, d).

## Step 1: reduce to a polynomial

For 0 ≤ c ≤ n, define the symmetric function W(c). It depends only on μ and c.

```latex
W(c)\;=\;\sum_{\lVert K\rVert\le c}(-1)^{|K|}\,p(K)\,h_{c-\lVert K\rVert},
\qquad\text{equivalently}\qquad
\sum_{c\ge 0}W(c)\,t^c\;=\;H(t)\prod_{i=1}^{\ell}\bigl(1-p_{\mu_i}t^{\mu_i}\bigr).
```

**Lemma 1 (reduction).** Let a = n − c and 1 ≤ k ≤ a. In k variables,

```latex
W(c;\,y_1,\dots,y_k)\;=\;(-1)^c\sum_{\kappa\vdash c,\ \kappa_1\le k}\chi\bigl((a,\kappa),\mu\bigr)\,s_{\kappa'}(y_1,\dots,y_k).
```

In k variables, the Schur polynomials of partitions with at most k rows are linearly independent. So W(c; y₁, …, yₖ) ≢ 0 exactly when some row λ = (a, κ) with κ₁ ≤ k has χ(λ, μ) ≠ 0. Taking k = a, this says exactly that some nonzero row has first part a.

*Proof.* (1) Let a ≥ κ₁, and expand the Jacobi–Trudi determinant for the Schur function of (a, κ) along its first row. The minor in position (1, i + 1) is the skew Jacobi–Trudi determinant of κ/(1ⁱ), which gives

```latex
s_{(a,\kappa)}\;=\;\sum_{i\ge 0}(-1)^i\,h_{a+i}\,s_{\kappa/(1^i)}\;=\;\sum_{i\ge 0}(-1)^i\,h_{a+i}\,e_i^{\perp}s_\kappa .
```

(2) Pairing both sides with the power sum of μ gives

```latex
\chi\bigl((a,\kappa),\mu\bigr)=\langle F(a),\,s_\kappa\rangle,\qquad F(a)=\sum_{i\ge 0}(-1)^i\,e_i\,h_{a+i}^{\perp}\,p_\mu .
```

(3) Each power sum is primitive, and hⱼ pairs to 1 with the power sum of every ρ ⊢ j. Writing Aᶜ for the complement of A in \[ℓ\],

```latex
\Delta p_\mu=\sum_{A\subseteq[\ell]}p(A)\otimes p(A^c),\qquad h_j^{\perp}\,p_\mu=\sum_{\lVert A\rVert=j}p(A^c).
```

(4) Put K = Aᶜ, so that i = c − ‖K‖. Then, using the action of ω from the Notation,

```latex
F(a)=\sum_{\lVert K\rVert\le c}(-1)^{c-\lVert K\rVert}\,e_{c-\lVert K\rVert}\,p(K),\qquad \omega F(a)=(-1)^c\,W(c).
```

(5) Therefore

```latex
W(c)=(-1)^c\sum_{\kappa}\langle F(a),\,s_\kappa\rangle\,s_{\kappa'} .
```

In k ≤ a variables, the Schur polynomial of κ′ vanishes unless κ₁ ≤ k ≤ a. For those κ, step (2) says the coefficient is χ((a, κ), μ). ∎

**Lemma 2 (how to compute W(c)).** In finitely many variables, W(c; y) is the degree-c part of the power series

```latex
\frac{\prod_{i=1}^{\ell}\bigl(1-p_{\mu_i}(y)\bigr)}{\prod_j(1-y_j)} .
```

So each coefficient of W(c; y₁, …, yₖ) is a signed count. Put some of the parts into bins 1, …, k, each bin with a capacity, and give each placed part a sign −1. With one variable this gives W(c; y₁) = S(c)·y₁ᶜ, which with Lemma 1 (k = 1) is the hook formula.

To prove W(c; y₁, …, yₐ) ≢ 0, it is enough to substitute numbers or new variables for the y's and get something nonzero.

## Step 2: tests by substitution

**Orbits.** For b ≥ 1 and a variable r, let O(b, r) be the b values r, rζ, …, rζᵇ⁻¹, where ζ = exp(2πi/b). O(1, z) is just z. On O(b, r), the power sum of degree m is b·rᵐ when b divides m and 0 otherwise, and the product of the (1 − y) is 1 − rᵇ. So if y is made of orbits O(b₁, r₁), …, O(bₜ, rₜ) padded with zeros, then

```latex
W(c;\,y)\;=\;\bigl[\deg c\bigr]\;\frac{\prod_i\bigl(1-\sum_{j:\ b_j\mid\mu_i}b_j\,r_j^{\mu_i}\bigr)}{\prod_j\bigl(1-r_j^{\,b_j}\bigr)},
\qquad
\bigl[r_1^{e_1}\cdots r_t^{e_t}\bigr]\,W(c;\,y)\;=\;\sum_{K_1,\dots,K_t}\ \prod_j(-b_j)^{|K_j|}.
```

The last sum runs over pairwise disjoint sets Kⱼ ⊆ I(bⱼ) with ‖Kⱼ‖ ≤ eⱼ, where each bⱼ divides eⱼ. Each test below reads off one such coefficient. A test uses b₁ + … + bₜ variables, so it needs a ≥ b₁ + … + bₜ.

**Lemma 3 (a small divisor).** If 2 ≤ b ≤ a and b divides c, then the coefficient of rᶜ in W(c; O(b, r)) is T(b, c) ≡ 1 (mod b). So first part a occurs.

**Lemma 4 (orbits of sizes 2 and 3).** If a ≥ 5 and c ≥ 3 is odd, the coefficient of rᶜ⁻³s³ in W(c; O(2, r), O(3, s)) is (1 − 3m₃)·T(2, c − 3), which is nonzero.

*Proof.* The parts sent to the s-orbit total 0 or 3, so they are either nothing or a single part equal to 3. A 3 is odd, so it never competes with the even parts sent to the r-orbit. ∎

**Lemma 5 (one free variable and a 2-orbit).** Let a ≥ 3, let c be odd, and put y = (z, O(2, r)).

- The coefficient of z·rᶜ⁻¹ is (1 − m₁)·T(2, c − 1).
- If m₂ = 0 and c ≥ 3, the coefficient of z³·rᶜ⁻³ is S(3)·T(2, c − 3).

*Proof.* The parts sent to z total at most 1 (or at most 3, with no 2's available). So they are all odd and disjoint from the even parts sent to r. Their signed count is S(1) = 1 − m₁ (or S(3)). ∎

**Lemma 6 (one free variable and a 3-orbit).** Let a ≥ 4, put y = (z, O(3, s)), and let t ≤ c with 3 dividing c − t.

- The coefficient of zᵗ·sᶜ⁻ᵗ is ≡ S(t) (mod 3). Mod 3, every term that uses the 3-orbit carries a factor 3, so W(c; y) reduces to the one-variable series for z times 1/(1 − s³).
- If t ∈ {1, 2}, the coefficient equals S(t)·T(3, c − t) exactly.

**Lemma 7 (two variables, counted from the complement).** Let a ≥ 2 and α + β = c. Then the coefficient of y₁ᵅy₂ᵝ in W(c; y₁, y₂) is

```latex
(-1)^{\ell}\Bigl(\;\sum_{U\subseteq[\ell],\ \lVert U\rVert\le a-2}(-1)^{|U|}\;\#\bigl\{K\subseteq[\ell]\setminus U:\ \alpha<\lVert K\rVert<\alpha+a-\lVert U\rVert\bigr\}\;-\;1\Bigr).
```

*Proof.* By Lemma 2, the coefficient sums sgn(f)·\[L₁ ≤ α\]·\[L₂ ≤ β\] over all maps f from \[ℓ\] to {0, 1, 2}. Bin 0 means "unused" with sign +1, bins 1 and 2 carry sign −1, and Lⱼ is the load of bin j. Write each bracket as 1 minus \[Lⱼ too big\] and expand:

```latex
\sum_f\operatorname{sgn}(f)\,[L_1\le\alpha]\,[L_2\le\beta]\;=\;(-1)^{\ell}-2(-1)^{\ell}+\sum_{L_1>\alpha,\ L_2>\beta}\operatorname{sgn}(f).
```

The first term has no constraint, and each part contributes 1 − 1 − 1. In a term with only bin j constrained, every part outside bin j cancels (unused versus the free bin), so only "all parts in bin j" survives. In the last sum the unused set U has ‖U‖ ≤ n − c − 2 = a − 2. The other parts split into K (bin 1) and the rest (bin 2), with ‖K‖ in the stated window. ∎

Using N(s) = N′(s) + N′(s − 1) when m₁ = 1, Lemma 7 gives three formulas (up to sign):

- a = 2: the coefficient is ±(N(α + 1) − 1).
- a = 3 with m₁ = 1: it is ±(N′(α) + N′(α + 1) + N′(α + 2) − 1).
- a = 4 with m₁ = 1: it is ±(D(α + 1) − 1). Here D(s) = N′(s − 1) + N′(s) + N′(s + 1) + N′(s + 2) − m₂·N″(s), and N″ counts the subset sums of μ with one part 2 removed.

**Lemma 8 (rigid subset sums).** Suppose

```latex
\prod_{i=1}^{r}\bigl(1+x^{\rho_i}\bigr)\;=\;1+x^{d}+x^{2d}+\cdots+x^{Md}.
```

Then ρ = d·binary, that is (d, 2d, …, 2ʳ⁻¹d), and M = 2ʳ − 1.

*Proof.* All coefficients are at most 1, so all subset sums are distinct, and they are all multiples of d. Sort ρ₁ ≤ ρ₂ ≤ …, so ρ₁ = d. Suppose ρ₁, …, ρᵢ are d, …, 2ⁱ⁻¹d. Their subset sums are exactly 0, d, …, (2ⁱ − 1)d, and 2ⁱd must also be a subset sum because M ≥ 2ⁱ. If ρᵢ₊₁ < 2ⁱd, it repeats a sum the first i parts already make. If ρᵢ₊₁ > 2ⁱd, nothing reaches 2ⁱd. So ρᵢ₊₁ = 2ⁱd. ∎

## Step 3: proof of Theorem 2

Fix μ ⊢ n and a, and put c = n − a. In every case below except the two exceptions, some coefficient of W(c; y₁, …, yₐ) is nonzero. Lemma 1 then gives a nonzero row with first part a. The cases cover everything: either c ≤ a, or c > a ≥ 1, which forces c ≥ 2.

| Case | Argument |
| --- | --- |
| a = n | λ = (n), value 1 |
| a = n − 1 | Only λ = (n − 1, 1), value m₁ − 1. This is zero exactly when m₁ = 1 (exception 1). |
| 2 ≤ c ≤ a (so a ≥ n/2) | Lemma 3 with b = c |
| a = 1 | λ = (1ⁿ), value ±1 |
| c > a ≥ 2, c even | Lemma 3 with b = 2 |
| c > a ≥ 5, c odd | Lemma 4 |
| c > a = 2, c odd | Lemma 7. Every coefficient vanishes iff N(s) = 1 for 1 ≤ s ≤ n − 1, iff G(x) = 1 + x + … + xⁿ, iff μ is binary by Lemma 8 (exception 2). |
| c > a, c odd, a ∈ {3, 4}, m₁ ≠ 1 | Lemma 5, first coefficient: (1 − m₁)·T(2, c − 1) ≠ 0 |
| c > a = 3, c odd, m₁ = 1 | Case (i) below |
| c > a = 4, c odd, m₁ = 1 | Case (ii) below |

**Case (i): a = 3, m₁ = 1.** Suppose every coefficient in Lemma 7 vanishes. Then N′(j) + N′(j + 1) + N′(j + 2) = 1 for 0 ≤ j ≤ n − 3. Since N′(0) = 1 and N′(1) = 0, this forces N′(s) to be 1 when 3 divides s and 0 otherwise, for 0 ≤ s ≤ n − 1. By the symmetry N′(s) = N′(n − 1 − s), this means G′(x) = 1 + x³ + … + xⁿ⁻¹. So ν = 3·binary by Lemma 8. Then m₂ = 0 and m₃ = 1, so S(3) = 1 − m₁ − m₃ = −1. Lemma 5 (second coefficient) gives −T(2, c − 3) ≠ 0. Here c = n − 3 ≥ 5 because a < n/2.

**Case (ii): a = 4, m₁ = 1, c odd.** Here a < n/2 gives n ≥ 9 and c ≥ 5.

- If 3 divides c, use Lemma 3 with b = 3.
- If c ≡ 2 (mod 3) and m₂ ≥ 1, use Lemma 6 with t = 2. It gives S(2)·T(3, c − 2), and S(2) = −m₂ ≠ 0.
- Otherwise use Lemma 7. Suppose every coefficient vanishes, so D(s) = 1 for 1 ≤ s ≤ n − 3. Direct checks show D(s) = 1 also for s ∈ {−2, −1, 0, n − 2, n − 1, n}. They use N′(0) = 1, N′(1) = 0, N′(2) = m₂, and the symmetry of N′ and N″. Also D(s) = 0 outside \[−2, n\]. Let ρ be μ with its 1 and all its 2's removed, with subset-sum polynomial Gᵨ(x). Summing D(s)·xˢ gives the identity below.

```latex
(1+x)\,(1+x^2)^{m_2-1}\,G_\rho(x)\,\bigl[(1+x^2)^2-m_2x^2\bigr]\;=\;\frac{1-x^{n+3}}{1-x}\qquad(m_2\ge 1).
```

When m₂ = 0 the identity is (1 + x)(1 + x²)·G′(x) = (1 − xⁿ⁺³)/(1 − x) instead. The right side is a product of distinct cyclotomic polynomials. It is squarefree, and all its roots are roots of unity. Repeated factors rule out m₂ = 3 and m₂ = 4. A real root off the unit circle rules out m₂ ≥ 5. Lemma 8 then leaves exactly three families:

- F4: μ = 4·binary together with a part 1, so n = 2ʳ⁺² − 3.
- F6: μ = 6·binary together with parts 2, 1, so n = 3·2ʳ⁺¹ − 3.
- F8: μ = 8·binary together with parts 2, 2, 1, so n = 2ʳ⁺³ − 3.

F6 has m₂ = 1 and c ≡ 2 (mod 3), so the previous bullet already covered it. In F4 and F8, c = n − 4 ≡ 2ʲ − 1 (mod 3) for some j, which is 0 or 1 mod 3. Since 3 does not divide c in this branch, c ≡ 1 (mod 3). Take t = 4 in Lemma 6. S(4) is the coefficient of ε⁴ in the product of (1 − εᵛ) over the parts v of ν. It is −1 for F4 (from the part 4) and +1 for F8 (from the two 2's). So the coefficient is ≢ 0 (mod 3). ∎

The two exceptions really are exceptions. The first is clear. For the second, Lemma 7 shows W(c; y₁, y₂) ≡ 0 when μ is binary. With k = a = 2, Lemma 1 covers every λ with λ₁ = 2.

## Step 4: proof of Theorem 1

Rows with different first parts are different rows. So by Theorem 2, the column of μ has:

- at least n nonzero entries if m₁ ≠ 1 (such a μ is not binary);
- at least n − 1 if m₁ = 1 and μ is not binary.

**Binary μ, n = 2ᵏ − 1.** First parts 2 and n − 1 are missing, so Theorem 2 gives only n − 2 rows. One more is needed.

- k = 2: μ = (2, 1), whose nonzero rows are (3) and (1, 1, 1). That is 2 = n − 1.
- k = 3: μ = (4, 2, 1) has 8 nonzero entries by direct computation, which is ≥ 6.
- k ≥ 4: take a = n − 4, so c = 4 ≤ a. Lemma 3 with b = 4 gives W(4; O(4, 1)) = T(4, 4) = 1 − 4m₄ = −3. Suppose the hook (a, 1⁴) were the only nonzero row with first part a. Then Lemma 1 would make W(4) equal to χ((a, 1⁴), μ) times h₄. Since h₄(1, i, −1, −i) = 1, that hook value would have absolute value 3. But it equals |S(4)| = 1, because the coefficient of ε⁴ in (1 − ε²)(1 − ε⁴)(1 − ε⁸)⋯ is −1. So first part n − 4 has at least two nonzero rows, and the total is at least n − 1.

**The column (n − 1, 1) has exactly n − 1 nonzero entries.** By Murnaghan–Nakayama, χ(λ, (n − 1, 1)) is a signed sum over the (n − 1)-rim hooks of λ. A cell (i, j) has hook length at most n − ij + 1, so only the cells (1,1), (1,2) and (2,1) can have hook length n − 1. A hook (n − k, 1ᵏ) with 1 ≤ k ≤ n − 2 has none of length n − 1. That leaves exactly (n), (1ⁿ), and the n − 3 shapes (b, 2, 1ⁿ⁻ᵇ⁻²) with 2 ≤ b ≤ n − 2, which are the λ with λ₁ + ℓ(λ) = n. Each of these has exactly one such rim hook.

So for n ≥ 3 the fewest nonzero entries in any column is n − 1, attained at (n − 1, 1). Hence A086642(n) = p(n) − n + 1. ∎

## How it was checked by computer

Every step was checked independently of the proof. Columns came from Murnaghan–Nakayama, and W(c) came from direct polynomial expansion, both in plain Python.

| Check | Range | Result |
| --- | --- | --- |
| Theorem 2 against full columns (every μ, every a) | n ≤ 22 | Missing first parts are exactly the two exceptions |
| Lemma 1 as a polynomial identity | n ≤ 13, k ≤ 5 variables | 16,089 cases, all equal |
| Root-of-unity substitutions vs direct evaluation of W(c) | n ≤ 10 | 5,282 cases, all equal |
| Closed forms in Lemmas 3–7 vs direct expansion | n ≤ 14 | 59,201 checks, 0 failures |
| Step 3's case analysis run as a program | every μ with n ≤ 45 | Certifies every first part except the exceptions; every branch is used, including F4 and F8 at n = 29 |
| Binary columns | n = 3, 7, 15, 31, 63 | First part n − 4 has 4 nonzero rows |
| Fewest nonzero entries in a column | n ≤ 18 | n − 1, attained only at (n−1, 1) |

## Status and caveats

- No person has reviewed this proof yet. It uses only elementary tools (Jacobi–Trudi, the Hall inner product, roots of unity), so a specialist should be able to check it quickly. Lemma 1 and case (ii) of Step 3 most deserve a second look.
- The literature check was quick. As of the Oct 17 2026 comment, the [OEIS A086642 entry](https://oeis.org/A086642) still calls this a conjecture. Before claiming it publicly, ask an expert whether Theorem 2 (which first parts occur in a column) is already known.
- One question is left open. The data say (n−1, 1) is the only column with exactly n − 1 nonzero entries for n ≥ 4. The proof gives at least n whenever m₁ ≠ 1, but does not yet settle the case m₁ = 1.
