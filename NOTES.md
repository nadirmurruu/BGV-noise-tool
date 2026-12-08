# Notes on the paper

Checked against the final version of *From Dependent Ciphertexts to Sharp Bounds for
Polynomial Evaluation in BGV* (35 pages, Theorems 1 to 6, Corollaries 1 and 2).

**Every published value is reproduced.** `python3 tests/test_paper.py` recomputes
Equation (1), Figures 1 to 5 and Table 1 and matches all of them: the variances to the
two decimals printed, the modulus sizes to 0.04 bits, and the 12-bit gap between
Corollary 2 and Theorem 6 on `128x^72 + x^64`. Nothing below is a disagreement with a
number; they are places where the text leaves a choice open, or where the experimental
column says something the text does not comment on.

The notes of earlier drafts are gone: the `gamma_j` convention, the `alpha` that meant
two things, the choice between the two versions of the baby-step giant-step corollary,
and the question of which modulus-selection rule Section 6.2 used are all settled in
this version.

## 1. Where the margin of Remark 2 applies

Remark 2 says to add `eps = 6 alpha` "in the variance estimates of Theorems 2 to 4",
which leaves Theorem 1 out. Section 6 then says that "contributions of the form
`4n Vms^2` and `2n Vms^2` are replaced by `(4+eps)n Vms^2` and `(2+eps)n Vms^2`", which
does not mention theorems at all and so covers Theorem 1 as well.

The tool follows Section 6 and adds the margin to every product, Theorem 1 included,
because that is what reproduces the published tables. A reader implementing Remark 2
literally would get a product of two independent ciphertexts 0.02 bits lower. One
sentence naming Theorem 1 either way would close this.

## 2. Where the margin goes inside Theorem 6

The last branch of Theorem 6 reads

    (A+1) Vms + 2n (A + 2 sum_{A < j <= rho} a_jm^2) Vms^2

The proof builds that `2A` out of `A/2` blocks contributing `4n Vms^2` each. So under
Remark 2 the whole bracket scales: `(4+eps)(A/2 + sum a_jm^2)`. Written instead as
`2A + (4+eps) sum a_jm^2`, the two differ by `eps A / 2`, about 0.12 for `A = 4`. The
tool uses the first form. Irrelevant numerically, but the published form of the bound
hides which of the two it means.

## 3. Theorem 6 is tight to 0.01 bits, not exactly tight

On `h_2 = 10x^20 + 10x^15` the closed form gives `816.06 n Vms^2` while simulating the
circuit gives `812.00 n Vms^2`, i.e. 0.007 bits. The difference is the `A/2` blocks one
level below the top, which the bound charges at `4n Vms^2` each and the circuit gets
more cheaply. Both print as 104.33, so Figure 3b is unaffected.

## 4. The experimental column measures the slack of Theorem 3, and nothing else

Lining up *exp* and *our* across all 36 values of Figures 1 to 3 gives a sharper
statement than the "below 1.2 bits" of the abstract. Sort the rows by which theorem
governs the last multiplication of the dominant monomial. The binary method of
Section 5.1 makes that unambiguous: `c^j = c^hb c^(j-hb)` with `hb = 2^floor(log2 j)`,
so it is a squaring exactly when `j` is a power of two, and a product of two distinct
powers otherwise.

| dominant operation | governed by | gap, our minus exp |
|---|---|---|
| squaring a ciphertext | Thm 2 | 0.03 to 0.07 bits |
| ciphertext times a rotation of itself | Thm 4 | 0.02 to 0.05 bits |
| product of two **distinct** dependent ciphertexts | Thm 3 | 0.98 to 1.06 bits |

Theorems 2 and 4 are tight. Theorem 3 is loose by almost exactly one bit, a factor of
two, in every single row where it applies, with no exception and no drift across the
three ring dimensions. The measurements behave as if a product of two distinct powers
cost `2n Vms^2` rather than `4n Vms^2`.

The paper already says Theorem 3 treats "the worst-case scenario in which the number of
dependencies is maximized, namely the squaring", so this is consistent. What the
experiments add is that the slack is not vague: it is one bit, always, and it appears
if and only if the two factors are distinct.

The tool uses only the proved factors, so it charges `4n Vms^2` for this case too and
has no option for the observed `2n`. As a description of the measurements, though,
`2n` here would put 35 of the 36 published experimental values within **0.08 bits**,
the remaining one being the outlier of note 5.

Worth a sentence in Section 6.1: the bound is tight where the dependency really is
maximal, and costs exactly one bit where it is not.

## 5. One experimental value that does not fit

`c^7` at `n = 2^15` in Figure 1b. The experimental row reads 95.64, 98.66, 101.49. The
first step is +3.02, the second +2.83, while every other experimental row in the paper
steps by +3.00 to +3.04 and all of them are within 0.08 bits of the reading of note 4.
Under that reading this value sits 0.21 bits low, three times further than any other.
101.66 would fit both patterns; 101.49 looks like a typo.

## 6. Section 5.2 no longer proposes a number

The final version compares the two strategies on depth, noise and the number of
ciphertext multiplications instead of a single criterion, which is the right call: a
one-number rule got `x^7` wrong, where both algorithms reach the same variance but
baby-step giant-step spends an extra level and 31 bits more of ciphertext modulus. The
tool reports the three axes side by side and only names a winner when one of them is at
least as good on all three.

One quantity the text gives asymptotically is worth stating concretely: for a sparse
polynomial square-and-multiply also wins on the number of multiplications, since it
computes only the powers it needs. On `128x^72 + x^64` it uses 10 against 12, and one level less.

## 7. Equation (10) and the primes that are actually instantiated

Section 6.2 selects the primes from real-valued bounds, and the chains of Figures 4 and
5 are several bits larger than those bounds. The reason is the last prime: its bound is
far below `2n`, while an NTT-friendly prime must be `1 mod 2n`, so the first admissible
candidate is already about `log2(2n)` bits. For `n = 2^13` that single prime goes from
7.3 bits to 16.8.

This is stated in passing ("each prime is chosen as the smallest NTT-friendly prime
satisfying the corresponding lower bound") and it accounts for the whole difference:
the tool reproduces all twelve values of Figures 4 and 5 once the primes are chosen
that way, and misses them by 9 to 12 bits without it. Since the comparison with OpenFHE
and HElib is about modulus size, it may be worth saying explicitly that the reported
sizes are the instantiated primes rather than the bounds.

## 8. The key switching inside the proof of Theorem 4

The proof of Theorem 4 justifies working with the naive key switching in two steps:
after the modulus switch "the dominant component of the error is given by the
correction term introduced by modulus switching itself (i.e. the term of the form
`δs`), which dominates the contribution of the previous noise, making it negligible.
Thus, we are going to consider the very naive key switching technique."

The second step does not follow from the first for that construction. With
`ksk = (-a s + t e + σ_k(s), a)` the rotated ciphertext picks up the term
`σ_k(c₁) · t · e`, and `σ_k(c₁)` is uniform modulo `q`, not small: the error is of the
order of the modulus, so there is nothing for the modulus switch to dominate. Dividing
by `p` divides that error by `p` as well, and raising `p` raises `q = p q'` and the
error with it.

`tests/experiment_products.py` measures it. At `n = 256`, `q = 2^45`, `p = 2^20`, so
`Vms = 2^35.8`:

| critical quantity after the modulus switch | log2 Var | Var / Vms |
|---|---|---|
| `c` itself | 35.8 | 0.98 |
| `rot(c,5)`, key switched with digit decomposition | 35.8 | 1.00 |
| `rot(c,5)`, key switched the naive way | 86.5 | 1.7e15 |

Lemma 3 holds in the first two lines and fails by fifty bits in the third, where the
ciphertext no longer decrypts at all, `q/2` being `2^44`.

None of this touches the statement of Theorem 4. The proof uses the naive construction
only to exhibit the shape of `δ₁^(c̄) = t[-t^{-1} σ_k(c₁) a_ks]_p`, and that shape, with
`a_ks` fresh and uniform, is what Lemma 4 then needs; a decomposed key switching gives
each digit the same shape with a fresh `a_i`, so the argument goes through unchanged.
What does not survive is the sentence that justifies picking the naive one: the error
it contributes is negligible only for a key switching that is not this one. Section 3
already says the construction "is not used in practice, as its error contribution would
be excessive" -- the proof of Theorem 4 says the opposite about the same object, and one
of the two sentences should give.
