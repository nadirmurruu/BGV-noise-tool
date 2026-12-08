"""Check the tool against every published number of [MMU26] Section 6.

    python3 tests/test_paper.py

Exits non-zero with the count of values that no longer match.  Everything is
checked with the factors the theorems prove: 4n for a squaring and for two
dependent ciphertexts (Thms 2, 3 and 5), 2n for a ciphertext times its rotation
(Thm 4), and the margin eps = 6 alpha of Remark 2.
"""

import sys
from math import log2
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bgv_noise_repo import (Params, estimate_circuit, estimate_polynomial,  # noqa: E402
                            polyeval)

DIMS = (13, 14, 15)
TOL = 0.015            # the paper prints two decimals
TOL_Q = 0.08           # ... and one, for the modulus sizes


def P(e, **kw):
    return Params(n=2 ** e, **kw)


def row(label, ours, published, tol=TOL):
    bad = sum(1 for a, b in zip(ours, published) if abs(a - b) > tol)
    mark = "ok" if not bad else "MISMATCH"
    print(f"  {label:34} " + "  ".join(f"{v:8.2f}" for v in ours)
          + "     " + "  ".join(f"{v:8.2f}" for v in published) + f"   {mark}")
    return bad


def header(title):
    print(f"\n{title}")
    print(f"  {'':34} " + "  ".join(f"{'2^' + str(e):>8}" for e in DIMS)
          + "     " + "  ".join(f"{'2^' + str(e):>8}" for e in DIMS))
    print(f"  {'':34} {'ours':^28}     {'paper':^28}")


def var_circuit(src, e, **kw):
    return estimate_circuit(src, P(e, **kw))["log2_variance"]


def var_poly(spec, method, e):
    return estimate_polynomial(spec, P(e), method=method)[method.upper()]["log2_variance"]


def closed(spec, which, e):
    coeffs = polyeval.parse_poly(spec)
    bound = {"t5": polyeval.theorem5, "t6": polyeval.theorem6}[which]
    return bound(coeffs, P(e)).log2


def chain_ntt(src, e, poly=False):
    p = P(e)
    r = (estimate_polynomial(src, p, method="sm")["SM"] if poly
         else estimate_circuit(src, p))
    return r["chain"]["log2_q_ntt"]


def main() -> int:
    bad = 0

    print("Equation (1), the variance of a fresh ciphertext")
    print(f"  {'':34} " + "  ".join(f"{'2^' + str(e):>8}" for e in DIMS))
    bad += row("log2 Vclean", [log2(P(e).Vclean) for e in DIMS], [48.76, 49.76, 50.76])

    header("Figure 1, products of one ciphertext (Thms 2, 3 and 4)")
    bad += row("c^2            (Fig. 1a)", [var_circuit("out = c*c", e) for e in DIMS],
               [96.68, 99.68, 102.68])
    bad += row("c^7            (Fig. 1b)", [var_circuit("out = c**7", e) for e in DIMS],
               [96.68, 99.68, 102.68])
    bad += row("c * sigma_5(c)      (Fig. 1c)",
               [var_circuit("out = c*rot(c,5)", e) for e in DIMS],
               [95.70, 98.70, 101.70])
    bad += row("c * sigma_{n-1}(c)  (Fig. 1d)",
               [var_circuit("out = c*rot(c,8191)", e) for e in DIMS],
               [95.70, 98.70, 101.70])

    header("Figures 2 and 3, polynomial evaluation (Thms 5 and 6)")
    for spec, label, sm, bsgs in [
        ("16x^5 - 20x^3 + 5x", "T_5    (Fig. 2a)",
         [104.68, 107.68, 110.68], [96.68, 99.68, 102.68]),
        ("x^8 + x^7 + x^6 + x^5", "g      (Fig. 2b)",
         [98.68, 101.68, 104.68], [96.68, 99.68, 102.68]),
        ("10x^20 + 10x^16 + 10x^3", "h_1    (Fig. 3a)",
         [103.33, 106.33, 109.33], [96.68, 99.68, 102.68]),
        ("10x^20 + 10x^15", "h_2    (Fig. 3b)",
         [103.33, 106.33, 109.33], [104.33, 107.33, 110.33]),
    ]:
        bad += row(label + "  Thm 5", [closed(spec, "t5", e) for e in DIMS], sm)
        bad += row(f"{'':17}simulated", [var_poly(spec, "sm", e) for e in DIMS], sm)
        bad += row(label + "  Thm 6", [closed(spec, "t6", e) for e in DIMS], bsgs)
        bad += row(f"{'':17}simulated", [var_poly(spec, "bsgs", e) for e in DIMS], bsgs)

    header("Figures 4 and 5, log2 q with NTT-friendly primes (Sec. 6.2)")
    bad += row("c^2            (Fig. 4a)", [chain_ntt("out = c*c", e) for e in DIMS],
               [73.0, 75.0, 78.8], TOL_Q)
    bad += row("c^7            (Fig. 4b)", [chain_ntt("out = c**7", e) for e in DIMS],
               [135.5, 139.5, 145.3], TOL_Q)
    bad += row("T_5, SM        (Fig. 5a)",
               [chain_ntt("16x^5 - 20x^3 + 5x", e, poly=True) for e in DIMS],
               [143.8, 147.8, 153.6], TOL_Q)
    bad += row("g, SM          (Fig. 5b)",
               [chain_ntt("x^8 + x^7 + x^6 + x^5", e, poly=True) for e in DIMS],
               [136.5, 140.5, 146.3], TOL_Q)

    print("\nTable 1, ratio between adjacent moduli (ternary key of weight h = n/2)")
    print(f"  {'':34} " + "  ".join(f"{'2^' + str(e):>8}" for e in DIMS))
    ours = []
    for e in DIMS:
        p = P(e, key="hamming", h=2 ** (e - 1))
        ours.append(log2(p.min_prime(p.factor_square * p.n * p.Vms ** 2)))
    bad += row("log2 p_l", ours, [31.04, 32.04, 33.04])

    print("\nSection 5.2, Corollary 2 against Theorem 6 on 128x^72 + x^64")
    coeffs = polyeval.parse_poly("128x^72 + x^64")
    t6 = polyeval.theorem6(coeffs, P(13)).log2
    c2 = polyeval.corollary2(coeffs, P(13)).log2
    gap = c2 - t6
    ok = abs(gap - 12) < 1
    print(f"  Thm 6 {t6:.2f}   Cor 2 {c2:.2f}   gap {gap:.2f} bits"
          f"   (the paper says about 12)   {'ok' if ok else 'MISMATCH'}")
    bad += 0 if ok else 1

    print()
    print("every published value matches" if bad == 0 else f"{bad} values do not match")
    return bad


if __name__ == "__main__":
    raise SystemExit(main())
