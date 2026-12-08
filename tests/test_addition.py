"""Which rule charges each homomorphic addition.

    python3 tests/test_addition.py

[MMU26] Prop. 3 bounds Var(nu_add) by V1 + V2 + 2 sqrt(V1 V2), and proves the
covariance null for distinct powers of one ciphertext.  Four cases follow:

  exact        the two critical quantities are integer multiples of one and
               the same quantity, so they add exactly:
               Var = (k1 + k2)^2 Var(nu_base), Prop. 1(4)
  independent  no input in common: Var = V1 + V2, Prop. 2
  polynomial   both operands are polynomials in the same single ciphertext
               with no power in common: Var = V1 + V2, the case Thms 5 and 6
               are proved with
  samepower    two polynomials in one ciphertext that share a power, the
               constant x^0 aside: their noises coincide, so the covariance is
               not null and the general bound of Prop. 3 applies
  covariance   anything else dependent: the general bound of Prop. 3

The script checks the rule the engine names and the variance it assigns, and
exits non-zero on any mismatch.
"""

import sys
from math import sqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from bgv_noise_repo import Circuit, Params, build  # noqa: E402

GROUPS = [
    ("a ciphertext added to a multiple of itself: exact", "exact", [
        ("out = x + x", 4),                     # multiples of Vclean
        ("out = x + x + x", 9),
        ("out = x + 2*x", 9),
        ("out = x + x + x + x", 16),
        ("out = 2*x + 2*x", 16),
        ("y = x*x\nout = y + y", None),
    ]),
    ("no input in common: Prop. 2", "independent", [
        ("out = a + b", 2),
        ("out = a + rot(b, 5)", 2),
    ]),
    ("polynomials in one ciphertext: Prop. 3, covariance null", "polynomial", [
        ("out = x*x + 128*x", None),
        ("out = x*x*x + x*x", None),
        ("out = 16*(x*x) + 5*x", None),
    ]),
    ("the same power in both: Prop. 3 with the covariance term", "samepower", [
        ("out = x*x + x*x", None),
        ("out = x + ms(x)", None),
        ("out = x*x*x + 3*(x*x*x)", None),
    ]),
    ("any other dependent pair: Prop. 3 with the covariance term", "covariance", [
        ("out = c + rot(c, 5)", 4),
        ("out = rot(c, 3) + rot(c, 5)", 4),
        ("y = x*x\nout = y + rot(y, 5)", None),
        ("out = (a*b) + a", None),
    ]),
]

RULES = {
    "exact": "the same critical quantity",
    "independent": "independent (Prop. 2)",
    "polynomial": "polynomials in one ciphertext, distinct powers (Prop. 3)",
    "samepower": "in both, Prop. 3 with the covariance term",
    "covariance": "dependent, Prop. 3 with the covariance term",
}


def check(src: str, expected: str, factor, p: Params) -> tuple[bool, str]:
    circuit = Circuit(p)
    out = build(src, circuit)
    last = [s for s in circuit.trace if s.op == "add"][-1]
    ok = RULES[expected] in last.detail
    note = ""
    if factor is not None:
        got = out.var / p.Vclean
        ok = ok and abs(got - factor) < 1e-9
        note = f"{got:6.2f} * Vclean"
    return ok, note


def main() -> int:
    p = Params()
    bad = 0
    for title, expected, cases in GROUPS:
        print(f"\n{title}")
        for src, factor in cases:
            ok, note = check(src, expected, factor, p)
            bad += not ok
            print(f"  {src.replace(chr(10), '; '):34} {note:16} "
                  f"{'ok' if ok else 'WRONG, expected ' + expected}")

    # the two forms of the same computation must agree
    print("\nthe scalar and the repeated-addition form agree")
    for scalar, repeated in [("out = 2*x", "out = x + x"),
                             ("out = 3*x", "out = x + x + x"),
                             ("out = 4*x", "out = x + x + x + x")]:
        va = build(scalar, Circuit(p)).var
        vb = build(repeated, Circuit(p)).var
        ok = abs(va - vb) < 1e-9
        bad += not ok
        print(f"  {scalar:14} and {repeated:22} {va / p.Vclean:6.2f} * Vclean   "
              f"{'ok' if ok else 'DISAGREE'}")

    print()
    print("every addition uses the right rule" if bad == 0
          else f"{bad} additions use the wrong rule")
    return bad


if __name__ == "__main__":
    raise SystemExit(main())
