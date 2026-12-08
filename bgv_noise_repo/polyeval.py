"""Polynomial evaluation: circuit builders and the closed-form bounds of the paper.

Two independent routes to the same number:

* `sm_circuit` / `bsgs_circuit` build the actual circuit and let the generic
  engine of `circuit.py` propagate the noise;
* `theorem5` / `theorem6` (and the corollaries) evaluate the closed-form bounds
  of [MMU26] Sec. 5 directly.

Comparing the two is a good consistency check on both the tool and the paper.
"""

from __future__ import annotations

from dataclasses import dataclass
from math import ceil, isqrt, log2, sqrt

from .circuit import Circuit, Ct, _exponents
from .params import Params


#: Simulating baby-step giant-step costs about 2 sqrt(kappa) multiplications,
#: and either circuit records the powers of x a node contains as one bit per
#: degree, so a degree far beyond this cannot be built at all.  The closed
#: forms are O(number of terms) and stay available at any degree.
MAX_SIMULATED_DEGREE = 1_000_000


def _check_degree(kappa: int, what: str, detail: str = "") -> None:
    """Refuse a degree the circuit builders cannot represent, with the way out."""
    if kappa > MAX_SIMULATED_DEGREE:
        raise ValueError(
            f"degree {kappa} is too large to build the {what} circuit{detail} "
            f"(the limit is {MAX_SIMULATED_DEGREE}). The closed forms hold at "
            f"any degree: theorem5() and corollary1() for square-and-multiply, "
            f"theorem6() and corollary2() for baby-step giant-step.")


def parse_poly(spec: str) -> dict[int, int]:
    """Parse a polynomial such as '16x^5 - 20x^3 + 5x' into {degree: coefficient}."""
    import re

    spec = spec.replace("**", "^").replace(" ", "")
    if not spec:
        raise ValueError("empty polynomial")
    spec = spec.replace("-", "+-")
    coeffs: dict[int, int] = {}
    for term in spec.split("+"):
        if not term:
            continue
        m = re.fullmatch(r"(-?\d*)\*?x(?:\^(\d+))?", term)
        if m:
            c = m.group(1)
            coeff = -1 if c == "-" else (1 if c == "" else int(c))
            deg = int(m.group(2)) if m.group(2) else 1
        else:
            m = re.fullmatch(r"-?\d+", term)
            if not m:
                raise ValueError(f"cannot parse the term {term!r}")
            coeff, deg = int(term), 0
        coeffs[deg] = coeffs.get(deg, 0) + coeff
    return {d: c for d, c in coeffs.items() if c != 0}


def _support(coeffs: dict[int, int]) -> dict[int, int]:
    """The monomials that carry noise: degree at least 1 and a nonzero
    coefficient.  The constant term a_0 is a plaintext, and an explicit zero
    coefficient is no monomial at all."""
    support = {d: c for d, c in coeffs.items() if d >= 1 and c}
    if not support:
        raise ValueError("the polynomial must have at least one non-constant term")
    return support


def gamma_eps(p: Params) -> float:
    """Factor of the last multiplication of a power, plus the margin eps of
    [MMU26] Remark 2.

    The binary method of [MMU26] Sec. 5.1 computes c^j as
    c^(2^floor(log2 j)) * c^(j - 2^floor(log2 j)), so the last multiplication
    is a squaring exactly when j is a power of two (Thm 2) and a product of
    two distinct powers otherwise (Thm 3).  Both theorems bound it by
    4 n Vms^2.
    """
    return 4.0 + p.eps


# --------------------------------------------------------------------------
# circuit builders
# --------------------------------------------------------------------------

def _powers(c: Ct, degrees: set[int], circuit: Circuit) -> dict[int, Ct]:
    """Compute the needed powers of c, sharing intermediate results.

    The binary method of [MMU26] Sec. 5.1: c^j = c^hb * c^(j-hb) with
    hb = 2^floor(log2 j).  A power of two is therefore a squaring, anything
    else a product of two distinct powers, and the depth stays ceil(log2 j).
    """
    needed: set[int] = set()

    def mark(j: int) -> None:
        if j <= 1 or j in needed:
            return
        needed.add(j)
        hb = 1 << (j.bit_length() - 1)
        if hb == j:
            mark(j // 2)
        else:
            mark(hb)
            mark(j - hb)

    for d in degrees:
        mark(d)

    pw: dict[int, Ct] = {1: c}
    for j in sorted(needed):
        hb = 1 << (j.bit_length() - 1)
        if hb == j:
            pw[j] = circuit.mul(pw[j // 2], pw[j // 2])
        else:
            pw[j] = circuit.mul(pw[hb], pw[j - hb])
    return pw


def _sum_terms(terms: list[Ct], circuit: Circuit) -> Ct:
    """Add the terms starting from the deepest ones, so that every shallower
    term is modulus switched before being added ([MMU26] Thm 5)."""
    terms = sorted(terms, key=lambda t: -t.level)
    acc = terms[0]
    for t in terms[1:]:
        acc = circuit.add(acc, t)
    return acc


def sm_circuit(coeffs: dict[int, int], params: Params) -> tuple[Circuit, Ct]:
    """Square-and-multiply evaluation, [MMU26] Sec. 5.1 (binary method)."""
    support = _support(coeffs)
    _check_degree(max(support), "square-and-multiply",
                  ", which records one bit per degree,")
    circuit = Circuit(params)
    c = circuit.input("c")
    pw = _powers(c, set(support), circuit)
    terms = []
    for d in sorted(support):
        term = pw[d] if support[d] == 1 else circuit.scalar_mul(pw[d], support[d])
        terms.append(term)
    out = _sum_terms(terms, circuit) if len(terms) > 1 else terms[0]
    # the constant term a_0 is a plaintext: added last, it leaves the noise as is
    out = circuit.add_plain(out, coeffs.get(0, 0))
    out.label = "f(c)"
    _check_monomials(support, out, "square-and-multiply")
    return circuit, out


def bsgs_params(kappa: int) -> tuple[int, int, int, int]:
    """m, rho, beta, A as in [MMU26] Thm 6.

    kappa = rho m + beta with m = ceil(sqrt(kappa+1)) and 0 <= beta < m.
    (The quotient is called rho in the final version; earlier drafts wrote
    alpha, which clashed with the alpha of Remark 2.)
    """
    m = ceil(sqrt(kappa + 1))
    rho, beta = divmod(kappa, m)
    A = 2 ** (ceil(log2(rho)) - 1) if rho >= 2 else 0
    return m, rho, beta, A


def bsgs_circuit(coeffs: dict[int, int], params: Params) -> tuple[Circuit, Ct]:
    """Baby-step giant-step evaluation, [MMU26] Sec. 5.2.

    f(x) = sum_j (x^m)^j B_j(x), with the giant powers computed by balanced
    binary multiplication trees.
    """
    const_term = coeffs.get(0, 0)
    coeffs = _support(coeffs)
    kappa = max(coeffs)
    _check_degree(kappa, "baby-step giant-step",
                  f", which needs about 2 sqrt(kappa) = {2 * int(kappa ** 0.5)} "
                  f"multiplications,")
    m, rho, beta, _A = bsgs_params(kappa)
    circuit = Circuit(params)
    c = circuit.input("c")

    # the giant powers (x^m)^j some block needs, with the ones the balanced
    # binary tree needs to reach them: a sparse polynomial leaves most blocks
    # empty, and computing their giant powers anyway would be multiplications
    # that no evaluation performs
    def block_nonempty(j: int) -> bool:
        return any(coeffs.get(j * m + i, 0) for i in range(m) if j * m + i <= kappa)

    giant_needed: set[int] = set()

    def need(j: int) -> None:
        if j in giant_needed:
            return
        giant_needed.add(j)
        if j >= 2:
            need(j // 2)
            need(j - j // 2)

    for j in range(1, rho + 1):
        if block_nonempty(j):
            need(j)

    baby_degrees = {d % m for d in coeffs if d % m != 0}
    if giant_needed:
        baby_degrees.add(m)                               # the giant step itself
    pw = _powers(c, baby_degrees, circuit)
    giant = {1: pw[m]} if giant_needed else {}
    for j in sorted(giant_needed - {1}):                  # balanced binary tree
        left = j // 2
        right = j - left
        giant[j] = circuit.mul(giant[left], giant[right])

    blocks: list[Ct] = []
    for j in range(0, rho + 1):
        # B_j(x) = a_jm + f_j(x), f_j(x) = sum_{i>=1} a_{jm+i} x^i.  For j = 0 the
        # constant a_0 is a plaintext and carries no noise; for j >= 1 it
        # multiplies the giant power, so x^(jm) B_j(x) = x^(jm) f_j(x) + a_jm x^(jm)
        const = coeffs.get(j * m, 0)
        block_terms = []
        for i in range(1, m):
            d = j * m + i
            if d > kappa or coeffs.get(d, 0) == 0:
                continue
            base = pw[i]
            block_terms.append(base if coeffs[d] == 1 else circuit.scalar_mul(base, coeffs[d]))
        if j == 0:
            if block_terms:
                blocks.append(_sum_terms(block_terms, circuit))
            continue
        if not block_terms:
            if const:
                # the block is the bare monomial a_jm x^(jm): a scalar multiplication
                blocks.append(circuit.scalar_mul(giant[j], const)
                              if const != 1 else giant[j])
            continue
        inner = _sum_terms(block_terms, circuit) if len(block_terms) > 1 else block_terms[0]
        block = circuit.mul(giant[j], inner)
        if const:
            # the monomial a_jm x^(jm) of the block: it sits at the level of the
            # giant power, one below the product, so it is modulus switched
            # before the addition ([MMU26] App. B, proof of Thm 6)
            block = circuit.add(block, circuit.scalar_mul(giant[j], const)
                                if const != 1 else giant[j])
        blocks.append(block)
    out = _sum_terms(blocks, circuit) if len(blocks) > 1 else blocks[0]
    # the constant term a_0 of B_0 is a plaintext: added last, it leaves the
    # noise as is
    out = circuit.add_plain(out, const_term)
    out.label = "f(c)"
    _check_monomials(coeffs, out, "baby-step giant-step")
    return circuit, out


def _degree_mask(degrees) -> int:
    """The bit mask with bit d set for every degree d, built in linear time:
    or-ing 1 << d into a growing integer would copy it once per degree."""
    buf = bytearray(max(degrees) // 8 + 1)
    for d in degrees:
        buf[d >> 3] |= 1 << (d & 7)
    return int.from_bytes(buf, "little")


def _check_monomials(support: dict[int, int], out: Ct, name: str) -> None:
    """The circuit must evaluate every monomial of f and nothing else: the
    powers its output carries, the constant x^0 aside, are compared with the
    degrees of f that have a nonzero coefficient."""
    degrees = list(support)
    evaluated = (out.powers or 0) & ~1
    if evaluated == _degree_mask(degrees):
        return
    got = set(_exponents(evaluated, 2 * len(degrees) + 2))
    want = set(degrees)
    raise RuntimeError(
        f"internal error: the {name} circuit does not evaluate f; "
        f"missing degrees {sorted(want - got)[:5]}, extra degrees {sorted(got - want)[:5]}")


# --------------------------------------------------------------------------
# closed-form bounds
# --------------------------------------------------------------------------

@dataclass
class Bound:
    value: float
    formula: str
    note: str = ""
    applicable: bool = True

    @property
    def log2(self) -> float | None:
        if not self.applicable:
            return None
        return log2(self.value) if self.value > 0 else float("-inf")


def _not_applicable(name: str, kappa: int) -> Bound | None:
    """Thms 5 and 6 and their corollaries bound a polynomial whose evaluation
    multiplies ciphertexts, which needs degree at least 2.  For a linear
    polynomial their formulas still return a number (Thm 6 even one below the
    true variance), so none is given."""
    if kappa >= 2:
        return None
    return Bound(float("nan"), f"{name} does not apply: degree {kappa}, no ciphertext "
                 "multiplication", "the simulated value is exact here", applicable=False)


def theorem5(coeffs: dict[int, int], p: Params) -> Bound:
    """[MMU26] Thm 5: Var <= m Vms + sum_{ceil(log2 j) = d} 4 n a_j^2 Vms^2,

    with m the number of monomials of degree at most 2^(d-1), i.e. exactly the
    terms that are modulus switched before the final addition.
    """
    coeffs = _support(coeffs)
    kappa = max(coeffs)
    if (na := _not_applicable("Thm 5", kappa)):
        return na
    d = ceil(log2(kappa))
    low = [j for j in coeffs if 1 <= j <= 2 ** (d - 1)]
    top = [j for j in coeffs if ceil(log2(j)) == d]
    m = len(low)
    s = sum(gamma_eps(p) * coeffs[j] ** 2 for j in top)
    value = m * p.Vms + s * p.n * p.Vms ** 2
    terms = " + ".join(f"4*{coeffs[j]}^2" for j in sorted(top))
    return Bound(value, f"{m}*Vms + ({terms}) n Vms^2  [d={d}, sum={s:g}]")


def corollary1(coeffs: dict[int, int], p: Params) -> Bound:
    """[MMU26] Cor. 1: the simplified square-and-multiply bound."""
    coeffs = _support(coeffs)
    kappa = max(coeffs)
    if (na := _not_applicable("Cor. 1", kappa)):
        return na
    d = ceil(log2(kappa))
    top = [j for j in coeffs if ceil(log2(j)) == d]
    s = sum(gamma_eps(p) * coeffs[j] ** 2 for j in top)
    value = 2 ** (d - 1) * p.Vms + s * p.n * p.Vms ** 2
    return Bound(value, f"2^{d-1}*Vms + {s:g} n Vms^2")


def theorem6(coeffs: dict[int, int], p: Params) -> Bound:
    """[MMU26] Thm 6: baby-step giant-step, with its case distinction."""
    coeffs = _support(coeffs)
    kappa = max(coeffs)
    if (na := _not_applicable("Thm 6", kappa)):
        return na
    m, rho, beta, A = bsgs_params(kappa)
    f = gamma_eps(p)
    head = f"kappa={kappa}, m={m}, rho={rho}, beta={beta}, A={A}"

    if beta != 0:
        value = (rho + 1) * p.Vms + f * (rho - A) * p.n * p.Vms ** 2
        return Bound(value, f"({rho}+1) Vms + {f:g}n({rho}-{A}) Vms^2", head)

    a_kappa = coeffs.get(kappa, 0)
    if rho == 1:
        value = p.Vms + f * a_kappa ** 2 * p.n * p.Vms ** 2
        return Bound(value, f"Vms + {f:g}n a_kappa^2 Vms^2", head)
    if rho == 2:
        value = 2 * p.Vms + f * (1 + a_kappa ** 2) * p.n * p.Vms ** 2
        return Bound(value, f"2 Vms + {f:g}n(1 + a_kappa^2) Vms^2", head)

    # (*) some a_j != 0 with (A+1)m < j < kappa and m not dividing j
    starred = [j for j in coeffs if (A + 1) * m < j < kappa and j % m != 0]
    if starred:
        value = (rho + 1) * p.Vms + f * (rho - A - 1) * p.n * p.Vms ** 2
        return Bound(value, f"({rho}+1) Vms + {f:g}n({rho}-{A}-1) Vms^2",
                     head + f"; (*) nonzero a_j with {(A+1)*m} < j < {kappa}, m does not divide j")

    # last case: (A+1) Vms + 2n(A + 2 sum a_jm^2) Vms^2, i.e. the A/2 blocks
    # at the level below and the surviving coefficients, each counted by f
    s = f * (A / 2 + sum(coeffs.get(j * m, 0) ** 2 for j in range(A + 1, rho + 1)))
    value = (A + 1) * p.Vms + s * p.n * p.Vms ** 2
    formula = (f"({A}+1) Vms + 2n({A} + 2 sum a_jm^2) Vms^2"
               f" = {A+1} Vms + {s:g} n Vms^2")
    return Bound(value, formula, head)


def corollary2(coeffs: dict[int, int], p: Params) -> Bound:
    """[MMU26] Cor. 2: simpler than Thm 6, and looser when beta = 0.

    delta = 1 whenever beta = 0, so a large a_jm that Thm 6 lets modulus
    switching absorb is still counted here; on 128x^72 + x^64 the paper puts
    the gap at about 12 bits and says Thm 6 should be preferred.
    """
    coeffs = _support(coeffs)
    kappa = max(coeffs)
    if (na := _not_applicable("Cor. 2", kappa)):
        return na
    m, rho, beta, A = bsgs_params(kappa)
    f = gamma_eps(p)
    delta = 1 if beta == 0 else 0
    s = ceil(rho / 2) + delta * sum(coeffs.get(j * m, 0) ** 2 for j in range(A + 1, rho + 1))
    value = (rho + 1) * p.Vms + f * s * p.n * p.Vms ** 2
    return Bound(value, f"({rho}+1) Vms + {f:g}n(ceil({rho}/2) + {delta}*sum a_jm^2) Vms^2")


def multiplications(coeffs: dict[int, int], method: str, params: Params) -> int:
    """Ciphertext-ciphertext multiplications the circuit actually performs."""
    circuit, out = (sm_circuit if method == "sm" else bsgs_circuit)(coeffs, params)
    return sum(1 for step in circuit.used_steps(out) if step.op == "mul")


def compare_algorithms(coeffs: dict[int, int], p: Params) -> dict:
    """[MMU26] Sec. 5.2, "Choosing the algorithm".

    The final version compares the two strategies on three axes rather than by
    a single number: multiplicative depth (SM is minimal, BSGS usually needs
    one or two more levels), the noise, and the number of ciphertext-ciphertext
    multiplications (about kappa-1 for a dense SM against 3 sqrt(kappa) for
    BSGS, while a sparse polynomial only costs SM the powers it needs).
    """
    out = {}
    for name, build in (("SM", sm_circuit), ("BSGS", bsgs_circuit)):
        circuit, node = build(coeffs, p)
        out[name] = {
            "depth": node.level,
            "log2_variance": log2(node.var),
            "multiplications": sum(1 for s in circuit.used_steps(node) if s.op == "mul"),
        }

    def winner(key: str, tol: float = 0.0) -> str:
        a, b = out["SM"][key], out["BSGS"][key]
        if abs(a - b) <= tol:
            return "equal"
        return "SM" if a < b else "BSGS"

    axes = {
        "depth": winner("depth"),
        "noise": winner("log2_variance", 5e-3),
        "multiplications": winner("multiplications"),
    }
    wins = {v for v in axes.values() if v != "equal"}
    if len(wins) == 1:
        recommended, why = wins.pop(), "better or equal on every count"
    else:
        recommended, why = "depends", (
            "SM keeps the depth, and hence the ciphertext modulus, minimal and is "
            "preferable for sparse polynomials; BSGS buys fewer multiplications for "
            "one or two extra levels")
    return {
        "SM": out["SM"], "BSGS": out["BSGS"],
        "axes": axes, "recommended": recommended, "why": why,
    }
