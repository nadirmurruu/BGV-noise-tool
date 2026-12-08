"""Noise tracking over an arbitrary BGV circuit.

Every ciphertext is a node carrying

  var          variance of the coefficients of its critical quantity
  level        number of moduli already consumed (0 = fresh, at the top modulus)
  deps         set of input ciphertexts it depends on
  origin       the ciphertext this node is, modulus switches aside: a switch
               changes the modulus and the noise, not which ciphertext it is
  rot_root     the ciphertext the node is a rotation of, and `rot_exp` the
               exponent of the automorphism x -> x^rot_exp, modulo 2n, that
               takes rot_root to it (1 when no rotation was applied).
               Consecutive rotations are composed into one, see "Rotations"
               below, so rot(rot(c,3),5) has root c and exponent 15
  rot_from     for a rotation, the node the run of consecutive rotations it
               belongs to was applied to, so that the trace records
               rot(rot(c,3),5) as one rotation of c
  rot_prev     for a rotation, the node it is applied to, this one and not the
               start of the run: walking it back says which ciphertexts the
               node is a rotation of, which is what Thm 4 asks
  uid          a serial number, so that the trace records which node each
               step produced and from which operands: the report counts only
               the steps the output actually depends on
  multiple_of  the node whose critical quantity this one is an exact integer
               multiple of, and `multiple` that integer, so that
               nu(self) = multiple * nu(multiple_of).  Plaintext-scalar
               multiplication, addition and the addition of a plaintext
               constant propagate it; every other operation starts a new base.
               It is what makes x + x and 2*x agree
  poly_in      the single input ciphertext this node is a polynomial in, when
               it is one: additions, multiplications, plaintext scalars and
               plaintext constants preserve it, a rotation or a second input
               clears it
  powers       when poly_in is set, the powers of poly_in the node contains,
               as a bit mask: bit k is set when x^k appears.  The input is
               {1}, a product has every i + j over its two operands, a sum the
               union of both; scalars and modulus switches keep it.  Bit 0 is
               the plaintext constant term, set exactly from `constant_term`;
               the other bits may include a power whose terms cancel, which is
               the safe side.  It is what tells x*x + x^3 (distinct powers)
               from x*x + x*x (the same power, computed twice).  A Python
               integer is used rather than a set because a sum of blocks in
               baby-step giant-step carries up to kappa powers, and a set of a
               million integers per intermediate node exhausts the memory
  constant_term  the plaintext constant term of the polynomial, when it is
               known exactly (0 for an input), None after a rotation

Each ciphertext-ciphertext product is charged with the theorem of [MMU26]
Sec. 4 that covers it:

  the same ciphertext               squaring                  Thm 2  (4+eps) n Vms^2
  a ciphertext and a rotation of it ciphertext x its rotation Thm 4  (2+eps) n Vms^2
  any other operands sharing an     dependent ciphertexts     Thm 3  (4+eps) n Vms^2
  input, two rotations of the same
  ciphertext included
  operands sharing no input         independent ciphertexts   Thm 1  (2+eps) n Vms^2

Rotations.  rot(c, k) is the automorphism x -> x^k followed by one key switch.
Only odd k are accepted, since x -> x^k is an automorphism of Z[x]/(x^n + 1)
only then, and k only matters modulo 2n.  The tool adopts two conventions:

  consecutive rotations are one rotation.  rot(rot(c, j), k) is treated as
    rot(c, j*k mod 2n), the composed automorphism followed by a single key
    switch, and not as two rotations with a key switch each: the estimate is
    that of a circuit that evaluates the composition as one rotation.  A
    modulus switch between the two does not change the theorem that is
    chosen, since automorphisms commute with modulus switching, but the
    trace then keeps both rotations, with the switch between them.
  a rotation by the identity is not applied.  When k = 1 mod 2n, or when a
    composition comes back to x -> x, the result is the ciphertext itself,
    with no key switch, and it is not counted as a rotation.

Thm 4 is used only in the configuration it proves: one operand is a
ciphertext c, up to modulus switches, and the other is reached from c by one
or more rotations.  That covers c * rot(c,5) in either order, with modulus
switches in between, and c * rot(rot(c,3),5), which is c times the rotation
x -> x^15.  It also covers y * rot(y,3) where y is itself rot(c,5): y is an
extended ciphertext of its own once its key switch is done, and rot(y,3) is a
rotation of it, which is Thm 4 with c := y.  Two rotations of the same
ciphertext are not of this form, since neither operand is reached from the
other: rot(c,3) * rot(c,5) is a product of two possibly dependent
ciphertexts, Thm 3, and so is the same rotation written twice,
rot(c,5) * rot(c,5).  Writing a rotation twice is two rotations, each with
its own key switch, so rot(c,3) * rot(rot(c,3),5) is Thm 3 as well: the two
rot(c,3) are different ciphertexts.  Naming it is what makes the pair, as in
y = rot(c,3) followed by y * rot(y,5), which is Thm 4.  Everything else that
shares an input is Thm 3 too, even
when a rotation appears somewhere inside an operand: a sum, a product, a
plaintext scalar or a plaintext constant ends the chain, so
(c + rot(c)) * rot(c), (c * rot(c)) * rot(c), (3*c) * rot(c),
(c + 1) * rot(c) and (a*b) * b are all Thm 3.

Plaintext constants.  c + gamma, for an integer gamma, adds a plaintext and
leaves the noise as it is: nu(c + gamma) has the variance of nu(c), and the
two add exactly, so x + (x + 1) is 2 nu(x).  It is still a different
ciphertext, with its own origin and its own rotation root: (x + 1) * rot(x,5)
is Thm 3, since rot(x,5) is not a rotation of x + 1, while y * rot(y,5) with
y = x + 1 is Thm 4.  Adding a plaintext is deterministic, so x + 1 written
twice is the same ciphertext both times: (x + 1) * rot(x + 1, 5) is Thm 4,
like x * rot(x,5), and (x + 1) * (x + 1) is a squaring.  The constant is
recorded as the power x^0,
so that (x + 1) * x^2 is seen to contain x^2 as well as x^3.  In a sum, x^0 is
never a power in common: a constant carries no noise.

Additions follow [MMU26] Prop. 3, in four cases:

  same base, i.e. the two critical quantities are integer multiples of one and
    the same quantity: exactly nu = (k1 + k2) nu_base, so
    Var = (k1 + k2)^2 Var(nu_base) by Prop. 1(4)
  no input in common: Var = V1 + V2, Prop. 2
  both polynomials in the same single input ciphertext, with no power in
    common, the constant x^0 aside: Var = V1 + V2.  This is the "in
    particular" case of Prop. 3, where the covariance is proved null for
    distinct powers, extended to the sums Sec. 5 performs -- Thms 5 and 6 are
    proved by summing those variances without a covariance term
  anything else dependent: Var <= V1 + V2 + 2 sqrt(V1 V2), the general bound of
    Prop. 3, e.g. y + rot(y,5) or (a*b) + a.  This includes two polynomials in
    one input that share a power, e.g. x*x + x*x, where the two products are
    separate nodes but the same power, or x + ms(x): their noises coincide, so
    the covariance is not null, and the bound is then exactly 4 V

Convention of the paper: a modulus switch is performed before every
multiplication, and before an addition whose operands sit at different levels.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from math import sqrt

from .params import Params


def _shared_poly(a: "Ct", b: "Ct") -> "Ct | None":
    """The single input both operands are polynomials in, if there is one."""
    return a.poly_in if (a.poly_in is not None and a.poly_in is b.poly_in) else None


def _exponents(mask: int, limit: int | None = None) -> list[int]:
    """The powers recorded in a mask, smallest first: bit k stands for x^k."""
    out = []
    while mask and (limit is None or len(out) < limit):
        low = mask & -mask
        out.append(low.bit_length() - 1)
        mask ^= low
    return out


def _product_powers(a: "Ct", b: "Ct") -> int | None:
    """Powers of the shared input in a * b: every i + j, i.e. the mask of one
    operand shifted by each power of the other."""
    if _shared_poly(a, b) is None:
        return None
    few, many = sorted((a.powers, b.powers), key=int.bit_count)
    out = 0
    for i in _exponents(few):
        out |= many << i
    return out


def _constant_power(mask: int | None, constant_term: int | None) -> int | None:
    """Set the x^0 bit exactly when the constant term is known to be nonzero.

    A None mask means the node is not tracked as a polynomial in one input;
    an unknown constant term leaves the bit as it is."""
    if mask is None or constant_term is None:
        return mask
    return (mask | 1) if constant_term else (mask & ~1)


def _sum_or_none(a: int | None, b: int | None) -> int | None:
    return a + b if a is not None and b is not None else None


@dataclass
class Step:
    """One line of the noise trace."""
    op: str
    detail: str
    level: int
    var: float
    var_before: float | None = None   # variance before a modulus switch
    uid: int = -1                     # the node this step produced
    args: tuple = ()                  # the uids of the nodes it was computed from


LABEL_LIMIT = 48        # a composed label doubles at every squaring


class Circuit:
    """Builds ciphertext nodes and records every operation performed on them."""

    def __init__(self, params: Params):
        self.p = params
        self.trace: list[Step] = []
        self.inputs: dict[str, "Ct"] = {}
        self._named = 0
        self._uids = 0
        # c + gamma already computed, by (ciphertext, level, gamma): adding a
        # plaintext is deterministic, so computing it again gives the same one
        self._plain: dict[tuple[int, int, int], "Ct"] = {}

    def _new_uid(self) -> int:
        self._uids += 1
        return self._uids

    def used_steps(self, out: "Ct") -> list[Step]:
        """The steps the output actually depends on, in trace order.

        A circuit may compute values it never uses (a line whose result no
        later line reads, a giant power no block needs): those steps stay in
        the trace, but they cost nothing in the evaluation that matters, so
        the counts and the modulus chain are taken from this list.  The same
        holds for a rotation that only feeds the next one: the two are
        composed into a single rotation, see the module docstring."""
        parents = {s.uid: s.args for s in self.trace}
        seen: set[int] = set()
        stack = [out.uid]
        while stack:
            uid = stack.pop()
            if uid not in seen:
                seen.add(uid)
                stack.extend(parents.get(uid, ()))
        return [s for s in self.trace if s.uid in seen]

    def _label(self, text: str) -> str:
        """Labels are for reading the trace, so they are kept short: composing
        them doubles their length at every squaring, which at depth 30 is a
        gigabyte of text per node."""
        if len(text) <= LABEL_LIMIT:
            return text
        self._named += 1
        return f"t{self._named}"

    # -- construction --------------------------------------------------------

    def input(self, name: str | None = None) -> "Ct":
        """A fresh ciphertext, straight out of encryption."""
        name = name or f"c{len(self.inputs)}"
        if name in self.inputs:
            return self.inputs[name]
        ct = Ct(self, var=self.p.Vclean, level=0, deps=frozenset({name}), label=name)
        ct.poly_in = ct                   # a polynomial in itself, of degree one
        ct.powers = 1 << 1                # the single power x^1
        self.inputs[name] = ct
        self._log("input", name, ct)
        return ct

    def _log(self, op: str, detail: str, ct: "Ct", var_before: float | None = None,
             args: tuple = ()) -> "Ct":
        self.trace.append(Step(op, detail, ct.level, ct.var, var_before,
                               ct.uid, tuple(x.uid for x in args)))
        return ct

    def _same_as(self, a: "Ct", label: str) -> "Ct":
        """A new node for the very same ciphertext as `a`: what a rotation by
        the identity, which is not applied, returns."""
        return Ct(self, var=a.var, level=a.level, deps=a.deps, label=label,
                  switched=a.switched, origin=a.origin,
                  rot_root=a.rot_root, rot_exp=a.rot_exp, rot_from=a.rot_from,
                  rot_prev=a.rot_prev,
                  multiple_of=a.multiple_of, multiple=a.multiple,
                  poly_in=a.poly_in, powers=a.powers, constant_term=a.constant_term)

    # -- operations ----------------------------------------------------------

    def modswitch(self, a: "Ct", to_level: int | None = None) -> "Ct":
        """Modulus switch.  [MMU26] Lemma 3: the new variance is Vms, whatever
        the old one was (assuming the modulus ratio is large enough).  The
        result is still the same ciphertext, so it keeps origin and its
        rotation data: Thm 4 itself switches both operands before the product."""
        target = a.level + 1 if to_level is None else to_level
        if target <= a.level:
            return a
        out = Ct(self, var=self.p.Vms, level=target, deps=a.deps,
                 label=self._label(f"ms({a.label})"), switched=True, origin=a.origin,
                 rot_root=a.rot_root, rot_exp=a.rot_exp, rot_prev=a.rot_prev,
                 poly_in=a.poly_in,
                 powers=a.powers, constant_term=a.constant_term)
        return self._log("modswitch", f"{a.label} -> level {target}", out,
                         var_before=a.var, args=(a,))

    def mul(self, a: "Ct", b: "Ct") -> "Ct":
        """Ciphertext-ciphertext multiplication, preceded by a modulus switch of
        both operands, as assumed throughout [MMU26] Sec. 4."""
        level = max(a.level, b.level) + 1
        a_ms, b_ms = self.modswitch(a, level), self.modswitch(b, level)
        p = self.p

        if a is b or a.origin is b.origin:
            factor, why = p.factor_square, "squaring (Thm 2)"
        elif a.is_rotation_pair(b):
            factor, why = p.factor_rotation, "ciphertext x its rotation (Thm 4)"
        elif a.rot_root is b.rot_root:
            # both operands are rotations of one ciphertext: Thm 4 covers a
            # ciphertext times its rotation, not two rotations of it
            what = ("the same rotation twice" if a.rot_exp == b.rot_exp
                    else "two rotations of one ciphertext")
            factor, why = p.factor_dependent, f"{what}, dependent ciphertexts (Thm 3)"
        elif a.deps & b.deps:
            factor, why = p.factor_dependent, "dependent ciphertexts (Thm 3)"
        else:
            factor, why = p.factor_independent, "independent ciphertexts (Thm 1)"

        var = factor * p.n * p.Vms ** 2
        constant_term = (a.constant_term * b.constant_term
                         if a.constant_term is not None and b.constant_term is not None
                         else None)
        out = Ct(self, var=var, level=level, deps=a.deps | b.deps,
                 label=self._label(f"({a.label}*{b.label})"), poly_in=_shared_poly(a, b),
                 powers=_constant_power(_product_powers(a, b), constant_term),
                 constant_term=constant_term)
        return self._log("mul", f"{a.label} * {b.label}: {why}, {factor:.2f}n Vms^2", out,
                         args=(a_ms, b_ms))

    def add(self, a: "Ct", b: "Ct") -> "Ct":
        """Homomorphic addition, [MMU26] Prop. 3.  Operands are brought to a
        common level first; the one with the larger modulus is modulus switched
        down, which resets its variance to Vms."""
        level = max(a.level, b.level)
        a_ms, b_ms = self.modswitch(a, level), self.modswitch(b, level)
        label = self._label(f"({a.label}+{b.label})")
        shared = _shared_poly(a_ms, b_ms)
        constant_term = _sum_or_none(a_ms.constant_term, b_ms.constant_term)
        powers = (_constant_power(a_ms.powers | b_ms.powers, constant_term)
                  if shared is not None else None)
        if a_ms.multiple_of is b_ms.multiple_of:
            # the two critical quantities are multiples of the same one, so
            # they add exactly instead of as independent summands
            base = a_ms.multiple_of
            k = a_ms.multiple + b_ms.multiple
            out = Ct(self, var=k ** 2 * base.var, level=level,
                     deps=a.deps | b.deps, label=label,
                     multiple_of=base, multiple=k, poly_in=shared,
                     powers=powers, constant_term=constant_term)
            detail = f"{a.label} + {b.label}: {k} * the same critical quantity"
        else:
            # powers in common, the constant x^0 aside: a constant carries no noise
            common = (a_ms.powers & b_ms.powers & ~1) if shared is not None else 0
            if not (a.deps & b.deps):
                var, why = a_ms.var + b_ms.var, "independent (Prop. 2)"
            elif shared is not None and not common:
                var, why = (a_ms.var + b_ms.var,
                            "polynomials in one ciphertext, distinct powers (Prop. 3)")
            else:
                var = a_ms.var + b_ms.var + 2 * sqrt(a_ms.var * b_ms.var)
                if common:
                    shown = ", ".join(f"x^{k}" for k in _exponents(common, 3))
                    more = ", ..." if common.bit_count() > 3 else ""
                    why = (f"same power {shown}{more} in both, "
                           "Prop. 3 with the covariance term")
                else:
                    why = "dependent, Prop. 3 with the covariance term"
            out = Ct(self, var=var, level=level, deps=a.deps | b.deps,
                     label=label, poly_in=shared, powers=powers,
                     constant_term=constant_term)
            detail = f"{a.label} + {b.label}: {why}"
        return self._log("add", detail, out, args=(a_ms, b_ms))

    def scalar_mul(self, a: "Ct", gamma: int) -> "Ct":
        """Multiplication by a plaintext integer, [MMU26] Prop. 1(4):
        Var(gamma nu) = gamma^2 Var(nu)."""
        constant_term = gamma * a.constant_term if a.constant_term is not None else None
        powers = (a.powers if gamma else 0) if a.powers is not None else None
        out = Ct(self, var=a.var * gamma ** 2, level=a.level, deps=a.deps,
                 label=self._label(f"{gamma}*{a.label}"), poly_in=a.poly_in,
                 powers=_constant_power(powers, constant_term),
                 constant_term=constant_term,
                 multiple_of=a.multiple_of, multiple=gamma * a.multiple)
        return self._log("scalar", f"{gamma} * {a.label}", out, args=(a,))

    def add_plain(self, a: "Ct", gamma: int) -> "Ct":
        """Addition of an integer plaintext constant.

        The noise is unchanged, nu(c + gamma) = nu(c) as far as the variance
        goes, so the result stays an exact multiple of the same critical
        quantity.  It is a new ciphertext all the same, with its own origin
        and rotation root, and the constant becomes the power x^0 of the
        polynomial: dropping it would make (x + gamma) * y simulate x * y,
        which is not the circuit that was asked for.

        The addition is deterministic: the same constant added to the same
        ciphertext, at the same level, gives the same ciphertext again, so
        (x + 1) * rot(x + 1, 5) is a ciphertext times its rotation (Thm 4)."""
        if isinstance(gamma, bool) or not isinstance(gamma, int):
            raise TypeError("a plaintext constant must be an integer")
        if gamma == 0:
            return a
        key = (a.origin.uid, a.level, gamma)
        if key in self._plain:
            out = self._same_as(self._plain[key], self._label(f"({a.label}+{gamma})"))
            return self._log("add_plain", f"{a.label} + plaintext {gamma}: the same "
                             "ciphertext as before", out, args=(a,))
        constant_term = a.constant_term + gamma if a.constant_term is not None else None
        out = Ct(self, var=a.var, level=a.level, deps=a.deps,
                 label=self._label(f"({a.label}+{gamma})"), poly_in=a.poly_in,
                 powers=_constant_power(a.powers, constant_term),
                 constant_term=constant_term,
                 multiple_of=a.multiple_of, multiple=a.multiple)
        self._plain[key] = out
        return self._log("add_plain", f"{a.label} + plaintext {gamma}", out, args=(a,))

    def rotate(self, a: "Ct", k: int = 5) -> "Ct":
        """Rotation by the automorphism x -> x^k, followed by one key switch.
        The variance is unchanged.  The result is a new ciphertext that
        remembers which one it rotates and by which automorphism, which is
        what Thm 4 needs.

        The two conventions of the module docstring apply.  Consecutive
        rotations are one rotation: rot(rot(c,3),5) is recorded as the single
        rotation x -> x^15 of c, with one key switch.  A rotation by the
        identity is not applied: k = 1 mod 2n, or a composition that comes back
        to x -> x, returns the ciphertext itself, logged as an "identity" step
        that is not counted as a rotation.

        k must be odd: x -> x^k is an automorphism of Z[x]/(x^n + 1) only
        then.  It only matters modulo 2n."""
        if isinstance(k, bool) or not isinstance(k, int):
            what = f"the ciphertext {k.label}" if isinstance(k, Ct) else repr(k)
            raise ValueError(f"rot(c, k) needs an integer k, got {what}")
        if k % 2 == 0:
            raise ValueError(f"rot(c, {k}): k must be odd, since x -> x^k is an "
                             "automorphism of Z[x]/(x^n + 1) only for odd k")
        two_n = 2 * self.p.n
        label = self._label(f"rot({a.label},{k})")

        if k % two_n == 1:
            out = self._same_as(a, label)
            return self._log("identity", f"rot({a.label}, {k}): k = 1 mod 2n, "
                             "the identity, not applied", out, args=(a,))

        # a run of consecutive rotations is one rotation of the node the first
        # of them was applied to
        src = a.rot_from if a.rot_from is not None else a
        exp = (a.rot_exp * k) % two_n
        composed = a.rot_exp != 1

        if exp == 1:
            # the composition comes back to x -> x: nothing is applied
            if src.rot_exp == 1:
                out = self._same_as(src, label)
            else:
                # a modulus switch inside the chain of rotations: the result is
                # rot_root up to modulus switches, at the level reached here
                root = a.rot_root
                out = Ct(self, var=a.var, level=a.level, deps=a.deps, label=label,
                         switched=a.switched, origin=root.origin,
                         rot_root=root, rot_exp=1,
                         poly_in=root.poly_in, powers=root.powers,
                         constant_term=root.constant_term)
            return self._log("identity", f"rot({a.label}, {k}): with the previous "
                             "rotation it is the identity, not applied",
                             out, args=(src,))

        out = Ct(self, var=a.var, level=a.level, deps=a.deps, label=label,
                 rot_root=a.rot_root, rot_exp=exp, rot_from=src, rot_prev=a,
                 constant_term=None)
        if composed:
            of = src.label if src.rot_exp == 1 else a.rot_root.label
            detail = (f"rot({a.label}, {k}): with the previous rotation, "
                      f"one rotation x -> x^{exp} of {of}")
        else:
            detail = f"rot({a.label}, {k})"
        return self._log("rotate", detail, out, args=(src,))

    def power(self, a: "Ct", j: int) -> "Ct":
        """c^j by square-and-multiply (binary powering)."""
        if j < 1:
            raise ValueError("exponent must be >= 1")
        result = None
        base = a
        bits = bin(j)[2:][::-1]
        for i, bit in enumerate(bits):
            if bit == "1":
                result = base if result is None else self.mul(result, base)
            if i < len(bits) - 1:
                base = self.mul(base, base)
        return result


@dataclass(eq=False)
class Ct:
    """A ciphertext node.  Operators let a circuit be written as an expression."""

    circuit: Circuit
    var: float
    level: int
    deps: frozenset
    label: str
    switched: bool = False
    origin: "Ct | None" = field(default=None, repr=False)
    rot_root: "Ct | None" = field(default=None, repr=False)
    rot_exp: int = 1                     # x -> x^rot_exp from rot_root, mod 2n
    rot_from: "Ct | None" = field(default=None, repr=False)  # the run's source
    rot_prev: "Ct | None" = field(default=None, repr=False)  # what it rotates
    multiple_of: "Ct | None" = field(default=None, repr=False)
    multiple: int = 1
    poly_in: "Ct | None" = field(default=None, repr=False)
    powers: int | None = field(default=None, repr=False)   # bit k: x^k appears
    constant_term: int | None = 0        # plaintext constant term, when known
    uid: int = field(default=0, init=False, repr=False)

    def __post_init__(self):
        self.uid = self.circuit._new_uid()
        if self.origin is None:          # a new ciphertext, not a switched copy
            self.origin = self
        if self.multiple_of is None:     # a new critical quantity, not a multiple
            self.multiple_of = self
        if self.rot_root is None:        # not reached by rotating anything
            self.rot_root = self

    def rotates(self, other: "Ct") -> bool:
        """True when this node is reached from `other` by one or more
        rotations, modulus switches aside."""
        node = self.rot_prev
        while node is not None:
            if node.origin is other.origin:
                return True
            node = node.rot_prev
        return False

    def is_rotation_pair(self, other: "Ct") -> bool:
        """True when one node is a ciphertext, up to modulus switches, and the
        other is reached from it by rotations: the configuration of Thm 4,
        with that ciphertext in the role of c.  Two rotations of the same
        ciphertext are not a rotation pair, since neither is reached from the
        other; a sum, a product, a plaintext scalar or a plaintext constant
        starts a new root."""
        return self.rotates(other) or other.rotates(self)

    # the level reached counts the multiplicative depth of this node
    @property
    def depth(self) -> int:
        return self.level

    def __mul__(self, other):
        if isinstance(other, int):
            return self.circuit.scalar_mul(self, other)
        return self.circuit.mul(self, other)

    __rmul__ = __mul__

    def __add__(self, other):
        if isinstance(other, int):
            return self.circuit.add_plain(self, other)
        return self.circuit.add(self, other)

    __radd__ = __add__

    def __sub__(self, other):
        if isinstance(other, int):
            return self.circuit.add_plain(self, -other)
        return self.circuit.add(self, self.circuit.scalar_mul(other, -1))

    def __rsub__(self, other):
        # a plaintext constant minus a ciphertext
        if isinstance(other, int):
            return self.circuit.add_plain(self.circuit.scalar_mul(self, -1), other)
        return NotImplemented

    def __neg__(self):
        return self.circuit.scalar_mul(self, -1)

    def __pow__(self, j: int):
        return self.circuit.power(self, j)
