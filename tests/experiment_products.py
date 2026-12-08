"""Measure the factor F in Var(nu_mul) = F n Vms^2, by simulating BGV.

    python3 tests/experiment_products.py [samples] [n]

The theorems of [MMU26] Sec. 4 predict F = 4 for a squaring (Thm 2) and for two
dependent ciphertexts (Thm 3), and F = 2 for two independent ones (Thm 1) and
for a ciphertext times a rotation of itself (Thm 4).  This script builds an
exact BGV instance, performs each product and measures F, so that the
configurations the theorems do not name can be compared with the ones they do.

It also measures the covariance of sums, which is what the addition rules of
Prop. 3 turn on, and Lemma 3 under two key-switching constructions.

It is an experiment, not a test: it asserts nothing and the tool does not
depend on it.  Everything is exact integer arithmetic in R = Z[x]/(x^n+1);
ring products use Kronecker substitution, so Python's big-int multiplication
does the work, and the whole thing needs only the standard library.

Two details decide whether the result means anything.  Key switching uses
digit decomposition: the single-term construction the paper shows as an
illustration carries an error of the order of sigma_k(c1) t e, which no
modulus switch can absorb and which drowns every measurement.  And F is
reported both against Vms and normalised by the measured variances of the two
operands, since at a small n the modulus switch does not land exactly on Vms.

Smaller rings are used than in the paper: the factors are structural, and
n = 2^13 here would take hours instead of a minute.
"""

import random
import sys
import time

import random
from math import sqrt


# ---------------------------------------------------------------- ring ops

def ring_mul(a, b, n, Q):
    """Negacyclic product in Z_Q[x]/(x^n+1) by Kronecker substitution."""
    bits = 2 * Q.bit_length() + n.bit_length() + 2
    A = 0
    for i in reversed(range(n)):
        A = (A << bits) | (a[i] % Q)
    B = 0
    for i in reversed(range(n)):
        B = (B << bits) | (b[i] % Q)
    C = A * B
    mask = (1 << bits) - 1
    coeffs = []
    for _ in range(2 * n - 1):
        coeffs.append(C & mask)
        C >>= bits
    out = [0] * n
    for i, v in enumerate(coeffs):
        if i < n:
            out[i] = (out[i] + v) % Q
        else:
            out[i - n] = (out[i - n] - v) % Q
    return out


def ring_add(a, b, Q):
    return [(x + y) % Q for x, y in zip(a, b)]


def center(a, Q):
    """Representatives in [-Q/2, Q/2)."""
    return [x - Q if x > Q // 2 else x for x in (v % Q for v in a)]


def automorphism(a, k, n):
    """sigma_k : x -> x^k on the coefficients, with the sign from x^n = -1."""
    out = [0] * n
    for i, v in enumerate(a):
        j = (i * k) % (2 * n)
        if j < n:
            out[j] += v
        else:
            out[j - n] -= v
    return out


# ------------------------------------------------------------- sampling

def ternary(n, rnd):
    return [rnd.choice((-1, 0, 1)) for _ in range(n)]


def gaussian(n, sigma, rnd):
    return [round(rnd.gauss(0, sigma)) for _ in range(n)]


def uniform(n, Q, rnd):
    return [rnd.randrange(Q) for _ in range(n)]


# ----------------------------------------------------------------- scheme

class BGV:
    def __init__(self, n, t, p, q, sigma, rnd):
        self.n, self.t, self.p, self.q = n, t, p, q
        self.Q = p * q                      # modulus before the switch
        self.sigma, self.rnd = sigma, rnd
        self.s = ternary(n, rnd)

    def encrypt(self):
        """A fresh ciphertext of 0 at modulus Q (symmetric form: the message and
        the public key wash out after the modulus switch, Lemma 3)."""
        n, Q, t = self.n, self.Q, self.t
        c1 = uniform(n, Q, self.rnd)
        e = gaussian(n, self.sigma, self.rnd)
        c0 = ring_add([-v % Q for v in ring_mul(c1, self.s, n, Q)],
                      [(t * x) % Q for x in e], Q)
        return (c0, c1)

    def key_switch(self, c, k, base_bits=8):
        """sigma_k(c), brought back under s by key switching with digit
        decomposition.  The naive single-term key switching of the paper's
        illustration carries an error of the order of sigma_k(c1) t e, far too
        large to be absorbed by any modulus switch; a real method decomposes
        c1 in a small base, which is what every library does and what makes
        the key-switching error negligible, as the paper assumes."""
        n, Q, t = self.n, self.Q, self.t
        B = 1 << base_bits
        digits = (Q.bit_length() + base_bits - 1) // base_bits

        r0 = [v % Q for v in automorphism(c[0], k, n)]
        r1 = [v % Q for v in automorphism(c[1], k, n)]
        sk_rot = automorphism(self.s, k, n)

        acc0 = r0
        acc1 = [0] * n
        power = 1
        rest = list(r1)
        for _ in range(digits):
            d = [v % B for v in rest]                      # centred digits
            d = [x - B if x > B // 2 else x for x in d]
            rest = [(v - x) // B for v, x in zip(rest, d)]
            a = uniform(n, Q, self.rnd)
            e = gaussian(n, self.sigma, self.rnd)
            ksk0 = ring_add(ring_add([-v % Q for v in ring_mul(a, self.s, n, Q)],
                                     [(t * x) % Q for x in e], Q),
                            [(power * v) % Q for v in sk_rot], Q)
            dm = [v % Q for v in d]
            acc0 = ring_add(acc0, ring_mul(dm, ksk0, n, Q), Q)
            acc1 = ring_add(acc1, ring_mul(dm, a, n, Q), Q)
            power = (power * B) % Q
        return (acc0, acc1)

    def mod_switch(self, c):
        """Switch from Q = p q down to q, [MMU26] Sec. 3."""
        p, q, t, n = self.p, self.q, self.t, self.n
        tinv = pow(t, -1, p)

        def centred(v):                 # [-c t^-1]_p, centred as the paper writes it
            r = (-v * tinv) % p
            return r - p if r > p // 2 else r

        out = []
        for ci in c:
            delta = [t * centred(v) for v in ci]
            shifted = [(v + d) for v, d in zip(ci, delta)]
            assert all(v % p == 0 for v in shifted)
            out.append([(v // p) % q for v in shifted])
        return tuple(out)

    def nu(self, c):
        """The critical quantity [c0 + c1 s]_q, centred."""
        n, q = self.n, self.q
        return center(ring_add([v % q for v in c[0]],
                               ring_mul([v % q for v in c[1]], self.s, n, q), q), q)


def var(values):
    m = sum(values) / len(values)
    return sum((v - m) ** 2 for v in values) / len(values)


# ----------------------------------------------------------- the products

def naive_key_switch(scheme, c, k):
    """Key switching exactly as the paper's illustration writes it:
    ksk = (-a sk + t e + sigma_k(s), a), one term, no decomposition."""
    n, Q, t = scheme.n, scheme.Q, scheme.t
    a = uniform(n, Q, scheme.rnd)
    e = gaussian(n, scheme.sigma, scheme.rnd)
    sk_rot = automorphism(scheme.s, k, n)
    ksk0 = ring_add(ring_add([-v % Q for v in ring_mul(a, scheme.s, n, Q)],
                             [(t * x) % Q for x in e], Q),
                    [v % Q for v in sk_rot], Q)
    r0 = [v % Q for v in automorphism(c[0], k, n)]
    r1 = [v % Q for v in automorphism(c[1], k, n)]
    return (ring_add(r0, ring_mul(r1, ksk0, n, Q), Q), ring_mul(r1, a, n, Q))


def sums(scheme, samples):
    """Is the covariance null where the engine says it is?

    Additions follow Prop. 3: the engine adds variances when the two addends
    are polynomials in one ciphertext with no power in common, and takes the
    covariance term otherwise.  Measure Var(a+b) against Var(a) + Var(b): a
    ratio of 1 means the covariance vanishes, 2 that the two noises coincide.
    """
    rows = {}
    for _ in range(samples):
        c = scheme.encrypt()
        other = scheme.encrypt()
        n1 = scheme.nu(scheme.mod_switch(c))
        rot = scheme.nu(scheme.mod_switch(scheme.key_switch(c, 5)))
        ind = scheme.nu(scheme.mod_switch(other))
        deep = center(ring_mul(n1, n1, scheme.n, BIG), BIG)
        for label, a, b in [
            ("two independent ciphertexts        variances added, Prop. 2", n1, ind),
            ("a product and another ciphertext   variances added, distinct powers",
             deep, ind),
            ("a ciphertext and a rotation of it  covariance term in the tool", n1, rot),
            ("the very same critical quantity    covariance term, ratio 2", n1, list(n1)),
        ]:
            acc = rows.setdefault(label, [[], [], []])
            acc[0].extend(a)
            acc[1].extend(b)
            acc[2].extend(x + y for x, y in zip(a, b))

    print("\nProp. 3: Var(a+b) against Var(a) + Var(b)")
    print(f"{'sum':58} {'ratio':>7}")
    print("-" * 68)
    for label, (a, b, total) in rows.items():
        print(f"{label:58} {var(total) / (var(a) + var(b)):7.3f}")


def lemma3(scheme, samples):
    """Var(nu) after the modulus switch should be Vms whatever came before it.
    It is, for a plain ciphertext and for a rotation key switched with digit
    decomposition.  It is not for the naive construction, by fifty bits."""
    from math import log2
    Vms = scheme.n * scheme.t ** 2 / 12 * (2.0 / 3.0)
    plain, naive, digits = [], [], []
    for _ in range(samples):
        c = scheme.encrypt()
        plain.extend(scheme.nu(scheme.mod_switch(c)))
        digits.extend(scheme.nu(scheme.mod_switch(scheme.key_switch(c, 5))))
        naive.extend(scheme.nu(scheme.mod_switch(naive_key_switch(scheme, c, 5))))
    print(f"\nLemma 3: the critical quantity after a modulus switch, "
          f"against Vms = 2^{log2(Vms):.1f}")
    print(f"{'':54} {'log2 Var':>9} {'Var/Vms':>13}")
    print("-" * 80)
    for label, data in [("c itself", plain),
                        ("rot(c,5), key switched with digit decomposition", digits),
                        ("rot(c,5), key switched the naive way", naive)]:
        v = var(data)
        print(f"{label:54} {log2(v):9.1f} {v / Vms:13.3g}")
    print(f"the modulus is q = 2^{log2(scheme.q):.0f}, so the last line does not "
          "even decrypt")


N_SAMPLES = int(sys.argv[1]) if len(sys.argv) > 1 else 300
n = int(sys.argv[2]) if len(sys.argv) > 2 else 256
t, sigma = 65537, 3.19
p_mod, q_mod = (1 << 20) - 3, (1 << 45) - 55        # both coprime to t
BIG = 1 << 240                                      # wide enough for an exact product

Vs = 2.0 / 3.0
Vms = n * t ** 2 / 12 * Vs


def product_nu(scheme, u, v):
    """nu(u), nu(v) and their product in R, both operands modulus switched."""
    a = scheme.nu(scheme.mod_switch(u))
    b = scheme.nu(scheme.mod_switch(v))
    return a, b, center(ring_mul(a, b, scheme.n, BIG), BIG)


def configurations(scheme):
    c = scheme.encrypt()
    r3 = scheme.key_switch(c, 3)
    r5 = scheme.key_switch(c, 5)
    yield "c * c                       squaring, Thm 2", (c, c)
    yield "a * b                      independent, Thm 1", (c, scheme.encrypt())
    yield "c * rot(c,5)               Thm 4", (c, r5)
    yield "y * rot(y,3), y = rot(c,5)   Thm 4 with y as c", (r5, scheme.key_switch(r5, 3))
    yield "rot(c,3) * rot(c,5)        ?", (r3, r5)
    yield "c * rot(rot(c,3),5)        ?", (c, scheme.key_switch(r3, 5))
    yield "(c + rot(c,5)) * rot(c,5)  ?", (ring_add(c[0], r5[0], scheme.Q),
                                           ring_add(c[1], r5[1], scheme.Q)), r5
    yield "(c + rot(c,3)) * rot(c,5)  ?", (ring_add(c[0], r3[0], scheme.Q),
                                           ring_add(c[1], r3[1], scheme.Q)), r5
    b = scheme.encrypt()
    a = scheme.encrypt()
    yield "(a + b) * b                dependent, no rotation", (
        (ring_add(a[0], b[0], scheme.Q), ring_add(a[1], b[1], scheme.Q))), b
    two_c = ([(2 * v) % scheme.Q for v in c[0]], [(2 * v) % scheme.Q for v in c[1]])
    yield "(2c) * c                   the same ciphertext, scaled", (two_c, c)


def main():
    rnd = random.Random(20261201)
    scheme = BGV(n, t, p_mod, q_mod, sigma, rnd)
    first, allc, ops = {}, {}, {}
    start = time.time()
    for _ in range(N_SAMPLES):
        for item in configurations(scheme):
            if len(item) == 2:
                label, (u, v) = item
            else:
                label, u, v = item
            a, b, prod = product_nu(scheme, u, v)
            first.setdefault(label, []).append(prod[0])
            allc.setdefault(label, []).extend(prod)
            ops.setdefault(label, [[], []])
            ops[label][0].extend(a)
            ops[label][1].extend(b)
    print(f"n = {n}, t = {t}, sigma = {sigma}, ternary key (Vs = 2/3)")
    print(f"{N_SAMPLES} ciphertexts, {time.time()-start:.0f} s\n")
    print(f"{'product':54} {'F vs Vms':>9} {'F normalised':>13} {'Var(nu)/Vms':>12}")
    print("-" * 92)
    for label in first:
        fa = var(allc[label]) / (n * Vms ** 2)
        v1, v2 = var(ops[label][0]), var(ops[label][1])
        fn = var(allc[label]) / (n * v1 * v2)
        print(f"{label:54} {fa:9.2f} {fn:13.2f} "
              f"{v1 / Vms:6.2f},{v2 / Vms:5.2f}")
    sums(scheme, max(10, N_SAMPLES // 4))
    lemma3(scheme, max(10, N_SAMPLES // 20))


if __name__ == "__main__":
    main()
