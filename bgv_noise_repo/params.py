"""BGV parameters and the base variances of the average-case noise model.

References are to "From Dependent Ciphertexts to Sharp Bounds for Polynomial
Evaluation in BGV", cited below as [MMU26].
"""

from __future__ import annotations

from dataclasses import dataclass
from math import erfc, log2, sqrt


@dataclass
class Params:
    """Scheme parameters.

    n      ring dimension (power of two)
    t      plaintext modulus, t = 1 mod 2n
    sigma  standard deviation of the error distribution chi_e
    key    secret key distribution: "ternary" (uniform in {-1,0,1}, Vs = 2/3)
           or "hamming" (ternary with fixed Hamming weight h, Vs = h/n)
    h      Hamming weight, only used when key == "hamming" (default n/2)
    D      tail parameter for the decryption-failure bound, [MMU26] Sec. 6.2
    alpha  modulus-switching dominance parameter, [MMU26] Remark 2 (1/100)
    margin whether to add the eps = 6*alpha correction of [MMU26] Remark 2

    Every multiplication factor is the one proved in the paper: 4n Vms^2 for a
    squaring (Thm 2) and for any two dependent ciphertexts (Thm 3), 2n Vms^2
    for a ciphertext times a rotation of itself (Thm 4) and for two
    independent ciphertexts (Thm 1).
    """

    n: int = 1 << 13
    t: int = 65537
    sigma: float = 3.19
    key: str = "ternary"
    h: int | None = None
    D: float = 8.0
    alpha: float = 0.01
    margin: bool = True

    def __post_init__(self):
        """Reject parameters the formulas do not cover, instead of computing
        numbers for them.  t = 1 mod 2n is what batching needs, but no noise
        formula uses it, so it is not enforced."""
        if isinstance(self.n, bool) or not isinstance(self.n, int) or self.n < 2 \
                or self.n & (self.n - 1):
            raise ValueError(f"n must be a power of two, got {self.n}")
        if isinstance(self.t, bool) or not isinstance(self.t, int) or self.t < 2:
            raise ValueError(f"t must be an integer >= 2, got {self.t}")
        if not self.sigma > 0:
            raise ValueError(f"sigma must be positive, got {self.sigma}")
        if not self.D > 0:
            raise ValueError(f"D must be positive, got {self.D}")
        if not 0 < self.alpha < 1:
            raise ValueError(f"alpha must lie strictly between 0 and 1, got {self.alpha}")
        if self.key not in ("ternary", "hamming"):
            raise ValueError(f"unknown key distribution {self.key!r}")
        if self.key == "hamming" and self.h is not None and not 1 <= self.h <= self.n:
            raise ValueError(f"the Hamming weight must lie between 1 and n, got {self.h}")

    # ---- distribution variances -------------------------------------------

    @property
    def Ve(self) -> float:
        return self.sigma ** 2

    @property
    def Vs(self) -> float:
        if self.key == "ternary":
            return 2.0 / 3.0
        if self.key == "hamming":
            h = self.h if self.h is not None else self.n // 2
            return h / self.n
        raise ValueError(f"unknown key distribution {self.key!r}")

    @property
    def Vu(self) -> float:
        # u is sampled from chi_s during encryption
        return self.Vs

    # ---- noise variances ---------------------------------------------------

    @property
    def Vclean(self) -> float:
        """Variance of the coefficients of a fresh critical quantity, [MMU26] Eq. (1)."""
        n, t = self.n, self.t
        return t ** 2 * (1 / 12 + n * self.Ve * self.Vu + self.Ve + n * self.Ve * self.Vs)

    @property
    def Vms(self) -> float:
        """Variance right after a modulus switch, [MMU26] Eq. (4): n * t^2/12 * Vs."""
        return self.n * self.t ** 2 / 12 * self.Vs

    @property
    def eps(self) -> float:
        """Safety margin of [MMU26] Remark 2."""
        return 6 * self.alpha if self.margin else 0.0

    # ---- multiplication factors -------------------------------------------

    @property
    def factor_square(self) -> float:
        """Squaring a ciphertext: [MMU26] Thm 2, Var = (4+eps) n Vms^2."""
        return 4.0 + self.eps

    @property
    def factor_dependent(self) -> float:
        """Product of two distinct, possibly dependent ciphertexts: [MMU26] Thm 3,
        Var = (4+eps) n Vms^2."""
        return 4.0 + self.eps

    @property
    def factor_independent(self) -> float:
        """Product of two independent ciphertexts: [MMU26] Thm 1, (2+eps)n Vms^2.
        """
        return 2.0 + self.eps

    @property
    def factor_rotation(self) -> float:
        """Product of a ciphertext by a rotation of itself: [MMU26] Thm 4."""
        return 2.0 + self.eps

    # ---- correctness -------------------------------------------------------

    def min_modulus(self, V: float) -> float:
        """Smallest final modulus q guaranteeing correct decryption: q >= 2 D sqrt(2V)."""
        return 2 * self.D * sqrt(2 * V)

    def failure_probability(self, V: float, q: float) -> float:
        """P(||nu||_inf > q/2) <= n (1 - erf(q / (2 sqrt(2V)))), [MMU26] Sec. 6.2."""
        return self.n * erfc(q / (2 * sqrt(2 * V)))

    def min_prime(self, V: float) -> float:
        """Lower bound on an intermediate prime: p_l > sqrt(V / (alpha Vms))."""
        return sqrt(V / (self.alpha * self.Vms))

    def summary(self) -> dict:
        return {
            "n": self.n,
            "t": self.t,
            "sigma": self.sigma,
            "key": self.key if self.key != "hamming" else f"hamming(h={self.h or self.n // 2})",
            "Vs": self.Vs,
            "Ve": self.Ve,
            "log2_Vclean": log2(self.Vclean),
            "log2_Vms": log2(self.Vms),
            "eps": self.eps,
            "D": self.D,
            "alpha": self.alpha,
        }
