"""Exact arithmetic in Q(sqrt 5) and Q(sqrt 3), used to evaluate walk weights exactly."""
from fractions import Fraction as Fr


class QR:
    """a + b*sqrt(d) with rational a, b and a fixed squarefree integer d > 1."""
    __slots__ = ("a", "b", "d")

    def __init__(self, a, b=0, d=5):
        self.a, self.b, self.d = Fr(a), Fr(b), d

    def _c(self, o):
        return o if isinstance(o, QR) else QR(o, 0, self.d)

    def __add__(self, o):
        o = self._c(o); return QR(self.a + o.a, self.b + o.b, self.d)
    __radd__ = __add__

    def __sub__(self, o):
        o = self._c(o); return QR(self.a - o.a, self.b - o.b, self.d)

    def __rsub__(self, o):
        return self._c(o) - self

    def __mul__(self, o):
        o = self._c(o)
        return QR(self.a * o.a + self.d * self.b * o.b, self.a * o.b + self.b * o.a, self.d)
    __rmul__ = __mul__

    def __pow__(self, n):
        r, x = QR(1, 0, self.d), self
        while n:
            if n & 1: r = r * x
            x = x * x; n >>= 1
        return r

    def sign(self):
        """Exact sign of a + b sqrt(d)."""
        a, b = self.a, self.b
        if a >= 0 and b >= 0: return 0 if (a == 0 and b == 0) else 1
        if a <= 0 and b <= 0: return -1
        # opposite signs: compare a^2 with d b^2
        s = a * a - self.d * b * b
        if s == 0: return 0
        return (1 if s > 0 else -1) * (1 if a > 0 else -1)

    def __eq__(self, o):
        return (self - self._c(o)).sign() == 0

    def __ge__(self, o):
        return (self - self._c(o)).sign() >= 0

    def __gt__(self, o):
        return (self - self._c(o)).sign() > 0

    def __float__(self):
        return float(self.a) + float(self.b) * self.d ** 0.5

    def __repr__(self):
        return f"{self.a} + {self.b}*sqrt({self.d})"


# 1/phi = (sqrt5 - 1)/2
INV_PHI = QR(Fr(-1, 2), Fr(1, 2), 5)


def poly_eval(coeffs, x):
    """coeffs: dict exponent -> integer count."""
    tot = QR(0, 0, x.d)
    for e, c in coeffs.items():
        tot = tot + c * (x ** e)
    return tot
