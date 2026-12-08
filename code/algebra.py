"""Algebraic identities and numerical constants used in the paper.

Run: python3 -I code/algebra.py > data/algebra.txt
Every identity is checked on integer polynomial coefficients; every root is
computed by bisection in 60-digit decimal arithmetic.
"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from decimal import Decimal as D, getcontext
from qsqrt5 import QR, INV_PHI
getcontext().prec = 60


def pmul(p, q):
    r = [0] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        for j, b in enumerate(q):
            r[i + j] += a * b
    return r


def padd(p, q, s=1):
    n = max(len(p), len(q)); p = p + [0] * (n - len(p)); q = q + [0] * (n - len(q))
    r = [a + s * b for a, b in zip(p, q)]
    while len(r) > 1 and r[-1] == 0: r.pop()
    return r


def peval(p, x):
    return sum(D(c) * x ** i for i, c in enumerate(p))


def root(f, lo=D("0.0001"), hi=D(1)):
    """Unique root in (lo,hi) of an increasing function f."""
    assert f(lo) < 0 < f(hi)
    for _ in range(220):
        mid = (lo + hi) / 2
        if f(mid) < 0: lo = mid
        else: hi = mid
    return (lo + hi) / 2


A = [0, 0, 1, 0, 1]           # x^2 + x^4  (adjacent exit incl. crossing)
O = [0, 0, 0, 2]              # 2 x^3      (opposite exit incl. crossing)
PM = padd(A, O)               # x^2 + 2x^3 + x^4
PT = pmul([2], A)             # 2x^2 + 2x^4
print("A - O =", padd(A, O, -1), " x^2(1-x)^2 =", pmul([0, 0, 1], pmul([1, -1], [1, -1])))
assert padd(A, O, -1) == pmul([0, 0, 1], pmul([1, -1], [1, -1]))
assert PM == pmul([0, 0, 1], pmul([1, 1], [1, 1]))
print("A + O = x^2(1+x)^2: verified")

# exact evaluation at 1/phi in Q(sqrt5)
x = INV_PHI
assert x * (1 + x) == 1
pm = x**2 + 2 * x**3 + x**4
pt = 2 * x**2 + 2 * x**4
a_ = x**2 + x**4; o_ = 2 * x**3
assert pm == 1
print("at x=1/phi exactly: x(1+x)=1, P_M=A+O=1, A =", a_, "~", float(a_), ", O =", o_, "~", float(o_))
print("P_T(1/phi) = 2A =", pt, "~", float(pt), " > 1:", pt > 1)

phi = (1 + D(5).sqrt()) / 2
print("phi =", phi)
xt = root(lambda t: peval(PT, t) - 1)
print("root of 2x^2+2x^4=1: x =", xt, " 1/x =", 1 / xt)
print("sqrt(1+sqrt3) =", (1 + D(3).sqrt()).sqrt())
# exact check in Q(sqrt3): x^2 = (sqrt3-1)/2 solves 2u+2u^2=1
from fractions import Fraction
u = QR(Fraction(-1, 2), Fraction(1, 2), 3)
assert 2 * u + 2 * u * u == 1
print("u=(sqrt3-1)/2 solves 2u+2u^2=1 exactly: verified")

print("\nperiodic strips: word, m, t, 1/r")
for w in ["M", "T", "MT", "MMT", "MTT", "TTM", "MMMT", "MTMMT", "MMMMMMMT"]:
    m, t = w.count("M"), w.count("T")
    f = lambda s: peval(PM, s) ** m * peval(PT, s) ** t - 1
    r = root(f)
    print(f"{w}\t{m}\t{t}\t{1 / r:.15f}")

print("\ncomparison constants")
print("4^(1/3)            =", D(4) ** (D(1) / 3), " (Prop 7.4(b) with mu(H)>=2)")
print("12^(1/6)           =", D(12) ** (D(1) / 6), " (GL Thm 7.2 lower bound)")
print("phi^3/2            =", phi ** 3 / 2, " (mu(H) needed in Prop 7.4(b) for phi)")
print("1+sqrt2            =", 1 + D(2).sqrt())
print("(2(1+sqrt2))^(1/3) =", (2 * (1 + D(2).sqrt())) ** (D(1) / 3))
print("(2*2.625622)^(1/3) =", (2 * D("2.625622")) ** (D(1) / 3), " (with Jensen's bound for Z^2)")
print("phi^3 =", phi ** 3, " = 2+sqrt5 =", 2 + D(5).sqrt())
# GL Thm 7.2 upper bound y2: 2x^2(1+x+x^2)=1 ; GL Thm 7.3 with d=3,g=4
y = root(lambda s: 2 * s * s * (1 + s + s * s) - 1)
print("y2 = 1/root of 2x^2(1+x+x^2)=1 :", 1 / y)
def t73(s):
    m1 = s; m2 = 2 * (s + s * s + s ** 3)
    return m1 / (1 + m1) + m2 / (1 + m2) - 1
z = root(t73)
print("GL Thm 7.3 (d=3,g=4) root gives  :", 1 / z)
# partially directed walks on Z^2: transfer matrix [[1,1,1],[1,1,0],[1,0,1]] has eigenvalue 1+sqrt2
s2 = D(2).sqrt()
v = [s2, D(1), D(1)]  # eigenvector (sqrt2, 1, 1)
M = [[1, 1, 1], [1, 1, 0], [1, 0, 1]]
Mv = [sum(M[i][j] * v[j] for j in range(3)) for i in range(3)]
print("partially directed walks: M v / v =", [Mv[i] / v[i] for i in range(3)])
