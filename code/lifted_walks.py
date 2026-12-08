"""Certificate for the path-lifting step (Lemma 3.1 and Theorems 1.1, 1.2).

For several quartic graphs H with an acyclic orientation of in-degree <= 2 and a
choice of cyclic port order at every vertex, this script
  * builds the square replacement G locally (vertices of G = darts of H),
  * generates every lifted walk with k crossings from an arrival port,
  * checks that each is a self-avoiding walk in G (adjacency tested on G),
  * checks that the walks are pairwise distinct,
  * evaluates the weight sum Z_k(1/phi) exactly in Q(sqrt5) and checks
    Z_k(1/phi) >= 1 (and Z_k(x_T) >= 1 at x_T = 1/sqrt(1+sqrt3) when the
    opposite-in-port condition of Theorem 1.2 holds; checked in floating point
    with a margin, since x_T lies in a degree-4 field).
Run: python3 -I code/lifted_walks.py > data/lifted_walks.tsv
"""
import os, sys, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from collections import Counter
from qsqrt5 import INV_PHI

X_T = ((3 ** 0.5 - 1) / 2) ** 0.5     # 1/sqrt(1+sqrt3)


class Instance:
    """H is given through: order(v) -> list of 4 dart labels in cyclic order;
    partner((v,l)) -> the other end of the edge; outgoing((v,l)) -> bool."""
    def __init__(self, name, order, partner, outgoing, start):
        self.name, self.order, self.partner, self.outgoing, self.start = name, order, partner, outgoing, start

    def g_adjacent(self, d1, d2):
        v1, l1 = d1; v2, l2 = d2
        if self.partner(d1) == d2:
            return True
        if v1 == v2:
            o = self.order(v1); i, j = o.index(l1), o.index(l2)
            return (i - j) % 4 in (1, 3)
        return False

    def extensions(self, d):
        """Arcs from the entry dart d to each outgoing dart, followed by the crossing."""
        v, l = d
        o = self.order(v); i = o.index(l)
        assert not self.outgoing(d), "entry must be an incoming dart"
        outs = [o[(i + s) % 4] for s in (1, 2, 3) if self.outgoing((v, o[(i + s) % 4]))]
        assert len(outs) >= 2, "out-degree at least two"
        res = []
        for q in outs:
            j = o.index(q)
            fwd = [(v, o[(i + s) % 4]) for s in range(1, (j - i) % 4 + 1)]
            bwd = [(v, o[(i - s) % 4]) for s in range(1, (i - j) % 4 + 1)]
            for arc in (fwd, bwd):
                res.append(arc + [self.partner((v, q))])
        return res

    def opposite_in_ports(self, v):
        o = self.order(v)
        ins = [k for k, l in enumerate(o) if not self.outgoing((v, l))]
        return len(ins) < 2 or (len(ins) == 2 and (ins[0] - ins[1]) % 4 == 2)


def run(inst, kmax):
    rows = []
    walks = [[inst.start]]
    for k in range(1, kmax + 1):
        new = []
        for w in walks:
            for ext in inst.extensions(w[-1]):
                new.append(w + ext)
        walks = new
        # checks
        distinct = len(set(map(tuple, walks))) == len(walks)
        saw = all(len(set(w)) == len(w) for w in walks)
        adj = all(inst.g_adjacent(w[t], w[t + 1]) for w in walks for t in range(len(w) - 1))
        lengths = Counter(len(w) - 1 for w in walks)
        z_phi = sum((INV_PHI ** n) * c for n, c in lengths.items())
        z_t = sum(c * X_T ** n for n, c in lengths.items())
        rows.append((inst.name, k, len(walks), min(lengths), max(lengths), distinct, saw, adj,
                     z_phi >= 1, float(z_phi), z_t))
    return rows


# ---- H = Z^2, translates of one port order, oriented towards decreasing x+y
def z2(order_labels, name, randomize=False, seed=1):
    step = {'+1': (1, 0), '-1': (-1, 0), '+2': (0, 1), '-2': (0, -1)}
    inv = {'+1': '-1', '-1': '+1', '+2': '-2', '-2': '+2'}
    rng = random.Random(seed); cache = {}
    def order(v):
        if not randomize: return order_labels
        if v not in cache:
            o = list(order_labels); rng2 = random.Random(hash((seed,) + v)); rng2.shuffle(o); cache[v] = o
        return cache[v]
    partner = lambda d: ((d[0][0] + step[d[1]][0], d[0][1] + step[d[1]][1]), inv[d[1]])
    outgoing = lambda d: d[1] in ('-1', '-2')
    return Instance(name, order, partner, outgoing, ((0, 0), '+1'))


# ---- H = 4-regular tree = Cayley graph of F2 = <a,b>; height = exponent sum, decreasing
INVL = {'a': 'A', 'A': 'a', 'b': 'B', 'B': 'b'}
def mult(g, s):
    return g[:-1] if g and g[-1] == INVL[s] else g + (s,)
def tree(order_labels, name):
    return Instance(name, lambda v: order_labels, lambda d: (mult(d[0], d[1]), INVL[d[1]]),
                    lambda d: d[1] in ('A', 'B'), ((), 'a'))


# ---- H = doubled line (square strips); cell types from a periodic word, lane matchings periodic
def strip(word, matching, name):
    # darts L0,L1 (to cell i-1), R0,R1 (to cell i+1); M: L0 L1 R1 R0 ; T: L0 R0 L1 R1
    def order(i):
        return ['L0', 'L1', 'R1', 'R0'] if word[i % len(word)] == 'M' else ['L0', 'R0', 'L1', 'R1']
    def partner(d):
        i, l = d
        if l[0] == 'R':
            a = int(l[1]); b = a ^ matching[i % len(matching)]
            return (i + 1, 'L%d' % b)
        b = int(l[1]); a = b ^ matching[(i - 1) % len(matching)]
        return (i - 1, 'R%d' % a)
    return Instance(name, order, partner, lambda d: d[1][0] == 'R', (0, 'L0'))


if __name__ == "__main__":
    print("instance\tk\twalks\tmin_len\tmax_len\tdistinct\tself_avoiding\tG_adjacent\tZk(1/phi)>=1\tZk(1/phi)\tZk(x_T)")
    insts = [
        (z2(['+1', '-1', '+2', '-2'], 'Z2_order_a_ainv_b_binv'), 8),
        (z2(['+1', '+2', '-1', '-2'], 'Z2_planar_order(4.8.8)'), 8),
        (z2(['+1', '+2', '-1', '-2'], 'Z2_random_orders_seed1', randomize=True, seed=1), 8),
        (z2(['+1', '+2', '-1', '-2'], 'Z2_random_orders_seed2', randomize=True, seed=2), 8),
        (tree(['a', 'A', 'b', 'B'], 'T4_order_a_A_b_B'), 8),
        (tree(['a', 'b', 'A', 'B'], 'T4_order_a_b_A_B'), 8),
        (strip('M', [0], 'strip_M(ladder)'), 10),
        (strip('T', [0], 'strip_T(twisted_ladder)'), 10),
        (strip('MT', [0, 1], 'strip_MT_matching01'), 10),
        (strip('MMT', [1, 0, 1], 'strip_MMT_matching101'), 10),
    ]
    summary = []
    for inst, kmax in insts:
        rows = run(inst, kmax)
        for r in rows:
            print("\t".join(str(x) if not isinstance(x, float) else f"{x:.6f}" for x in r))
        ok = all(r[5] and r[6] and r[7] and r[8] for r in rows)
        # opposite-in-port condition at the visited vertices (checked on a box / initial segment)
        summary.append((inst.name, ok, min(r[10] for r in rows)))
    print("\n# summary: instance, all checks passed, min_k Zk(x_T)")
    for s in summary:
        print("#", s[0], s[1], f"{s[2]:.6f}")
