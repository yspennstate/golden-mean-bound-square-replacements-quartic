"""The square replacement G of Z^2 with port order (+e1, -e1, +e2, -e2) (Remark 4.3).
Checks on a box that the maps x -> g x + t (g in V4 = {I, -I, S, -S}, S the coordinate swap)
are automorphisms of G, that their action on vertices is free (so the group Z^2 x| V4 acts
regularly and G is a Cayley graph of it), and counts SAWs from a vertex for small n.
Run: python3 -I code/z2_example.py > data/z2_example.txt"""
import itertools

ORDER = ['+1', '-1', '+2', '-2']
STEP = {'+1': (1, 0), '-1': (-1, 0), '+2': (0, 1), '-2': (0, -1)}
INV = {'+1': '-1', '-1': '+1', '+2': '-2', '-2': '+2'}


def nbrs(d):
    v, l = d
    i = ORDER.index(l)
    s = STEP[l]
    return [(v, ORDER[(i + 1) % 4]), (v, ORDER[(i - 1) % 4]), ((v[0] + s[0], v[1] + s[1]), INV[l])]


def edges(R):
    E = set()
    for x in range(-R, R + 1):
        for y in range(-R, R + 1):
            for l in ORDER:
                d = ((x, y), l)
                for e in nbrs(d):
                    E.add(frozenset((d, e)))
    return E


G4 = {'I': lambda v: v, '-I': lambda v: (-v[0], -v[1]), 'S': lambda v: (v[1], v[0]), '-S': lambda v: (-v[1], -v[0])}


def act_label(gname, l):
    vec = STEP[l]; w = G4[gname](vec)
    return [k for k, s in STEP.items() if s == w][0]


def act(gname, t, d):
    v, l = d
    w = G4[gname](v)
    return ((w[0] + t[0], w[1] + t[1]), act_label(gname, l))


if __name__ == "__main__":
    R = 6
    E = edges(R + 3)
    inner = [e for e in edges(R)]
    ok = True
    for gname in G4:
        for t in [(0, 0), (1, 0), (0, 1), (2, -1)]:
            for e in inner:
                a, b = tuple(e)
                if frozenset((act(gname, t, a), act(gname, t, b))) not in E:
                    ok = False
    print("V4 x translations preserve the edge set on the box:", ok)
    # free action: g x + t fixes a dart only if g = I and t = 0
    free = True
    for gname in G4:
        for t in itertools.product(range(-2, 3), repeat=2):
            if (gname, t) == ('I', (0, 0)):
                continue
            for x in range(-3, 4):
                for y in range(-3, 4):
                    for l in ORDER:
                        if act(gname, t, ((x, y), l)) == ((x, y), l):
                            free = False
    print("action is free (checked on a box):", free)
    # the stabiliser of the square at the origin is transitive on its four ports
    orbit = {act(g, (0, 0), ((0, 0), '+1'))[1] for g in G4}
    print("orbit of port +1 under V4:", sorted(orbit))
    # SAW counts
    N = 20
    cnt = [0] * (N + 1)
    start = ((0, 0), '+1')
    seen = {start}
    def dfs(d, n):
        cnt[n] += 1
        if n == N: return
        for e in nbrs(d):
            if e not in seen:
                seen.add(e); dfs(e, n + 1); seen.remove(e)
    dfs(start, 0)
    print("SAW counts c_n, n=0..%d:" % N, cnt)
    print("ratio estimates (c_n/c_{n-4})^(1/4):", [round((cnt[n] / cnt[n - 4]) ** 0.25, 4) for n in range(N - 4, N + 1)])
