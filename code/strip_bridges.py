"""Exact check of the bridge decomposition used in the proof of Theorem 1.3.

For each periodic word (and lane matching, start phase and start port) the C
enumerator strip_count.c counts bridges (Grimmett-Li (4.1), heights 2i on left
ports and 2i+1 on right ports) by length n and end cell j.  The script compares
every coefficient with the product formula
   start at a left port : j=0: B0(c0);  j>=1: F1(c0) * prod_{0<i<j} P(c_i) * E(c_j)
   start at a right port: j=0: none;    j>=1: x * prod_{0<i<j} P(c_i) * E(c_j)
with P_M = x^2+2x^3+x^4, P_T = 2x^2+2x^4, F1_M = x^2+x^3, F1_T = 2x^2,
E_M = 1+2x+2x^2+x^3, E_T = 1+2x+2x^3, B0_M = x+x^2, B0_T = 2x.
Usage: python3 -I code/strip_bridges.py BINARY NMAX > data/strip_bridges.tsv
"""
import subprocess, sys
from collections import defaultdict

P = {'M': [0, 0, 1, 2, 1], 'T': [0, 0, 2, 0, 2]}
F1 = {'M': [0, 0, 1, 1], 'T': [0, 0, 2]}
E = {'M': [1, 2, 2, 1], 'T': [1, 2, 0, 2]}
B0 = {'M': [0, 1, 1], 'T': [0, 2]}


def mul(p, q, nmax):
    r = [0] * min(len(p) + len(q) - 1, nmax + 1)
    for i, a in enumerate(p):
        if a == 0: continue
        for j, b in enumerate(q):
            if i + j > nmax: break
            r[i + j] += a * b
    return r


def predicted(word, start, nmax):
    t = lambda i: word[i % len(word)]
    pred = defaultdict(int)
    if start < 2:
        for n, c in enumerate(B0[t(0)]):
            if n <= nmax and c: pred[(n, 0)] += c
    first = F1[t(0)] if start < 2 else [0, 1]
    for j in range(1, nmax + 1):
        poly = first
        for i in range(1, j):
            poly = mul(poly, P[t(i)], nmax)
        poly = mul(poly, E[t(j)], nmax)
        for n, c in enumerate(poly):
            if c and n >= 1: pred[(n, j)] += c
    return pred


def enumerated(binary, word, matching, nmax, start):
    out = subprocess.run([binary, word, matching, str(nmax), 'bridge', str(start)],
                         capture_output=True, text=True, check=True).stdout
    got = defaultdict(int)
    for line in out.split('\n'):
        if line.strip():
            n, j, p, c = map(int, line.split())
            got[(n, j)] += c
    return got


if __name__ == "__main__":
    binary, nmax = sys.argv[1], int(sys.argv[2])
    cases = [('M', '0'), ('T', '0'), ('T', '1'), ('MT', '00'), ('MT', '01'), ('TM', '10'),
             ('MMT', '000'), ('MMT', '101'), ('MTT', '011'), ('TTM', '000'), ('MMMT', '0110'),
             ('MTMMT', '00000'), ('MTMMT', '10101')]
    print("word\tmatching\tstart_port\tnmax\tcoefficients_compared\tmismatches\ttotal_bridges")
    allok = True
    # every rotation (start phase) of every word, with the matching rotated alongside
    cases = [(w[r:] + w[:r], m[r:] + m[:r]) for w, m in cases for r in range(len(w))]
    for word, matching in cases:
        for start in range(4):
            got = enumerated(binary, word, matching, nmax, start)
            pred = predicted(word, start, nmax)
            keys = set(got) | set(pred)
            bad = [k for k in keys if got.get(k, 0) != pred.get(k, 0)]
            allok &= not bad
            print(f"{word}\t{matching}\t{start}\t{nmax}\t{len(keys)}\t{len(bad)}\t{sum(got.values())}")
    print("# all coefficients agree:", allok)
