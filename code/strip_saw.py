"""SAW counts on periodic square strips compared with the exact constants of Theorem 1.3.
Usage: python3 -I code/strip_saw.py BINARY NMAX [NOSC] > data/strip_saw.tsv
For each word: c_n from a left port of cell 0 (start port 0, i.e. L_0(0)) for
n <= NMAX, the estimate (c_N / c_{N-L})^{1/L} with L = 12, and the root 1/r of
(x^2+2x^3+x^4)^m (2x^2+2x^4)^t = 1.
Finally, for the word MTT the counts are extended to n <= NOSC (default 42) and
the estimates (c_n / c_{n-12})^{1/12} for 28 <= n <= NOSC are printed with their
minimum and maximum, to show their oscillation around 1/r."""
import subprocess, sys


def root(m, t):
    lo, hi = 0.0001, 1.0
    f = lambda s: (s*s + 2*s**3 + s**4) ** m * (2*s*s + 2*s**4) ** t - 1
    for _ in range(200):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if f(mid) < 0 else (lo, mid)
    return 1 / lo


binary, nmax = sys.argv[1], int(sys.argv[2])
L = 12
print("word\tmatching\tN\tc_N\t(c_N/c_{N-12})^(1/12)\t(c_{N-1}/c_{N-13})^(1/12)\t1/r")
for word, matching in [('M', '0'), ('T', '0'), ('MT', '00'), ('MMT', '000'), ('MTT', '000'),
                       ('MMMT', '0000'), ('MTMMT', '00000'), ('MT', '01')]:
    out = subprocess.run([binary, word, matching, str(nmax), 'saw', '0'],
                         capture_output=True, text=True, check=True).stdout.split('\n')
    c = [int(l.split()[1]) for l in out if l.strip()]
    N = nmax
    e1 = (c[N] / c[N - L]) ** (1 / L)
    e2 = (c[N - 1] / c[N - 1 - L]) ** (1 / L)
    print(f"{word}\t{matching}\t{N}\t{c[N]}\t{e1:.5f}\t{e2:.5f}\t{root(word.count('M'), word.count('T')):.5f}")
    print("#", word, matching, "c_n:", " ".join(map(str, c)))

nosc = int(sys.argv[3]) if len(sys.argv) > 3 else 42
out = subprocess.run([binary, 'MTT', '000', str(nosc), 'saw', '0'],
                     capture_output=True, text=True, check=True).stdout.split('\n')
c = [int(l.split()[1]) for l in out if l.strip()]
est = {n: (c[n] / c[n - L]) ** (1 / L) for n in range(28, nosc + 1)}
print("# MTT 000 from L_0(0), n=28..%d, (c_n/c_{n-12})^(1/12):" % nosc,
      " ".join(f"{n}:{v:.5f}" for n, v in est.items()))
print(f"# MTT oscillation for 28<=n<={nosc}: min {min(est.values()):.5f}, max {max(est.values()):.5f}, 1/r {root(1, 2):.5f}")
print("# MTT 000 c_n up to n=%d:" % nosc, " ".join(map(str, c)))
