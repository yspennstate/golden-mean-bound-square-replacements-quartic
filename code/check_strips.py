"""Compare a DFS with both horizontal directions allowed to cell products."""
from collections import Counter


def neighbors(vertex, period):
    cell, port = vertex
    # Labels 0,1 lead left, 2,3 lead right. Twist every other crossing.
    order = (0, 1, 3, 2) if period[cell % len(period)] == "M" else (0, 2, 1, 3)
    j = order.index(port)
    yield cell, order[(j - 1) % 4]
    yield cell, order[(j + 1) % 4]
    if port >= 2:
        yield cell + 1, (port - 2) ^ (cell % 2)
    else:
        yield cell - 1, 2 + (port ^ ((cell - 1) % 2))


def direct(period, cells, port):
    seen = {(0, port)}
    counts = Counter()

    def extend(vertex):
        if vertex[0] == cells:
            counts[len(seen) - 1] += 1
            return
        for nxt in neighbors(vertex, period):
            if nxt[0] >= 0 and nxt not in seen:
                seen.add(nxt)
                extend(nxt)
                seen.remove(nxt)

    extend((0, port))
    return counts


def product(period, cells):
    counts = Counter({0: 1})
    for cell in range(cells):
        lengths = (2, 3, 3, 4) if period[cell % len(period)] == "M" else (2, 2, 4, 4)
        new_counts = Counter()
        for n, count in counts.items():
            for length in lengths:
                new_counts[n + length] += count
        counts = new_counts
    return counts


if __name__ == "__main__":
    print("period", "cells", "walks_per_left_port", "sum_of_squared_counts", sep="\t")
    for period in ["M", "T", "MT", "TTM", "MMTM"]:
        for cells in [4, 7]:
            predicted = product(period, cells)
            for port in (0, 1):
                assert direct(period, cells, port) == predicted
            print(period, cells, sum(predicted.values()),
                  sum(c * c for c in predicted.values()), sep="\t")
