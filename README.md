# The golden-mean bound for square replacements of 2-degenerate quartic graphs

Zenodo: [doi:10.5281/zenodo.24985020](https://doi.org/10.5281/zenodo.24985020) (all versions).

Yitzchak Shmalo

Replace every vertex of a loopless 4-regular multigraph H by a square, attaching the four edges at the vertex to the four corners in an arbitrary cyclic order; the result is a cubic graph G. If every nonempty finite subgraph of H has a vertex of degree at most two, we show that the number of n-step self-avoiding walks from any vertex of G grows at least like phi^n along a subsequence, where phi = (1 + √5)/2, so the connective constant of G is at least phi whenever G is quasi-transitive, with equality for the ladder. The proof orients H acyclically with out-degree at least two and lifts directed paths of H to self-avoiding walks of G, summing over the at least two exits at each square. If the two incoming edges at every vertex of in-degree two meet the square at opposite corners, the bound improves to √(1 + √3). For periodic strips of squares, where H is the doubled line, we determine the connective constant exactly. Whether some transitive G is reached only by the present criterion, and not by the results of Grimmett and Li or of Georgakopoulos and Wendland, remains open.

`main.tex` and [`main.pdf`](main.pdf) are the paper. The scripts in `code/` (`algebra.py`, `check_strips.py`, `lifted_walks.py`, `qsqrt5.py`, `strip_bridges.py`, `strip_count.c`, `strip_saw.py`, `z2_example.py`) produce the files in `data/`; each remark in the paper that quotes a number names the script behind it.
