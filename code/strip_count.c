/* SAW and bridge enumeration on periodic square strips.
   Usage: strip_count WORD MATCHING NMAX MODE START
     WORD     e.g. MMT  (cell types, periodic)
     MATCHING e.g. 010  (lane matching after cell i: 0 = R_a -> L_a, 1 = R_a -> L_{1-a}), periodic
     NMAX     maximal walk length
     MODE     saw    : print n and number of n-step SAWs from the start vertex
              bridge : print n, end cell offset j, end port, count, for bridges
                       w.r.t. height h(L(i)) = 2i, h(R(i)) = 2i+1 (Grimmett-Li (4.1))
     START    port of cell 0 used as start: 0=L0 1=L1 2=R0 3=R1
   Vertex id = 4*cell + port, cells shifted by an offset so that walks never reach the ends. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int NC, OFF, NMAX, P, Q;
static char word[64]; static int match[64];
static int adj[20000][3];
static char *vis;
static long long *saw;          /* saw[n] */
static long long *br;           /* br[(n*(NMAX+2) + j)*4 + port] */
static int start, mode;

static int height(int v) { int c = v / 4 - OFF, p = v % 4; return 2 * c + (p >= 2); }

static void build(void) {
    for (int c = 0; c < NC; c++) {
        int t = word[((c - OFF) % P + P) % P] == 'M';
        int ord[4];
        if (t) { ord[0]=0; ord[1]=1; ord[2]=3; ord[3]=2; } else { ord[0]=0; ord[1]=2; ord[2]=1; ord[3]=3; }
        for (int k = 0; k < 4; k++) {
            int p = ord[k], v = 4 * c + p;
            adj[v][0] = 4 * c + ord[(k + 1) % 4];
            adj[v][1] = 4 * c + ord[(k + 3) % 4];
            adj[v][2] = -1;
        }
    }
    for (int c = 0; c + 1 < NC; c++) {
        int m = match[((c - OFF) % Q + Q) % Q];
        for (int a = 0; a < 2; a++) {
            int r = 4 * c + 2 + a, l = 4 * (c + 1) + (a ^ m);
            adj[r][2] = l; adj[l][2] = r;
        }
    }
}

static void dfs(int v, int n, int h0, int hmax) {
    if (mode == 0) saw[n]++;
    else {
        int h = height(v);
        if (n > 0 && h == hmax) {   /* current endpoint has maximal height so far: bridge */
            int j = v / 4 - OFF;    /* cell offset relative to start cell 0 */
            br[((long long)n * (NMAX + 2) + j) * 4 + v % 4]++;
        }
    }
    if (n == NMAX) return;
    for (int k = 0; k < 3; k++) {
        int w = adj[v][k];
        if (w < 0 || vis[w]) continue;
        if (mode == 1) { int hw = height(w); if (hw <= h0) continue; }
        vis[w] = 1;
        int hm = hmax;
        if (mode == 1) { int hw = height(w); if (hw > hm) hm = hw; }
        dfs(w, n + 1, h0, hm);
        vis[w] = 0;
    }
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage\n"); return 1; }
    strcpy(word, argv[1]); P = strlen(word);
    Q = strlen(argv[2]); for (int i = 0; i < Q; i++) match[i] = argv[2][i] - '0';
    NMAX = atoi(argv[3]); mode = strcmp(argv[4], "bridge") == 0; start = atoi(argv[5]);
    OFF = NMAX + 4; NC = 2 * OFF + 2;
    build();
    vis = calloc(4 * NC, 1);
    saw = calloc(NMAX + 2, sizeof(long long));
    br = calloc((size_t)(NMAX + 2) * (NMAX + 2) * 4, sizeof(long long));
    int v0 = 4 * OFF + start; vis[v0] = 1;
    /* For bridges, intermediate heights must be > h(start) and <= final height; we record
       a walk when its endpoint height equals the running maximum, i.e. h(pi_i) <= h(pi_n). */
    dfs(v0, 0, height(v0), height(v0));
    if (mode == 0) for (int n = 0; n <= NMAX; n++) printf("%d\t%lld\n", n, saw[n]);
    else for (int n = 1; n <= NMAX; n++) for (int j = 0; j <= NMAX; j++) for (int p = 0; p < 4; p++) {
        long long c = br[((long long)n * (NMAX + 2) + j) * 4 + p];
        if (c) printf("%d\t%d\t%d\t%lld\n", n, j, p, c);
    }
    return 0;
}
