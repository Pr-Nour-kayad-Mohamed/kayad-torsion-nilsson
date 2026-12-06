/* grid_torsion_kernel.c -- noyau C borne (NMAX = 64), sans allocation dynamique.
 * Torsion de Reidemeister tordue  ln tau(K;U) = 1/2 ln det D1 - ln det D2  sur un complexe 2-tronque, fibre plat U(1).
 * Convention coherente (d1 d0 = 0) :
 *   (d0 f)_uv = f_v - z_uv f_u ;  (d1 a)_ijk = a_jk - a_ik + z_jk a_ij ;  platitude z_ik = z_ij z_jk (i<j<k).
 * Representation reelle : z = a+ib -> bloc [[a,-b],[b,a]] ; Laplaciens hermitiens -> symetriques reels de taille
 * doublee ; chaque valeur propre complexe apparait deux fois (zero_modes/2, ln det /2).
 * Retour : 0 acyclique et torsion calculee ; 1 non acyclique (un Betti tordu != 0) ; 2 entree invalide / echec numerique.
 * ACSL : contrats de bornes et d'assigns fournis ; NON verifies par Frama-C dans l'environnement de redaction.
 * Les obligations de finitude flottante (sqrt, log, division) restent a traiter (cf. Passes 7-11). */
#include <math.h>
#include <stdio.h>

#define NMAX 64
#define DMAX (2 * NMAX)
#define MAX_SWEEPS 60
#define EIG_TOL 1.0e-9
#define OFF_TOL 1.0e-26
#define FLAT_TOL 1.0e-8

typedef struct { int u; int v; double c; double s; } Edge;
typedef struct { int i; int j; int k; int eij; int ejk; int eik; } Tri;

static double D0[DMAX][DMAX];
static double D1[DMAX][DMAX];
static double LA[DMAX][DMAX];

/*@ requires \valid(&A[0..127][0..127]);
    assigns A[0..128-1][0..128-1]; */
static void zero_mat(double A[DMAX][DMAX])
{
    int i, j;
    /*@ loop invariant 0 <= i <= 128; loop assigns i, j, A[0..128-1][0..128-1]; loop variant 128 - i; */
    for (i = 0; i < DMAX; i++) {
        /*@ loop invariant 0 <= j <= 128; loop assigns j, A[i][0..128-1]; loop variant 128 - j; */
        for (j = 0; j < DMAX; j++) A[i][j] = 0.0;
    }
}

/*@ requires \valid(&A[0..127][0..127]);
    requires 0 <= r < 64 && 0 <= c < 64;
    assigns A[2*r][2*c], A[2*r][2*c+1], A[2*r+1][2*c], A[2*r+1][2*c+1]; */
static void put_block(double A[DMAX][DMAX], int r, int c, double a, double b)
{
    A[2 * r][2 * c] = a;      A[2 * r][2 * c + 1] = -b;
    A[2 * r + 1][2 * c] = b;  A[2 * r + 1][2 * c + 1] = a;
}

/* LA[0..n-1][0..n-1] (+)= A^T A, A de taille rows x n */
/*@ requires \valid_read(&A[0..127][0..127]);
    requires 0 <= rows <= 128 && 0 <= n <= 128;
    assigns LA[0..128-1][0..128-1]; */
static void gram_cols(double A[DMAX][DMAX], int rows, int n, int add)
{
    int p, q, r;
    /*@ loop invariant 0 <= p <= n; loop assigns p, q, r, LA[0..128-1][0..128-1]; loop variant n - p; */
    for (p = 0; p < n; p++) {
        /*@ loop invariant 0 <= q <= n; loop assigns q, r, LA[p][0..128-1]; loop variant n - q; */
        for (q = 0; q < n; q++) {
            double acc = 0.0;
            /*@ loop invariant 0 <= r <= rows; loop assigns r, acc; loop variant rows - r; */
            for (r = 0; r < rows; r++) acc += A[r][p] * A[r][q];
            LA[p][q] = add ? LA[p][q] + acc : acc;
        }
    }
}

/* LA[0..n-1][0..n-1] (+)= A A^T, A de taille n x cols */
/*@ requires \valid_read(&A[0..127][0..127]);
    requires 0 <= cols <= 128 && 0 <= n <= 128;
    assigns LA[0..128-1][0..128-1]; */
static void gram_rows(double A[DMAX][DMAX], int n, int cols, int add)
{
    int p, q, c;
    /*@ loop invariant 0 <= p <= n; loop assigns p, q, c, LA[0..128-1][0..128-1]; loop variant n - p; */
    for (p = 0; p < n; p++) {
        /*@ loop invariant 0 <= q <= n; loop assigns q, c, LA[p][0..128-1]; loop variant n - q; */
        for (q = 0; q < n; q++) {
            double acc = 0.0;
            /*@ loop invariant 0 <= c <= cols; loop assigns c, acc; loop variant cols - c; */
            for (c = 0; c < cols; c++) acc += A[p][c] * A[q][c];
            LA[p][q] = add ? LA[p][q] + acc : acc;
        }
    }
}

/* Jacobi cyclique borne sur LA[0..n-1][0..n-1] symetrique : *zm = nb de valeurs propres <= EIG_TOL,
 * *sumlog = somme des ln des autres. Retour 0 ok, 2 echec (non convergence ou valeur non finie). */
/*@ requires 0 <= n <= 128; requires \valid(zm) && \valid(sumlog) && \separated(zm, sumlog);
    assigns LA[0..128-1][0..128-1], *zm, *sumlog;
    ensures \result == 0 || \result == 2; */
static int jacobi_logdet(int n, int *zm, double *sumlog)
{
    int sweep, p, q, k, converged = 0, z = 0;
    double sl = 0.0;
    /*@ loop invariant 0 <= sweep <= 60; loop assigns sweep, p, q, k, converged, LA[0..128-1][0..128-1];
        loop variant 60 - sweep; */
    for (sweep = 0; sweep < MAX_SWEEPS && !converged; sweep++) {
        double off = 0.0;
        /*@ loop invariant 0 <= p <= n; loop assigns p, q, off; loop variant n - p; */
        for (p = 0; p < n; p++) {
            /*@ loop invariant 0 <= q <= n; loop assigns q, off; loop variant n - q; */
            for (q = 0; q < n; q++) if (p != q) off += LA[p][q] * LA[p][q];
        }
        if (off <= OFF_TOL) { converged = 1; }
        else {
            /*@ loop invariant 0 <= p <= n; loop assigns p, q, k, LA[0..128-1][0..128-1]; loop variant n - p; */
            for (p = 0; p + 1 < n; p++) {
                /*@ loop invariant p + 1 <= q <= n; loop assigns q, k, LA[0..128-1][0..128-1]; loop variant n - q; */
                for (q = p + 1; q < n; q++) {
                    double apq = LA[p][q];
                    if (apq > 1.0e-300 || apq < -1.0e-300) {
                        double app = LA[p][p], aqq = LA[q][q];
                        double th = (aqq - app) / (2.0 * apq);
                        double ath = th < 0.0 ? -th : th;
                        double t = 1.0 / (ath + sqrt(th * th + 1.0));
                        double cs, sn;
                        if (th < 0.0) t = -t;
                        cs = 1.0 / sqrt(t * t + 1.0);
                        sn = t * cs;
                        LA[p][p] = app - t * apq;
                        LA[q][q] = aqq + t * apq;
                        LA[p][q] = 0.0; LA[q][p] = 0.0;
                        /*@ loop invariant 0 <= k <= n; loop assigns k, LA[0..128-1][p], LA[0..128-1][q],
                            LA[p][0..128-1], LA[q][0..128-1]; loop variant n - k; */
                        for (k = 0; k < n; k++) {
                            if (k != p && k != q) {
                                double akp = LA[k][p], akq = LA[k][q];
                                LA[k][p] = cs * akp - sn * akq; LA[p][k] = LA[k][p];
                                LA[k][q] = sn * akp + cs * akq; LA[q][k] = LA[k][q];
                            }
                        }
                    }
                }
            }
        }
    }
    if (!converged) return 2;
    /*@ loop invariant 0 <= k <= n; loop assigns k, z, sl; loop variant n - k; */
    for (k = 0; k < n; k++) {
        double w = LA[k][k];
        if (!isfinite(w) || w > 1.0e12) return 2;
        if (w <= EIG_TOL) z++;
        else {
            double lw = log(w);
            if (!isfinite(lw)) return 2;
            sl += lw;
        }
    }
    *zm = z; *sumlog = sl;
    return 0;
}

/*@ requires \valid_read(edges + (0..E-1)) && \valid_read(tris + (0..T-1));
    assigns \nothing;
    ensures \result == 1 ==> 1 <= V <= 64 && 1 <= E <= 64 && 0 <= T <= 64;
    ensures \result == 1 ==> \forall integer i; 0 <= i < E ==> 0 <= edges[i].u < edges[i].v < V;
    ensures \result == 1 ==> \forall integer i; 0 <= i < T ==>
        0 <= tris[i].eij < E && 0 <= tris[i].ejk < E && 0 <= tris[i].eik < E; */
static int validate(int V, int E, int T, const Edge *edges, const Tri *tris)
{
    int e, t;
    if (V < 1 || V > NMAX || E < 1 || E > NMAX || T < 0 || T > NMAX) return 0;
    /*@ loop invariant 0 <= e <= E;
    loop invariant \forall integer i; 0 <= i < e ==> 0 <= edges[i].u < edges[i].v < V;
    loop invariant \forall integer i; 0 <= i < e ==> -2.0 <= edges[i].c <= 2.0 && -2.0 <= edges[i].s <= 2.0;
    loop assigns e; loop variant E - e; */
    for (e = 0; e < E; e++) {
        double n2;
        if (!(edges[e].c >= -2.0 && edges[e].c <= 2.0 && edges[e].s >= -2.0 && edges[e].s <= 2.0)) return 0;
        n2 = edges[e].c * edges[e].c + edges[e].s * edges[e].s;
        if (edges[e].u < 0 || edges[e].v >= V || edges[e].u >= edges[e].v) return 0;
        if (!isfinite(n2) || n2 < 1.0 - FLAT_TOL || n2 > 1.0 + FLAT_TOL) return 0;
    }
    /*@ loop invariant 0 <= t <= T;
    loop invariant \forall integer i; 0 <= i < t ==>
        0 <= tris[i].eij < E && 0 <= tris[i].ejk < E && 0 <= tris[i].eik < E;
    loop assigns t; loop variant T - t; */
    for (t = 0; t < T; t++) {
        int a = tris[t].eij, b = tris[t].ejk, c = tris[t].eik;
        double pr, pi, er, ei;
        if (a < 0 || a >= E || b < 0 || b >= E || c < 0 || c >= E) return 0;
        if (!(tris[t].i < tris[t].j && tris[t].j < tris[t].k)) return 0;
        if (edges[a].u != tris[t].i || edges[a].v != tris[t].j) return 0;
        if (edges[b].u != tris[t].j || edges[b].v != tris[t].k) return 0;
        if (edges[c].u != tris[t].i || edges[c].v != tris[t].k) return 0;
        pr = edges[a].c * edges[b].c - edges[a].s * edges[b].s;
        pi = edges[a].c * edges[b].s + edges[a].s * edges[b].c;
        er = pr - edges[c].c; ei = pi - edges[c].s;
        if (er > FLAT_TOL || er < -FLAT_TOL || ei > FLAT_TOL || ei < -FLAT_TOL) return 0;
    }
    return 1;
}

/*@ requires \valid_read(edges + (0..E-1)) && (T == 0 || \valid_read(tris + (0..T-1)));
    requires \valid(ln_tau) && \valid(b0) && \valid(b1) && \valid(b2);
    ensures 0 <= \result <= 2;
    assigns D0[0..128-1][0..128-1], D1[0..128-1][0..128-1], LA[0..128-1][0..128-1],
            *ln_tau, *b0, *b1, *b2; */
int grid_torsion_eval(int V, int E, int T, const Edge *edges, const Tri *tris,
                      double *ln_tau, int *b0, int *b1, int *b2)
{
    int e, t, z0 = 0, z1 = 0, z2 = 0;
    double s0 = 0.0, s1 = 0.0, s2 = 0.0;
    if (!validate(V, E, T, edges, tris)) return 2;
    zero_mat(D0); zero_mat(D1);
    /*@ loop invariant 0 <= e <= E; loop assigns e, D0[0..128-1][0..128-1]; loop variant E - e; */
    for (e = 0; e < E; e++) {
        put_block(D0, e, edges[e].u, -edges[e].c, -edges[e].s);
        put_block(D0, e, edges[e].v, 1.0, 0.0);
    }
    /*@ loop invariant 0 <= t <= T; loop assigns t, D1[0..128-1][0..128-1]; loop variant T - t; */
    for (t = 0; t < T; t++) {
        put_block(D1, t, tris[t].ejk, 1.0, 0.0);
        put_block(D1, t, tris[t].eik, -1.0, 0.0);
        put_block(D1, t, tris[t].eij, edges[tris[t].ejk].c, edges[tris[t].ejk].s);
    }
    gram_cols(D0, 2 * E, 2 * V, 0);                 /* Delta_0 */
    if (jacobi_logdet(2 * V, &z0, &s0) != 0) return 2;
    gram_rows(D0, 2 * E, 2 * V, 0);                 /* D0 D0^T */
    if (T > 0) gram_cols(D1, 2 * T, 2 * E, 1);      /* + D1^T D1 : Delta_1 */
    if (jacobi_logdet(2 * E, &z1, &s1) != 0) return 2;
    if (T > 0) {
        gram_rows(D1, 2 * T, 2 * E, 0);             /* Delta_2 */
        if (jacobi_logdet(2 * T, &z2, &s2) != 0) return 2;
    }
    *b0 = z0 / 2; *b1 = z1 / 2; *b2 = z2 / 2;
    if (*b0 != 0 || *b1 != 0 || *b2 != 0) return 1;
    *ln_tau = 0.5 * (0.5 * s1) - (0.5 * s2);
    return isfinite(*ln_tau) ? 0 : 2;
}

#ifdef GRID_TORSION_MAIN
int main(void)
{
    static Edge ed[NMAX]; static Tri tr[NMAX];
    int V, E, T, i, rc, b0 = 0, b1 = 0, b2 = 0; double lt = 0.0;
    if (scanf("%d %d %d", &V, &E, &T) != 3 || E > NMAX || T > NMAX) { printf("2 0 0 0 0\n"); return 0; }
    for (i = 0; i < E; i++) if (scanf("%d %d %lf %lf", &ed[i].u, &ed[i].v, &ed[i].c, &ed[i].s) != 4) { printf("2 0 0 0 0\n"); return 0; }
    for (i = 0; i < T; i++) if (scanf("%d %d %d %d %d %d", &tr[i].i, &tr[i].j, &tr[i].k, &tr[i].eij, &tr[i].ejk, &tr[i].eik) != 6) { printf("2 0 0 0 0\n"); return 0; }
    rc = grid_torsion_eval(V, E, T, ed, tr, &lt, &b0, &b1, &b2);
    printf("%d %d %d %d %.12f\n", rc, b0, b1, b2, lt);
    return 0;
}
#endif
