// Independent check of Erdos #420 band statistics.
// F(n) = tau((n+k)!)/tau(n!), k=floor(ln n).
// F = prod over primes p | (n+1)...(n+k) of (e_p + d_p + 1)/(e_p + 1),
// e_p = v_p(n!) (Legendre), d_p = sum_j v_p(n+j).
// usage: f420 NMAX [threads] [dump]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <pthread.h>
#include <gmp.h>

static uint32_t *spf;
static uint64_t NMAX;
static uint64_t bstart[40]; // bstart[k] = ceil(e^k)
static int KMAX;

static int kof(uint64_t n) { int k = 1; while (n >= bstart[k + 1]) k++; return k; }

static inline uint64_t legendre(uint64_t n, uint64_t p) {
    uint64_t e = 0; while (n) { n /= p; e += n; } return e;
}

typedef struct { uint32_t p; uint32_t d; } pd_t;

static int collect(uint64_t n, int k, pd_t *a) {
    int c = 0;
    for (int j = 1; j <= k; j++) {
        uint32_t m = (uint32_t)(n + j);
        while (m > 1) {
            uint32_t p = spf[m]; uint32_t d = 0;
            do { m /= p; d++; } while (m % p == 0);
            int i; for (i = 0; i < c; i++) if (a[i].p == p) { a[i].d += d; break; }
            if (i == c) { a[c].p = p; a[c].d = d; c++; }
        }
    }
    return c;
}

static double Fdouble(uint64_t n, int k) {
    pd_t a[256]; int c = collect(n, k, a); double f = 1.0;
    for (int i = 0; i < c; i++) { uint64_t e = legendre(n, a[i].p); f *= (double)(e + a[i].d + 1) / (double)(e + 1); }
    return f;
}

static void Fexact(uint64_t n, mpq_t out) {
    int k = kof(n); pd_t a[256]; int c = collect(n, k, a);
    mpz_t num, den; mpz_init_set_ui(num, 1); mpz_init_set_ui(den, 1);
    for (int i = 0; i < c; i++) { uint64_t e = legendre(n, a[i].p); mpz_mul_ui(num, num, e + a[i].d + 1); mpz_mul_ui(den, den, e + 1); }
    mpq_set_num(out, num); mpq_set_den(out, den); mpq_canonicalize(out);
    mpz_clear(num); mpz_clear(den);
}

// compare exact F(n1) vs F(n2): -1,0,1
static int cmpexact(uint64_t n1, uint64_t n2) {
    mpq_t a, b; mpq_init(a); mpq_init(b); Fexact(n1, a); Fexact(n2, b);
    int r = mpq_cmp(a, b); mpq_clear(a); mpq_clear(b); return (r > 0) - (r < 0);
}
// compare exact F(n) vs num/den
static int cmpconst(uint64_t n, long num, long den) {
    mpq_t a, b; mpq_init(a); mpq_init(b); Fexact(n, a); mpq_set_si(b, num, den); mpq_canonicalize(b);
    int r = mpq_cmp(a, b); mpq_clear(a); mpq_clear(b); return (r > 0) - (r < 0);
}

typedef struct { uint64_t cnt, ge2, lt15, nexact; double mn, mx; uint64_t mnn, mxn; } st_t;
#define EPS 1e-9
static void upd(st_t *s, uint64_t n, double f) {
    s->cnt++;
    int ge2, lt15;
    if (fabs(f - 2.0) < EPS) { s->nexact++; ge2 = cmpconst(n, 2, 1) >= 0; } else ge2 = f >= 2.0;
    if (fabs(f - 1.5) < EPS) { s->nexact++; lt15 = cmpconst(n, 3, 2) < 0; } else lt15 = f < 1.5;
    s->ge2 += ge2; s->lt15 += lt15;
    if (s->mnn == 0) { s->mn = s->mx = f; s->mnn = s->mxn = n; return; }
    // n increasing within a stats object: update only on strict improvement
    if (f < s->mn - EPS) { s->mn = f; s->mnn = n; }
    else if (fabs(f - s->mn) <= EPS) { s->nexact++; if (cmpexact(n, s->mnn) < 0) { s->mn = f; s->mnn = n; } }
    if (f > s->mx + EPS) { s->mx = f; s->mxn = n; }
    else if (fabs(f - s->mx) <= EPS) { s->nexact++; if (cmpexact(n, s->mxn) > 0) { s->mx = f; s->mxn = n; } }
}
static void merge(st_t *d, const st_t *s) {
    if (s->cnt == 0) return;
    if (d->cnt == 0) { *d = *s; return; }
    d->cnt += s->cnt; d->ge2 += s->ge2; d->lt15 += s->lt15; d->nexact += s->nexact;
    int c;
    c = (fabs(s->mn - d->mn) <= EPS) ? cmpexact(s->mnn, d->mnn) : (s->mn < d->mn ? -1 : 1);
    if (c < 0 || (c == 0 && s->mnn < d->mnn)) { d->mn = s->mn; d->mnn = s->mnn; }
    c = (fabs(s->mx - d->mx) <= EPS) ? cmpexact(s->mxn, d->mxn) : (s->mx < d->mx ? -1 : 1);
    if (c > 0 || (c == 0 && s->mxn < d->mxn)) { d->mx = s->mx; d->mxn = s->mxn; }
}

#define CHUNK 1000000ULL
static volatile uint64_t next_chunk = 0;
static pthread_mutex_t mu = PTHREAD_MUTEX_INITIALIZER;
static st_t gstats[40];

static void *worker(void *arg) {
    (void)arg;
    st_t *loc = calloc(40, sizeof(st_t));
    for (;;) {
        uint64_t c = __sync_fetch_and_add(&next_chunk, 1);
        uint64_t lo = 3 + c * CHUNK; if (lo > NMAX) break;
        uint64_t hi = lo + CHUNK - 1; if (hi > NMAX) hi = NMAX;
        int k = kof(lo);
        for (uint64_t n = lo; n <= hi; n++) {
            if (n >= bstart[k + 1]) k++;
            upd(&loc[k], n, Fdouble(n, k));
        }
    }
    pthread_mutex_lock(&mu);
    for (int k = 1; k < 40; k++) merge(&gstats[k], &loc[k]);
    pthread_mutex_unlock(&mu);
    free(loc); return NULL;
}

int main(int argc, char **argv) {
    NMAX = strtoull(argv[1], 0, 10);
    int T = argc > 2 ? atoi(argv[2]) : 2;
    int dump = argc > 3;
    // band starts: ceil(e^k); verified separately against high-precision values
    for (int k = 0; k < 40; k++) { long double x = expl((long double)k); uint64_t c = (uint64_t)ceill(x); bstart[k] = c; }
    uint64_t L = NMAX + 40;
    spf = calloc(L + 1, sizeof(uint32_t));
    for (uint64_t i = 2; i * i <= L; i++) if (!spf[i]) for (uint64_t m = i * i; m <= L; m += i) if (!spf[m]) spf[m] = (uint32_t)i;
    for (uint64_t i = 2; i <= L; i++) if (!spf[i]) spf[i] = (uint32_t)i;
    fprintf(stderr, "sieve done\n");
    if (dump) {
        mpq_t q; mpq_init(q);
        for (uint64_t n = 3; n <= NMAX; n++) {
            int k = kof(n); double f = Fdouble(n, k); Fexact(n, q);
            printf("%llu %d %.12f ", (unsigned long long)n, k, f); mpq_out_str(stdout, 10, q); printf("\n");
        }
        return 0;
    }
    pthread_t th[8];
    for (int t = 0; t < T; t++) pthread_create(&th[t], 0, worker, 0);
    for (int t = 0; t < T; t++) pthread_join(th[t], 0);
    for (int k = 1; k < 40; k++) {
        st_t *s = &gstats[k]; if (!s->cnt) continue;
        printf("%d %llu %llu %llu %.9f %llu %.9f %llu  [start %llu exactchecks %llu]\n", k,
               (unsigned long long)s->cnt, (unsigned long long)s->ge2, (unsigned long long)s->lt15,
               s->mn, (unsigned long long)s->mnn, s->mx, (unsigned long long)s->mxn,
               (unsigned long long)bstart[k], (unsigned long long)s->nexact);
    }
    return 0;
}
