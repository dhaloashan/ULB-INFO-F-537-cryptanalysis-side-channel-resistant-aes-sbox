/*
 * Report Section 6.3: timing of the S-box in C (Table 5).
 *
 * Same algorithm as the Python package masked_sbox/, written for speed:
 *   - table lookup           : the unprotected baseline
 *   - sbox_tower()           : unmasked tower-field S-box
 *   - sbox_masked()          : masked tower-field S-box, masked product of Eq. (34)
 *   - masked table recompute : rebuild S'(x ^ m) = S(x) ^ m' for one new mask pair
 * Also re-checks correctness for every input and every input mask.
 *
 * No table lookups and no data-dependent branches inside the tower S-boxes: linear maps
 * select columns with a bit mask instead of an if.
 * Build and run:  make bench   (or: gcc -O2 -march=native -o bench masked_sbox_bench.c && ./bench)
 */
#include <stdint.h>
#include <stdio.h>
#include <time.h>
#include "tables.h"

typedef uint8_t u8;

/* ---------- field arithmetic ---------- */
/* Linear map given by n column images, constant time. */
static inline u8 lin(const u8 *cols, int n, u8 a) {
    u8 r = 0;
    for (int i = 0; i < n; i++) r ^= cols[i] & (u8)-((a >> i) & 1);
    return r;
}
/* GF(2^2): (a1 u + a0)(b1 u + b0) = (a1b1 + a1b0 + a0b1) u + (a1b1 + a0b0) */
static inline u8 mul4(u8 a, u8 b) {
    u8 a1 = a >> 1, a0 = a & 1, b1 = b >> 1, b0 = b & 1, t = a1 & b1;
    return (u8)(((t ^ (a1 & b0) ^ (a0 & b1)) << 1) | (t ^ (a0 & b0)));
}
static inline u8 sq4(u8 a) { return (u8)(((a >> 1) << 1) | ((a >> 1) ^ (a & 1))); }   /* a^2 = a^-1 */
static inline u8 cq0(u8 a) { return (u8)((((a >> 1) ^ (a & 1)) << 1) | (a >> 1)); }   /* q0 * a */
/* GF(2^4) over GF(2^2), report Eq. (7) */
static inline u8 mul16(u8 a, u8 b) {
    u8 ah = a >> 2, al = a & 3, bh = b >> 2, bl = b & 3, hh = mul4(ah, bh);
    return (u8)(((hh ^ mul4(ah, bl) ^ mul4(al, bh)) << 2) | (mul4(al, bl) ^ cq0(hh)));
}
static inline u8 sq16(u8 a) { return lin(SQ16_COLS, 4, a); }
static inline u8 cp0(u8 a)  { return lin(CP0_COLS, 4, a); }

/* ---------- unmasked tower S-box (baseline) ---------- */
static u8 sbox_tower(u8 s) {
    u8 t = lin(T_COLS, 8, s), ah = t >> 4, al = t & 15;
    u8 d = cp0(sq16(ah)) ^ sq16(al) ^ mul16(ah, al), dh = d >> 2, dl = d & 3;
    u8 e = cq0(sq4(dh)) ^ sq4(dl) ^ mul4(dh, dl), ep = sq4(e);
    u8 dp = (u8)((mul4(dh, ep) << 2) | mul4(dh ^ dl, ep));
    u8 y = (u8)((mul16(ah, dp) << 4) | mul16(ah ^ al, dp));
    return lin(L_COLS, 8, lin(TINV_COLS, 8, y)) ^ 0x63;
}

/* ---------- masked tower S-box ---------- */
/* Fast non-cryptographic generator (xorshift64). A real device needs a true RNG (Section 5.3). */
static uint64_t rng_state = 0x9E3779B97F4A7C15ULL;
static inline uint64_t rng(void) {
    rng_state ^= rng_state << 13; rng_state ^= rng_state >> 7; rng_state ^= rng_state << 17;
    return rng_state;
}
/* Masked product, Eq. (34): a*b + mc = mc + at*bt + at*mb + ma*bt + ma*mb, mc added first. */
#define MASKED_MUL(mul, at, ma, bt, mb, mc) \
    ((u8)((((((mc) ^ mul(at, bt)) ^ mul(at, mb)) ^ mul(ma, bt)) ^ mul(ma, mb))))

/* (D, M) with D = s ^ M  ->  (D', M') with D' ^ M' = S(s); D ^ M is never computed. */
static void sbox_masked(u8 D, u8 M, u8 *Dp, u8 *Mp) {
    uint64_t r = rng();                                   /* 18 fresh bits r1..r6 */
    u8 r1 = r & 15, r2 = (r >> 4) & 15, r3 = (r >> 8) & 15;
    u8 r4 = (r >> 12) & 3, r5 = (r >> 14) & 3, r6 = (r >> 16) & 3;

    u8 tD = lin(T_COLS, 8, D), tM = lin(T_COLS, 8, M);
    u8 aht = tD >> 4, alt = tD & 15, mh = tM >> 4, ml = tM & 15;
    /* norm d in GF(2^4) */
    u8 dt = (cp0(sq16(aht)) ^ sq16(alt)) ^ MASKED_MUL(mul16, aht, mh, alt, ml, r1);
    u8 md = cp0(sq16(mh)) ^ sq16(ml) ^ r1;
    /* inversion of d in GF(2^4) */
    u8 dht = dt >> 2, dlt = dt & 3, mdh = md >> 2, mdl = md & 3;
    u8 et = (cq0(sq4(dht)) ^ sq4(dlt)) ^ MASKED_MUL(mul4, dht, mdh, dlt, mdl, r4);
    u8 me = cq0(sq4(mdh)) ^ sq4(mdl) ^ r4;
    u8 ept = sq4(et), mep = sq4(me);                      /* e' = e^2 = e^-1 in GF(2^2) */
    u8 dpt = (u8)((MASKED_MUL(mul4, dht, mdh, ept, mep, r5) << 2)
                 | MASKED_MUL(mul4, (u8)(dht ^ dlt), (u8)(mdh ^ mdl), ept, mep, r6));
    u8 mdp = (u8)((r5 << 2) | r6);
    /* a' = (ah d', (ah + al) d') */
    u8 yt = (u8)((MASKED_MUL(mul16, aht, mh, dpt, mdp, r2) << 4)
                | MASKED_MUL(mul16, (u8)(aht ^ alt), (u8)(mh ^ ml), dpt, mdp, r3));
    u8 my = (u8)((r2 << 4) | r3);
    *Dp = lin(L_COLS, 8, lin(TINV_COLS, 8, yt)) ^ 0x63;   /* constant on the data lane only */
    *Mp = lin(L_COLS, 8, lin(TINV_COLS, 8, my));
}

/* ---------- benchmark ---------- */
static double now(void) {
    struct timespec t;
    clock_gettime(CLOCK_MONOTONIC, &t);
    return t.tv_sec + t.tv_nsec * 1e-9;
}

int main(void) {
    int bad = 0;
    for (int s = 0; s < 256; s++) {
        if (sbox_tower((u8)s) != SBOX_REF[s]) bad++;
        for (int M = 0; M < 256; M++)
            for (int k = 0; k < 16; k++) {
                u8 a, b;
                sbox_masked((u8)(s ^ M), (u8)M, &a, &b);
                if ((a ^ b) != SBOX_REF[s]) bad++;
            }
    }
    printf("[6.3] C correctness check (256 x 256 x 16 masked + 256 unmasked): failures = %d\n", bad);

    const long N = 20000000, R = 200000;
    volatile u8 sink = 0;   /* keeps the compiler from removing the loops */
    u8 acc;
    double best[4] = {1e9, 1e9, 1e9, 1e9};
    for (int rep = 0; rep < 5; rep++) {
        double t0, t[4];
        t0 = now(); acc = 0;
        for (long i = 0; i < N; i++) acc ^= SBOX_REF[(u8)(i ^ acc)];
        sink ^= acc; t[0] = (now() - t0) / N * 1e9;

        t0 = now(); acc = 0;
        for (long i = 0; i < N; i++) acc ^= sbox_tower((u8)(i ^ acc));
        sink ^= acc; t[1] = (now() - t0) / N * 1e9;

        t0 = now(); acc = 0;
        for (long i = 0; i < N; i++) {
            u8 M = (u8)rng(), x, y;
            sbox_masked((u8)(i ^ acc ^ M), M, &x, &y);
            acc ^= x ^ y;
        }
        sink ^= acc; t[2] = (now() - t0) / N * 1e9;

        u8 tab[256];
        t0 = now();
        for (long i = 0; i < R; i++) {
            u8 m = (u8)rng(), mo = (u8)(rng() >> 8);
            for (int x = 0; x < 256; x++) tab[x ^ m] = SBOX_REF[x] ^ mo;
            acc ^= tab[i & 255];
        }
        sink ^= acc; t[3] = (now() - t0) / R * 1e9;

        for (int j = 0; j < 4; j++) if (t[j] < best[j]) best[j] = t[j];
    }
    printf("[6.3] Table 5, ns per S-box (best of 5 runs of %ld calls):\n", N);
    printf("      table lookup        %7.2f\n", best[0]);
    printf("      unmasked tower      %7.2f   (%.0fx table)\n", best[1], best[1] / best[0]);
    printf("      masked tower        %7.2f   (%.0fx table, %.1fx unmasked tower)\n", best[2], best[2] / best[0], best[2] / best[1]);
    printf("      masked table rebuild %6.1f   (one recomputation of 256 entries)\n", best[3]);
    return 0;
}
