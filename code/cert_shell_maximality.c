/* cert_shell_maximality.c: rigorous enclosures of the critical charge Z_crit of the 1s_{1/2}
 * (kappa = -1) Dirac level at E = -m c^2 for a thin shell, a uniform ball and a truncated
 * Fermi charge, and of the constants that show the moment exponent in Theorem S is needed.
 *
 * No floating point is used anywhere: every real number is an interval [lo, hi] of 512-bit
 * two's complement fixed-point numbers with 256 fraction bits, rounded outward in every
 * operation. No <math.h>, no libm. Every truncated series carries an explicit remainder.
 * Overflow or an undecided sign aborts.
 *
 * The arithmetic core, the exterior function K_{2 i nu} and the shell and ball interiors are
 * taken unchanged from the released certificate cert_wp18_dirac.c (doi 10.5281/zenodo.25571369).
 * New here: the Fermi interior (validated Taylor shooting) and sections [2] (Fermi rows) to [6].
 *
 * Meaning of a certified bracket (hbar = m = c = 1, a = Z alpha): the angle of the regular
 * solution is above that of the decaying exterior solution at a_lo and below it at a_hi, on
 * the branch without nodes, so a_lo < a_c < a_hi by the separatrix lemma of the paper.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

#define NL 16                 /* limbs */
#define FL 8                  /* fraction limbs: 256 bits */
typedef struct { uint32_t d[NL]; } fx;      /* two's complement, little endian */
typedef struct { fx lo, hi; } iv;
typedef struct { iv re, im; } cv;

static void die(const char *m) { printf("ABORT: %s\n", m); fflush(stdout); exit(2); }

/* ---------- fixed-point layer ---------- */
static const fx FX0;
static int neg(const fx *a) { return (int)(a->d[NL-1] >> 31); }
static int iszero(const fx *a) { for (int i = 0; i < NL; i++) if (a->d[i]) return 0; return 1; }
static fx fneg(fx a) {
    uint64_t c = 1;
    for (int i = 0; i < NL; i++) { c += (uint32_t)~a.d[i]; a.d[i] = (uint32_t)c; c >>= 32; }
    return a;
}
static void guard(const fx *a) {            /* keep |a| < 2^254 */
    uint32_t t = a->d[NL-1] >> 30;
    if (t == 1 || t == 2) die("overflow");
}
static fx fadd(fx a, fx b) {
    uint64_t c = 0;
    for (int i = 0; i < NL; i++) { c += (uint64_t)a.d[i] + b.d[i]; a.d[i] = (uint32_t)c; c >>= 32; }
    guard(&a); return a;
}
static fx fsub(fx a, fx b) { return fadd(a, fneg(b)); }
static int fcmp(fx a, fx b) { fx c = fsub(a, b); return neg(&c) ? -1 : !iszero(&c); }
static fx fint(int64_t n) {
    fx a = FX0; uint64_t m = n < 0 ? (uint64_t)(-n) : (uint64_t)n;
    a.d[FL] = (uint32_t)m; a.d[FL+1] = (uint32_t)(m >> 32);
    return n < 0 ? fneg(a) : a;
}
static fx ulp(void) { fx a = FX0; a.d[0] = 1; return a; }
static fx fpow2(int e) {                    /* 2^e, -256 <= e < 200 */
    fx a = FX0; int k = 32*FL + e; if (k < 0 || e > 200) die("fpow2");
    a.d[k/32] = 1u << (k%32); return a;
}
/* apply sign and directed rounding to a truncated magnitude */
static fx finish(fx q, int s, int inexact, int up) {
    if (neg(&q)) die("overflow");
    if (s) q = fneg(q);
    if (inexact && up && !s) q = fadd(q, ulp());
    if (inexact && !up && s) q = fsub(q, ulp());
    guard(&q); return q;
}
static fx fmul(fx a, fx b, int up) {
    int s = neg(&a) ^ neg(&b); if (neg(&a)) a = fneg(a); if (neg(&b)) b = fneg(b);
    uint32_t p[2*NL]; memset(p, 0, sizeof p);
    for (int i = 0; i < NL; i++) if (a.d[i]) {
        uint64_t c = 0;
        for (int j = 0; j < NL; j++) {
            c += (uint64_t)a.d[i]*b.d[j] + p[i+j]; p[i+j] = (uint32_t)c; c >>= 32;
        }
        p[i+NL] = (uint32_t)c;
    }
    int inex = 0; fx q;
    for (int i = 0; i < FL; i++) if (p[i]) inex = 1;
    for (int i = 0; i < NL; i++) q.d[i] = p[i+FL];
    for (int i = NL+FL; i < 2*NL; i++) if (p[i]) die("overflow in mul");
    return finish(q, s, inex, up);
}
/* floor(|a| 2^256 / |b|): short division when |b| is an integer below 2^32, else bit by bit */
static fx fdiv(fx a, fx b, int up) {
    if (iszero(&b)) die("division by zero");
    int s = neg(&a) ^ neg(&b); if (neg(&a)) a = fneg(a); if (neg(&b)) b = fneg(b);
    fx q = FX0; int single = 1;
    for (int i = 0; i < NL; i++) if (i != FL && b.d[i]) single = 0;
    if (single) {
        uint64_t rem = 0;
        for (int i = NL-1; i >= 0; i--) {
            rem = (rem << 32) | a.d[i]; q.d[i] = (uint32_t)(rem / b.d[FL]); rem %= b.d[FL];
        }
        return finish(q, s, rem != 0, up);
    }
    uint32_t r[NL+1]; memset(r, 0, sizeof r);
    for (int k = 32*(NL+FL)-1; k >= 0; k--) {
        uint32_t bit = k >= 32*FL ? (a.d[(k-32*FL)/32] >> (k%32)) & 1u : 0u;
        for (int i = NL; i > 0; i--) r[i] = (r[i] << 1) | (r[i-1] >> 31);
        r[0] = (r[0] << 1) | bit;
        int ge = 1;
        if (!r[NL]) for (int i = NL-1; i >= 0; i--) if (r[i] != b.d[i]) { ge = r[i] > b.d[i]; break; }
        if (ge) {
            int64_t c = 0;
            for (int i = 0; i <= NL; i++) {
                c += (int64_t)r[i] - (i < NL ? (int64_t)b.d[i] : 0);
                r[i] = (uint32_t)c; c >>= 32;
            }
            if (k >= 32*NL) die("overflow in div");
            q.d[k/32] |= 1u << (k%32);
        }
    }
    int inex = 0; for (int i = 0; i <= NL; i++) if (r[i]) inex = 1;
    return finish(q, s, inex, up);
}
static fx fhalf(fx a) {                     /* floor(a/2) */
    uint32_t top = a.d[NL-1] & 0x80000000u;
    for (int i = 0; i < NL-1; i++) a.d[i] = (a.d[i] >> 1) | (a.d[i+1] << 31);
    a.d[NL-1] = (a.d[NL-1] >> 1) | top; return a;
}
static fx fsqrt_lo(fx v) {                  /* largest s with ceil(s*s) <= v, v < 2^120 */
    if (neg(&v)) die("sqrt of negative");
    if (fcmp(v, fpow2(120)) >= 0) die("sqrt range");
    fx s = FX0;
    for (int k = 32*FL + 60; k >= 0; k--) {
        fx t = s; t.d[k/32] |= 1u << (k%32);
        if (fcmp(fmul(t, t, 1), v) <= 0) s = t;
    }
    return s;
}
static fx fsqrt_hi(fx v) {
    fx s = fsqrt_lo(v);
    while (fcmp(fmul(s, s, 0), v) < 0) s = fadd(s, ulp());
    return s;
}

/* ---------- interval layer ---------- */
static fx fmin2(fx a, fx b) { return fcmp(a, b) < 0 ? a : b; }
static fx fmax2(fx a, fx b) { return fcmp(a, b) > 0 ? a : b; }
static iv pt(fx a) { iv r; r.lo = r.hi = a; return r; }
static iv I(int64_t n) { return pt(fint(n)); }
static iv add(iv a, iv b) { a.lo = fadd(a.lo, b.lo); a.hi = fadd(a.hi, b.hi); return a; }
static iv nega(iv a) { iv r; r.lo = fneg(a.hi); r.hi = fneg(a.lo); return r; }
static iv sub(iv a, iv b) { return add(a, nega(b)); }
static iv mul(iv a, iv b) {
    iv r;
    r.lo = fmin2(fmin2(fmul(a.lo,b.lo,0), fmul(a.lo,b.hi,0)), fmin2(fmul(a.hi,b.lo,0), fmul(a.hi,b.hi,0)));
    r.hi = fmax2(fmax2(fmul(a.lo,b.lo,1), fmul(a.lo,b.hi,1)), fmax2(fmul(a.hi,b.lo,1), fmul(a.hi,b.hi,1)));
    return r;
}
static int pos(iv a) { return !neg(&a.lo) && !iszero(&a.lo); }
static int isneg(iv a) { return neg(&a.hi); }
static int lt(iv a, iv b) { return fcmp(a.hi, b.lo) < 0; }
static iv dv(iv a, iv b) {
    if (!pos(b)) { if (!isneg(b)) die("interval division by 0"); a = nega(a); b = nega(b); }
    iv r;
    r.lo = fdiv(a.lo, neg(&a.lo) ? b.lo : b.hi, 0);
    r.hi = fdiv(a.hi, neg(&a.hi) ? b.hi : b.lo, 1);
    return r;
}
static iv di(iv a, int64_t n) { return dv(a, I(n)); }
static iv mi(iv a, int64_t n) { return mul(a, I(n)); }
static iv rat(int64_t p, int64_t q) { return di(I(p), q); }
static iv sqr(iv a) {
    if (neg(&a.lo) && !neg(&a.hi)) {
        iv r; fx m = fmax2(fneg(a.lo), a.hi); r.lo = FX0; r.hi = fmul(m, m, 1); return r;
    }
    if (neg(&a.hi)) a = nega(a);
    iv r; r.lo = fmul(a.lo, a.lo, 0); r.hi = fmul(a.hi, a.hi, 1); return r;
}
static iv sq(iv a) { iv r; r.lo = fsqrt_lo(a.lo); r.hi = fsqrt_hi(a.hi); return r; }
static fx mag(iv a) { return fmax2(neg(&a.lo) ? fneg(a.lo) : a.lo, neg(&a.hi) ? fneg(a.hi) : a.hi); }
static iv widen(iv a, fx e) { a.lo = fsub(a.lo, e); a.hi = fadd(a.hi, e); return a; }
static iv hull(iv a, iv b) { iv r; r.lo = fmin2(a.lo, b.lo); r.hi = fmax2(a.hi, b.hi); return r; }

/* ---------- elementary functions ---------- */
/* atan at a point: 5 halvings q -> q/(1+sqrt(1+q^2)), then the alternating series;
 * |q| <= tan(pi/64) < 1/20 and the remainder is at most the first omitted term. */
static iv atan_pt(fx x) {
    iv q = pt(x);
    for (int k = 0; k < 5; k++) q = dv(q, add(I(1), sq(add(I(1), sqr(q)))));
    if (fcmp(mag(q), rat(1, 20).lo) > 0) die("atan range");
    iv q2 = sqr(q), p = q, s = q;
    int n = 1;
    for (; n < 36; n++) { p = nega(mul(p, q2)); s = add(s, di(p, 2*n+1)); }
    p = mul(p, q2);
    return mi(widen(s, mag(p)), 32);
}
static iv at(iv x) { return hull(atan_pt(x.lo), atan_pt(x.hi)); }   /* monotone */
static iv PI_, LN2;
/* 2 atanh(z), |z| <= 1/3; tail <= 2 |z|^{2n+1}/((2n+1)(1-z^2)) <= |z|^{2n+1} for n >= 2 */
static iv atanh2(iv z) {
    if (fcmp(mag(z), rat(1, 3).hi) > 0) die("atanh range");
    iv z2 = sqr(z), p = z, s = z; int n = 1;
    for (; n < 90; n++) { p = mul(p, z2); s = add(s, di(p, 2*n+1)); }
    p = mul(p, z2);
    return widen(mi(s, 2), mag(p));
}
static iv ln_pt(fx v) {
    if (neg(&v) || iszero(&v)) die("log of nonpositive");
    int k = 0; iv m = pt(v);
    while (fcmp(m.lo, rat(3, 2).lo) > 0) { m = mul(m, pt(fpow2(-1))); k++; }
    while (fcmp(m.hi, rat(3, 4).lo) < 0) { m = add(m, m); k--; }
    return add(atanh2(dv(sub(m, I(1)), add(m, I(1)))), mi(LN2, k));
}
static iv ln(iv x) { return hull(ln_pt(x.lo), ln_pt(x.hi)); }       /* monotone */
/* sin, cos: Taylor at the midpoint c with |c| <= 16, then |f(x)-f(c)| <= |x-c| */
static void sincos(iv x, iv *s, iv *c) {
    fx m = fhalf(fadd(x.lo, x.hi));
    fx rad = fmax2(fsub(x.hi, m), fsub(m, x.lo));
    if (fcmp(mag(pt(m)), fint(16)) > 0) die("sincos range");
    iv X = pt(m), p = I(1), S = I(0), C = I(1);
    int n = 1;
    for (; n < 140; n++) {                  /* p = x^n/n! */
        p = di(mul(p, X), n);
        switch (n & 3) { case 1: S = add(S,p); break; case 2: C = sub(C,p); break;
                         case 3: S = sub(S,p); break; default: C = add(C,p); }
    }
    p = di(mul(p, X), n);                   /* Lagrange: next terms n = 140, 141 */
    fx e = fadd(fadd(mag(p), ulp()), rad);  /* |x|/141 < 1, so |p_140| bounds both */
    *s = widen(S, e); *c = widen(C, e);
}
/* exp at |x| <= 16: Taylor of x/2^10, remainder <= 2 * first omitted term, squarings */
static iv ex(iv x) {
    if (fcmp(mag(x), fint(16)) > 0) die("exp range");
    iv y = mul(x, pt(fpow2(-10))), p = I(1), s = I(1); int n = 1;
    for (; n < 45; n++) { p = di(mul(p, y), n); s = add(s, p); }
    p = di(mul(p, y), n); fx e = mag(p); s = widen(s, fadd(e, e));
    for (int k = 0; k < 10; k++) s = sqr(s);
    return s;
}

/* ---------- arg Gamma(i m), 0 < m <= 4 ---------- */
#define SH 40                 /* recurrence shift */
#define KB 24                 /* Stirling terms */
static iv BC[KB+2];           /* B_{2k}/(2k(2k-1)) */
static void bernoulli(void) {
    /* tangent numbers T_k (exact integers), B_{2k} = (-1)^{k-1} 2k T_k/(4^k (4^k - 1)) */
    iv T[KB+3]; int n = KB + 1;
    T[1] = I(1);
    for (int k = 2; k <= n; k++) T[k] = mi(T[k-1], k-1);
    for (int k = 2; k <= n; k++)
        for (int j = k; j <= n; j++) T[j] = add(mi(T[j-1], j-k), mi(T[j], j-k+2));
    for (int k = 1; k <= n; k++) {
        iv p = pt(fpow2(2*k)), b = dv(dv(mi(T[k], 2*k), p), sub(p, I(1)));
        if (!(k & 1)) b = nega(b);
        BC[k] = di(b, (int64_t)2*k*(2*k-1));
    }
}
static iv arg_gamma(iv m) {
    if (!pos(m) || fcmp(m.hi, fint(4)) > 0) die("arg_gamma range");
    /* Im log Gamma(z), z = SH + i m */
    iv n2 = add(I(SH*SH), sqr(m)), th = at(di(m, SH));
    iv r = sub(add(mul(rat(2*SH-1, 2), th), mul(m, di(ln(n2), 2))), m);
    cv w; w.re = dv(I(SH), n2); w.im = nega(dv(m, n2));      /* 1/z */
    cv w2; w2.re = sub(sqr(w.re), sqr(w.im)); w2.im = mi(mul(w.re, w.im), 2);
    cv p = w;
    for (int k = 1; k <= KB; k++) {
        r = add(r, mul(BC[k], p.im));
        cv q; q.re = sub(mul(p.re,w2.re), mul(p.im,w2.im)); q.im = add(mul(p.re,w2.im), mul(p.im,w2.re));
        p = q;
    }
    /* |R| <= |B_{2n}|/(2n(2n-1)|z|^{2n-1}) sec^{2n}(arg z/2), n = KB+1; the secant factor
     * is < 2 because arg z <= 1/10; |z|^{-(2n-1)} <= |Re p| + |Im p|. */
    fx e = fmul(mag(BC[KB+1]), fadd(mag(p.re), mag(p.im)), 1);
    r = widen(r, fadd(e, e));
    r = sub(r, mul(PI_, rat(1, 2)));                         /* arg(i m) */
    for (int k = 1; k < SH; k++) r = sub(r, at(di(m, k)));
    return r;
}

/* ---------- K_{im}(x) and (x/2) K'_{im}(x), both divided by |Gamma(im)| ---------- */
#define NF 60
static void bess(iv m, iv phase, iv x, iv *K, iv *D) {
    iv y = di(sqr(x), 4), m2 = sqr(m);
    if (fcmp(y.hi, fint(1000)) > 0) die("bess range");       /* y/NF^2 < 1/2 */
    cv c, h, g; c.re = I(1); c.im = I(0); h = c; g.re = I(0); g.im = I(0);
    for (int n = 1; n <= NF; n++) {        /* c_n = c_{n-1} y (n + i m)/(n (n^2 + m^2)) */
        iv f = dv(y, mi(add(I((int64_t)n*n), m2), n)); cv t;
        t.re = mul(f, sub(mi(c.re, n), mul(c.im, m)));
        t.im = mul(f, add(mi(c.im, n), mul(c.re, m)));
        c = t;
        h.re = add(h.re, c.re); h.im = add(h.im, c.im);
        g.re = add(g.re, mi(c.re, n)); g.im = add(g.im, mi(c.im, n));
    }
    fx e = fadd(mag(c.re), mag(c.im));     /* term ratios <= 1/2: tail <= last term */
    h.re = widen(h.re, e); h.im = widen(h.im, e);
    e = fmul(e, fint(NF), 1);
    g.re = widen(g.re, e); g.im = widen(g.im, e);
    iv s, k; sincos(sub(phase, mul(m, ln(di(x, 2)))), &s, &k);
    *K = sub(mul(k, h.re), mul(s, h.im));
    iv hm = di(m, 2);                      /* -(i m/2) H + y H_y */
    iv dr = add(g.re, mul(hm, h.im)), di_ = sub(g.im, mul(hm, h.re));
    *D = sub(mul(k, dr), mul(s, di_));
}

/* ---------- one evaluation at coupling a ---------- */
/* K_{im} > 0 on [x, inf): beyond x = m by convexity (paper), on [x, m] by subdivision. */
static int kpos(iv m, iv ph, fx lo, fx hi, int depth) {
    iv X, K, D; X.lo = lo; X.hi = hi;
    bess(m, ph, X, &K, &D);
    if (pos(K)) return 1;
    if (isneg(K)) return -1;
    if (depth == 0) return 0;
    fx mid = fhalf(fadd(lo, hi));
    int r = kpos(m, ph, lo, mid, depth-1); if (r != 1) return r;
    return kpos(m, ph, mid, hi, depth-1);
}
#define NB 160                /* ball series order (even) */
static long pieces;
/* interior data: *u ~ G > 0 and *q = a F + G at the matching radius T (common positive factor) */
static int upos(iv *U, fx lo, fx hi, fx tail, int depth) {   /* u(rho)/rho > 0 on [lo,hi] */
    iv X, s = I(0); X.lo = lo; X.hi = hi; X = sqr(X);
    for (int n = NB-1; n >= 1; n -= 2) s = add(mul(s, X), U[n]);
    s = widen(s, tail); pieces++;
    if (pos(s)) return 1;
    if (isneg(s)) return -1;
    if (!depth) return 0;
    fx mid = fhalf(fadd(lo, hi));
    int r = upos(U, lo, mid, tail, depth-1); if (r != 1) return r;
    return upos(U, mid, hi, tail, depth-1);
}
/* ---------- truncated Fermi charge: rho(x) = 1/(1 + exp((x - fc)/fz)), 0 <= x = r/T <= 1 ----------
 * Phi(x) = x phi(x), normalised to Phi(1) = 1, obeys Phi'' = -x rho/Q_T.  Shooting system:
 *   x u' = u + a Phi v,   x v' = -v + (2 T x - a Phi) u.
 * On |Im x| <= pi fz/2 the real part of exp((x - fc)/fz) is >= 0, hence |rho| <= 1 there. */
#define NT 34
#define MAXS 700
static int ns; static iv PH[MAXS][NT+3], XI[MAXS], PHB[MAXS]; static fx X0[MAXS], HS[MAXS], DS[MAXS];
static fx FDISC;                    /* largest first-disc remainder used so far */
static iv FTAIL;                    /* bound of |Phi/x| on the first disc */
static iv horner(iv *c, int n, iv h) { iv s = c[n]; for (int i = n-1; i >= 0; i--) s = add(mul(s, h), c[i]); return s; }
static fx up1(iv v) { return mag(v); }
static iv fermi_setup(iv fc, iv fz) {   /* returns <x^2> of the charge */
    fx D0 = mul(PI_, di(fz, 2)).lo;                          /* pi fz/2, rounded down */
    fx one = fint(1), x = FX0; ns = 0;
    static iv XR[MAXS][NT+2], QA[MAXS], IA[MAXS];
    iv Q = I(0), J = I(0), P = I(0);
    while (fcmp(x, one) < 0) {
        if (ns >= MAXS) die("too many steps");
        fx D = D0; if (ns) D = fmin2(D, fhalf(x));
        fx h = fhalf(fhalf(fhalf(D))); if (fcmp(fadd(x, h), one) > 0) h = fsub(one, x);
        X0[ns] = x; HS[ns] = h; DS[ns] = D; QA[ns] = Q; IA[ns] = J;
        iv e = ex(di(dv(sub(pt(x), fc), fz), 2)), r[NT+1], g[NT+1], X = pt(x), H = pt(h), iz = dv(I(1), fz);
        r[0] = dv(I(1), add(I(1), sqr(e)));
        for (int n = 0; n < NT; n++) {                       /* rho' = -(rho - rho^2)/fz */
            iv s = r[n]; for (int i = 0; i <= n; i++) s = sub(s, mul(r[i], r[n-i]));
            r[n+1] = nega(di(mul(s, iz), n+1));
        }
        for (int n = 0; n <= NT; n++) g[n] = add(mul(X, r[n]), n ? r[n-1] : I(0));   /* x rho */
        for (int n = 0; n <= NT; n++) XR[ns][n] = g[n];
        /* remainder: |x^k rho| <= 16 on the disc of radius D0 (|x| < 2, k <= 4), h/D0 <= 1/8 */
        iv q = dv(H, pt(D0)), t = mul(mi(H, 32), q); for (int n = 0; n < NT; n++) t = mul(t, q);
        iv gg[3][NT+1];
        for (int n = 0; n <= NT; n++) gg[0][n] = g[n];
        for (int n = 0; n <= NT; n++) gg[1][n] = add(mul(X, g[n]), n ? g[n-1] : I(0));
        { iv y[NT+1]; for (int n = 0; n <= NT; n++) y[n] = add(mul(X, gg[1][n]), n ? gg[1][n-1] : I(0));
          for (int n = 0; n <= NT; n++) gg[2][n] = add(mul(X, y[n]), n ? y[n-1] : I(0)); }
        iv in[3];
        for (int k = 0; k < 3; k++) { for (int n = 0; n <= NT; n++) gg[k][n] = di(gg[k][n], n+1);
            in[k] = widen(mul(horner(gg[k], NT, H), H), up1(t)); }
        J = add(J, in[0]); Q = add(Q, in[1]); P = add(P, in[2]);
        x = fadd(x, h); ns++;
    }
    iv iq = dv(I(1), Q);
    for (int k = 0; k < ns; k++) {
        iv X = pt(X0[k]), D = pt(DS[k]), s1 = sub(J, IA[k]);
        PH[k][0] = mul(add(QA[k], mul(X, s1)), iq); PH[k][1] = mul(s1, iq);
        for (int n = 0; n <= NT; n++) PH[k][n+2] = nega(mul(di(XR[k][n], (int64_t)(n+1)*(n+2)), iq));
        /* |Phi| on |x - x0| <= D: Phi_0 + D Phi_1 + (D^2/2) max|x rho|/Q_T, |x rho| < 2 */
        PHB[k] = pt(mag(add(add(PH[k][0], mul(D, PH[k][1])), mul(sqr(D), iq))));
        if (k) XI[k] = dv(I(1), X);
    }
    FTAIL = pt(mag(mul(add(J, di(sqr(pt(DS[0])), 2)), iq)));
    return mul(P, iq);
}
/* values at x = 1; returns 1 if u > 0 on (0,1] is certified, 0 otherwise */
static int fermi_shoot(iv a, iv T, iv *u1, iv *v1) {
    iv U[NT+3], V[NT+3], y, z, T2 = mi(T, 2);
    { /* First disc |x| < D, where |Phi(x)| <= F|x|.  Normalised by u'(0) = 1, the system reads
       * (u/x)' = a Phi v/x^2, (x v)' = (2 T x - a Phi) u.  Put L = 2T + aF, k = aF L D^2/6 and
       * G = sup |u/x|.  Then |v| <= G L |x|^2/3 and |u/x - 1| <= k G, so G <= 1/(1-k), and
       * |u|, |v| <= C = max(G D, G L D^2/3) on the whole disc. */
        iv D = pt(DS[0]), H = pt(HS[0]), aF = mul(a, FTAIL), L = add(T2, aF);
        iv kap = mul(mul(aF, L), di(sqr(D), 6));
        if (!lt(kap, rat(1, 4)) || !lt(mul(L, sqr(D)), I(1))) die("first step");
        iv G = dv(I(1), sub(I(1), kap)), C = pt(fmax2(mag(mul(G, D)), mag(mul(G, mul(L, di(sqr(D), 3))))));
        U[0] = I(0); V[0] = I(0); U[1] = I(1);
        for (int n = 1; n <= NT; n++) {
            iv s = I(0), t = I(0);
            for (int i = 1; i <= n; i++) { s = add(s, mul(PH[0][i], V[n-i])); t = add(t, mul(PH[0][i], U[n-i])); }
            if (n > 1) U[n] = di(mul(a, s), n-1);
            V[n] = di(sub(mul(T2, U[n-1]), mul(a, t)), n+1);
        }
        /* Cauchy: |U_n|, |V_n| <= C/D^n, so the sum over n > NT at x = H is <= C q^(NT+1)/(1-q), q = H/D */
        iv q = dv(H, D); if (!lt(q, rat(1, 4))) die("first ratio");
        iv e = dv(C, sub(I(1), q)); for (int n = 0; n <= NT; n++) e = mul(e, q);
        fx em = mag(e); if (fcmp(em, FDISC) > 0) FDISC = em;
        y = widen(horner(U, NT, H), em); z = widen(horner(V, NT, H), em);
    }
    for (int k = 1; k < ns; k++) {
        iv H = pt(HS[k]), D = pt(DS[k]), c[NT+1];
        for (int i = 0; i <= NT; i++) c[i] = mul(a, PH[k][i]);
        U[0] = y; V[0] = z;
        for (int n = 0; n < NT; n++) {      /* x0 (n+1) w_{n+1} = -n w_n + (right side)_n */
            iv s = I(0), t = I(0);
            for (int i = 0; i <= n; i++) { s = add(s, mul(c[i], V[n-i])); t = add(t, mul(c[i], U[n-i])); }
            iv r = mul(T2, add(mul(pt(X0[k]), U[n]), n ? U[n-1] : I(0)));
            U[n+1] = di(mul(XI[k], sub(s, mi(U[n], n-1))), n+1);
            V[n+1] = di(mul(XI[k], sub(sub(r, t), mi(V[n], n+1))), n+1);
        }
        /* on |x - x0| <= D: |(u,v)|' <= B |(u,v)| in the max norm, B = (1 + a|Phi| + 4T)/(x0 - D) */
        iv B = mul(add(add(I(1), mul(a, PHB[k])), mi(T, 4)), dv(D, pt(fsub(X0[k], DS[k]))));
        iv e = mul(mi(ex(B), 2), pt(fmax2(mag(y), mag(z)))), q = dv(H, D);
        for (int n = 0; n <= NT; n++) e = mul(e, q);
        iv lowu = pt(y.lo), hp = I(1);      /* u >= u_0 - sum |u_n| h^n - e on the step */
        for (int n = 1; n <= NT; n++) { hp = mul(hp, H); lowu = sub(lowu, mul(pt(mag(U[n])), hp)); }
        if (!pos(sub(lowu, pt(mag(e))))) return 0;
        y = widen(horner(U, NT, H), mag(e)); z = widen(horner(V, NT, H), mag(e));
    }
    *u1 = y; *v1 = z; return 1;
}
static int interior(int ball, iv a, iv T, int full, iv *u, iv *q) {
    if (ball == 2) {
        iv v; if (!fermi_shoot(a, T, u, &v)) return 0;
        *q = add(mul(a, v), *u); return 1;
    }
    if (!ball) {                            /* a tan th + 1 = w cot w, w = sqrt(a^2 - 2aT) < pi */
        iv w = sq(sub(sqr(a), mi(mul(a, T), 2))), s, c;
        if (!lt(w, PI_)) return 0;
        sincos(w, &s, &c); if (!pos(s)) die("shell interior sign");
        *u = s; *q = mul(w, c); return 1;
    }
    /* rho = r/B: (n-1)U_n = (3a/2)W_{n-1} - (a/2)W_{n-3}, (n+1)W_n = (2B-3a/2)U_{n-1} + (a/2)U_{n-3} */
    iv U[NB+1], W[NB+1], h = di(a, 2), h3 = mi(h, 3), k = sub(mi(T, 2), h3);
    if (fcmp(add(mi(a, 2), mi(T, 2)).hi, fint(39)) > 0) die("ball range");
    U[0] = I(0); W[0] = I(0); U[1] = I(1);
    for (int n = 1; n <= NB; n++) {
        iv z = I(0);
        if (n > 1) U[n] = di(sub(mul(h3, W[n-1]), n >= 3 ? mul(h, W[n-3]) : z), n-1);
        W[n] = di(add(mul(k, U[n-1]), n >= 3 ? mul(h, U[n-3]) : z), n+1);
    }
    /* M_n = max(|U_n|,|W_n|) obeys M_n <= (1/2) max(M_{n-1}, M_{n-3}) for n > NB, since (NB = 160)
     * (2a + 2B)/(n-1) <= 1/2; hence the tail is at most 3 max(M_{NB-2}, M_{NB-1}, M_NB). */
    fx t = FX0; for (int n = NB-2; n <= NB; n++) t = fmax2(t, fmax2(mag(U[n]), mag(W[n])));
    t = fmul(t, fint(3), 1);
    iv su = I(0), sv = I(0);
    for (int n = 0; n <= NB; n++) { su = add(su, U[n]); sv = add(sv, W[n]); }
    su = widen(su, t); sv = widen(sv, t);
    if (full) { int r = upos(U, FX0, fint(1), t, 12); if (r != 1) return 0; }
    else if (!pos(su)) return 0;
    *u = su; *q = add(mul(a, sv), su); return 1;
}
/* +1: th_reg > th_D (a < a_c); -1: th_reg < th_D (a > a_c); 0 undecided or wrong branch.
 * full = 1 performs all node checks and is the only mode used for a certified statement.
 * full = 2 (coarse search) reads any missing node check as 'a too large'; full = 0 (fine search)
 * skips the node checks.  Search modes only steer the root search: both final ends are redone with full = 1. */
static iv dval;                 /* value of the matching function, for steering only */
static int side(int ball, fx af, iv T, int full) {
    iv a = pt(af), u, q, K, D;
    int bad = full == 1 ? 0 : -1;
    if (!interior(ball, a, T, full, &u, &q)) return bad;
    iv m = mi(sq(sub(sqr(a), I(1))), 2), ph = arg_gamma(m), x = sq(mi(mul(a, T), 8));
    bess(m, ph, x, &K, &D);
    if (full) {
        if (lt(x, m)) {
            fx lo = x.lo, step = fhalf(fhalf(fhalf(fhalf(fsub(m.hi, lo)))));
            step = fadd(step, ulp());
            for (int i = 0; i < 16; i++) { fx hi = fadd(lo, step); pieces++;
                if (kpos(m, ph, lo, hi, full == 1 ? 10 : 2) != 1) return bad;
                lo = hi; }
            if (fcmp(lo, m.hi) < 0) die("node cover");
        } else if (!pos(K)) return bad;
    } else if (!pos(K)) return -1;
    iv d = sub(mul(q, K), mul(u, D));       /* sign of (a tan th_reg + 1) - (x/2) K'/K */
    dval = d;
    return pos(d) ? 1 : isneg(d) ? -1 : 0;
}

/* ---------- output ---------- */
static void dec(fx v, int nd, int up, char *out) {   /* 0 <= v < 2^32, directed */
    if (neg(&v)) die("dec sign");
    char dg[80]; uint32_t ip = v.d[FL]; for (int i = FL+1; i < NL; i++) if (v.d[i]) die("dec range");
    v.d[FL] = 0;
    for (int i = 0; i < nd; i++) {
        uint64_t c = 0;
        for (int j = 0; j <= FL; j++) { c += (uint64_t)v.d[j]*10; v.d[j] = (uint32_t)c; c >>= 32; }
        dg[i] = (char)v.d[FL]; v.d[FL] = 0;
    }
    if (up && !iszero(&v)) { int i = nd-1; while (i >= 0 && dg[i] == 9) dg[i--] = 0; if (i >= 0) dg[i]++; else ip++; }
    int n = sprintf(out, "%u.", ip); for (int i = 0; i < nd; i++) out[n++] = (char)('0' + dg[i]); out[n] = 0;
}
static void show(const char *name, iv v, int nd) {
    char a[120], b[120]; int s = neg(&v.lo);
    if (s) { if (!isneg(v)) die("show sign"); v = nega(v); }
    dec(v.lo, nd, 0, a); dec(v.hi, nd, 1, b);
    if (s) printf("%s in [-%s, -%s]\n", name, b, a); else printf("%s in [%s, %s]\n", name, a, b);
}

static int BITS = 120;
static iv crit(int ball, iv T) {            /* certified bracket of a_c, width 2^-BITS */
    fx lo = rat(33, 32).lo, hi = fadd(lo, fpow2(-1));           /* start [33/32, 49/32] */
    if (side(ball, lo, T, 1) != 1) die("left end of search");
    if (side(ball, hi, T, 2) != -1) die("right end of search");
    for (int k = 0; k < 6; k++) {
        fx mid = fhalf(fadd(lo, hi)); int s = side(ball, mid, T, 2);
        if (s == 0) die("undecided sign");
        if (s > 0) lo = mid; else hi = mid;
    }
    fx x0 = lo, x1 = hi; side(ball, x0, T, 0); fx d0 = dval.lo;  /* secant: proposes only */
    for (int k = 0; k < 12; k++) {
        side(ball, x1, T, 0); fx d1 = dval.lo, dx = fsub(x1, x0);
        if (neg(&dx)) dx = fneg(dx);
        if (fcmp(dx, fpow2(-BITS/2-6)) < 0 && k) {
            iv st = dv(mul(pt(d1), pt(fsub(x1, x0))), pt(fsub(d1, d0))); x1 = fsub(x1, st.lo); break; }
        iv den = pt(fsub(d1, d0)), st = dv(mul(pt(d1), pt(fsub(x1, x0))), den);
        x0 = x1; d0 = d1; x1 = fsub(x1, st.lo);
    }
    lo = fsub(x1, fpow2(-BITS-1)); hi = fadd(x1, fpow2(-BITS-1));
    if (side(ball, lo, T, 1) != 1) die("certificate at a_lo");
    if (side(ball, hi, T, 1) != -1) die("certificate at a_hi");
    iv r; r.lo = lo; r.hi = hi; return r;
}
/* interior integrals of the shell threshold state, x = r/R, u = sin(w x):
 * M = int_0^1 (u^2 + v^2), N = u(1)^2 + v(1)^2 */
static void MN(iv a, iv T, iv *M, iv *N) {
    iv w = sq(sub(sqr(a), mi(mul(a, T), 2))), s, c; sincos(w, &s, &c);
    iv ia = dv(I(1), sqr(a)), s2 = sqr(s), sc = mul(s, c), k = sub(mul(w, c), s);
    *M = add(di(sub(I(1), dv(sc, w)), 2), mul(ia, sub(di(add(sqr(w), mul(w, sc)), 2), s2)));
    *N = add(s2, mul(ia, sqr(k)));
}

/* ---------- certificates for the moment order p (section [6]) ----------
 * All functions are power series in z = y^2 with coefficients bounded by 4 * 4^k/(2k)!.  For 0 <= z <= 10
 * the terms k > KS, and those of the derivative, sum to less than 10^-90 < 2^-200. */
#define KS 60
static iv XC[KS+2], VC[KS+1];           /* sin^2 y = sum XC z^k,  (cos y - sin y / y)^2 = sum VC z^k */
static void pseries(void) {
    iv t = I(1);                        /* 2^(2k)/(2k)! */
    XC[0] = I(0);
    for (int k = 1; k <= KS+1; k++) { t = di(di(mi(t, 4), 2*k-1), 2*k); XC[k] = di(k & 1 ? t : nega(t), 2); }
    t = I(1);
    for (int k = 0; k <= KS; k++) {
        if (k) t = di(di(mi(t, 4), 2*k-1), 2*k);
        iv s = di(mi(t, 2), 2*k+1); if (k & 1) s = nega(s);
        VC[k] = add(sub(nega(XC[k]), s), XC[k+1]); if (!k) VC[k] = add(VC[k], I(1));
    }
}
static iv pval(iv *c, iv z) { return widen(horner(c, KS, z), fpow2(-200)); }
static void pder(iv *c, iv *d) { for (int k = 0; k < KS; k++) d[k] = mi(c[k+1], k+1); d[KS] = I(0); }
static long cells;
static int psign(iv *c, iv *d, fx lo, fx hi, int s, int depth) {   /* s * f > 0 on [lo, hi]: centred form */
    fx mid = fhalf(fadd(lo, hi)), r = fmax2(fsub(hi, mid), fsub(mid, lo)); iv Z, B; Z.lo = lo; Z.hi = hi;
    B.lo = fneg(r); B.hi = r; cells++;
    iv v = add(pval(c, pt(mid)), mul(pval(d, Z), B));
    if (s > 0 ? pos(v) : isneg(v)) return 1;
    return depth > 0 && psign(c, d, lo, mid, s, depth-1) && psign(c, d, mid, hi, s, depth-1);
}
static void prove(const char *nm, iv *c, fx lo, fx hi, int s) {
    iv d[KS+1]; pder(c, d); if (!psign(c, d, lo, hi, s, 24)) die(nm); }
/* coefficients of F(y)/y^3, F = (p+1) int sin^2 - y sin^2 y + k y^2 ((p-1) int vh^2 - y vh^2) */
static void fcoef(iv p, iv k, iv *c) {
    for (int i = 0; i <= KS; i++)
        c[i] = add(mul(XC[i+1], sub(di(add(p, I(1)), 2*i+3), I(1))),
                   mul(k, mul(VC[i], sub(di(sub(p, I(1)), 2*i+1), I(1))))); }
/* F < 0, then one simple zero, then F > 0 */
static void onechange(iv *c, fx za, fx zb, fx zc) {
    iv d[KS+1]; pder(c, d);
    prove("F < 0", c, FX0, za, -1); prove("F increasing", d, za, zb, 1); prove("F > 0", c, zb, zc, 1); }
/* integrals over the unit ball with u = sin(w s), v = (w/a) vh(w s), z = w^2, j = (w/a)^2 */
typedef struct { iv M, S, Z, Y, U, V; } mom;
static mom moments(iv z, iv j) {
    iv cu[KS+1], cv[KS+1], cs[KS+1], cz[KS+1], cy[KS+1]; mom m;
    for (int k = 0; k <= KS; k++) {
        cu[k] = di(XC[k], 2*k+1); cv[k] = di(VC[k], 2*k+1); cy[k] = di(VC[k], 2*k+2);
        cs[k] = k ? di(XC[k], 2*k) : I(0); cz[k] = k > 1 ? di(VC[k], 2*k) : I(0); }
    m.U = pval(cu, z); m.V = mul(j, pval(cv, z)); m.S = pval(cs, z); m.Z = mul(j, pval(cz, z));
    m.Y = mul(j, pval(cy, z)); m.M = add(m.U, m.V); return m; }
static iv pfar(mom m) { return dv(m.M, sub(add(m.S, m.Z), m.M)); }
static iv psuf(mom m) { return dv(m.M, sub(add(sub(m.S, m.U), m.V), m.Y)); }
static void uniform_p(iv p) {           /* every R at once: 1 < w < pi, 0 < k <= 1/w^2 */
    iv c[KS+1], c1[KS+1], s, co; fx one = I(1).lo, top = sqr(PI_).hi;
    sincos(I(1), &s, &co); iv g = sub(I(1), dv(co, s));                /* 1 - cot 1 */
    if (!lt(I(2), mul(p, add(I(1), sqr(g)))) || !lt(sub(I(2), p), mi(g, 2))) die("exterior");
    for (int k = 0; k <= 1; k++) { fcoef(p, I(k), c); onechange(c, rat(1, 5).hi, rat(1, 2).lo, one); }
    for (int k = 0; k <= 1; k++) {      /* A/y and (A + C)/y on [1, pi^2] */
        for (int i = 0; i <= KS; i++) {
            c[i] = mul(XC[i], sub(di(add(p, I(1)), 2*i+1), I(1)));
            if (k) c[i] = add(c[i], mul(VC[i], sub(di(sub(p, I(1)), 2*i+1), I(1)))); }
        prove("F > 0 beyond 1", c, one, top, 1); }
    iv ip = dv(I(1), p);
    for (int i = 0; i <= KS; i++) {     /* h(0) at (w/a)^2 = 0 and 1 */
        c[i] = i ? sub(di(XC[i], 2*i), mul(add(I(1), ip), di(XC[i], 2*i+1))) : I(0);
        c1[i] = add(c[i], sub(mul(sub(I(1), ip), di(VC[i], 2*i+1)), di(VC[i], 2*i+2))); }
    prove("h(0), k = 0", c, one, top, 1); prove("h(0), k = 1/w^2", c1, one, top, 1);
}
static void radius_p(iv a, iv R, iv p, mom m, iv z) {     /* one radius */
    iv k = dv(I(1), sqr(a)), w = sq(z), s, co, c[KS+1]; sincos(w, &s, &co);
    iv g = sub(I(1), mul(w, dv(co, s))), j = mul(k, z); (void)R;
    if (!lt(sub(I(2), p), add(mul(mul(p, k), sqr(g)), mul(mi(sub(I(1), j), 2), g)))) die("exterior at R");
    if (!lt(psuf(m), p) || !pos(sub(add(sub(m.S, m.U), m.V), m.Y))) die("h(0) at R");
    fcoef(p, k, c); fx lo = FX0, hi = z.hi;
    for (int i = 0; i < 30; i++) { fx mid = fhalf(fadd(lo, hi)); if (isneg(pval(c, pt(mid)))) lo = mid; else hi = mid; }
    onechange(c, mul(pt(lo), rat(15, 16)).lo, mul(pt(hi), rat(17, 16)).hi, z.hi);     /* proposed split, then proved */
}

int main(void) {
    LN2 = atanh2(rat(1, 3));
    PI_ = sub(mi(at(rat(1, 5)), 16), mi(at(rat(1, 239)), 4));     /* Machin */
    bernoulli();
    iv alinv = rat(137035999084LL, 1000000000LL), lam = rat(38615926796LL, 100000000LL);
    printf("cert_shell_maximality: fixed point 256+256 bits, outward rounding, no floating point\n");
    printf("inputs (exact decimals): alpha^-1 = 137.035999084, reduced Compton length = 386.15926796 fm\n");
    printf("\n[1] self checks\n"); show("pi", PI_, 50); show("-arg Gamma(i)", nega(arg_gamma(I(1))), 50);
    printf("\n[2] Z_crit at equal rms radius: shell, uniform ball, truncated Fermi\n");
    /* Fermi: half radius fc T and diffuseness fz T, cut at T; T is fixed by the rms radius.
     * The ratios below give diffuseness near 0.523 fm (skin 2.3 fm) and a cut near 20 fm. */
    const int64_t RR[] = {6, 7, 8}, FC[] = {3645, 4343, 5022}, FZ[] = {262, 262, 262};
    iv ZS[3];
    for (int i = 0; i < 3; i++) {
        iv R = dv(I(RR[i]), lam), a, zs, zb, zf, m2, T;
        printf("R_rms = %d fm\n", (int)RR[i]);
        BITS = 120; a = crit(0, R); zs = mul(a, alinv); show("  Z_crit(shell)", zs, 30);
        a = crit(1, mul(R, sq(rat(5, 3)))); zb = mul(a, alinv); show("  Z_crit(ball) ", zb, 30);
        m2 = fermi_setup(rat(FC[i], 10000), rat(FZ[i], 10000)); T = dv(R, sq(m2));
        show("  Fermi: half radius [fm]", mul(mul(T, lam), rat(FC[i], 10000)), 12);
        show("  Fermi: diffuseness [fm]", mul(mul(T, lam), rat(FZ[i], 10000)), 12);
        show("  Fermi: cut radius [fm] ", mul(T, lam), 12);
        BITS = 60; a = crit(2, T); zf = mul(a, alinv); show("  Z_crit(Fermi)", zf, 16);
        printf("  Taylor steps = %d, order %d\n", ns, NT);
        show("  shell minus ball ", sub(zs, zb), 14); show("  ball minus Fermi ", sub(zb, zf), 14);
        if (!lt(zf, zb) || !lt(zb, zs)) die("ordering");
        ZS[i] = zs; fflush(stdout);
    }
    printf("ordering Fermi < ball < shell at 6, 7, 8 fm: PASS\n");
    if (!lt(ZS[0], ZS[1]) || !lt(ZS[1], ZS[2])) die("monotone");
    show("largest first-disc remainder (Fermi), units of 10^-26", mul(pt(FDISC), mul(I(10000000000000LL), I(10000000000000LL))), 12);
    printf("\n[3] moment exponent: the limit R -> 0 (w = a = 1)\n");
    { iv s, c, M, N; MN(I(1), I(0), &M, &N); sincos(I(1), &s, &c);
      show("  M = cos^2(1)", M, 30); show("  N/M - 1 = p_0", sub(dv(N, M), I(1)), 30);
      if (!lt(rat(17362, 10000), sub(dv(N, M), I(1)))) die("p0");
      printf("  p_0 > 1.7362: PASS\n"); }
    printf("\n[4] local exponent p_loc(R) = N/M - 1 at the shell threshold\n"); BITS = 120;
    const int64_t RP[] = {1, 10, 70, 100, 200}; iv AP[5];
    for (int i = 0; i < 5; i++) { iv R = rat(RP[i]*10000000LL, 38615926796LL), M, N, a;
        a = crit(0, R);
        MN(a, R, &M, &N); char nm[60];
        sprintf(nm, "  R = %d.%d fm: p_loc", (int)(RP[i]/10), (int)(RP[i]%10)); show(nm, sub(dv(N, M), I(1)), 20); AP[i] = a; }
    printf("\n[5] equal p-moment radius with p < 2: the uniform ball beats the shell\n");
    const int64_t pn[] = {1, 3}, pd[] = {1, 2};
    for (int j = 0; j < 2; j++) for (int i = 0; i < 3; i++) {    /* shell radius B (3/(3+p))^{1/p} */
        const int64_t RB[] = {1, 7, 20};
        iv p = rat(pn[j], pd[j]), B = dv(I(RB[i]), lam);
        iv R = mul(B, ex(dv(ln(dv(I(3), add(p, I(3)))), p)));
        iv d = mul(sub(crit(1, B), crit(0, R)), alinv); char nm[90];
        sprintf(nm, "  p = %d/%d, outer radius %d fm: Z(ball) - Z(shell)", (int)pn[j], (int)pd[j], (int)RB[i]);
        if (pos(d)) show(nm, d, 20); else if (isneg(d)) show(nm, d, 20); else die("sign");
        if (j == 0 && !pos(d)) die("p = 1 example");
    }
    printf("  p = 1, all three: ball above shell: PASS\n");
    printf("\n[6] certified moment orders\n"); pseries();
    { mom m = moments(I(1), I(1)); iv f = pfar(m), q = psuf(m), M, N; MN(I(1), I(0), &M, &N);
      iv df = sub(M, m.M); if (pos(df) || isneg(df)) die("moment cross check");
      show("  limit R -> 0: p_far", f, 30); show("  limit R -> 0: p_suf", q, 30);
      if (!lt(rat(187, 100), f) || !lt(q, rat(473, 250))) die("limits");
      uniform_p(rat(473, 250));
      printf("  shell maximal for every R at p = 473/250 = 1.892: PASS\n");
      printf("  fails for all small R at p = 1.87 < p_far(0): PASS\n"); }
    const int64_t PU[] = {18761, 18633, 18365, 18280, 18055};
    for (int i = 0; i < 5; i++) {
        iv R = rat(RP[i]*10000000LL, 38615926796LL), a = AP[i], z = sub(sqr(a), mi(mul(a, R), 2)), p = rat(PU[i], 10000);
        mom m = moments(z, dv(z, sqr(a))); char nm[90];
        sprintf(nm, "  R = %d.%d fm: p_far", (int)(RP[i]/10), (int)(RP[i]%10)); show(nm, pfar(m), 20);
        radius_p(a, R, p, m, z);
        printf("    shell maximal at p = %d.%04d: PASS\n", (int)(PU[i]/10000), (int)(PU[i]%10000)); }
    printf("  interval cells used: %ld\n", cells);
    printf("\nALL CHECKS PASSED\n");
    return 0;
}
