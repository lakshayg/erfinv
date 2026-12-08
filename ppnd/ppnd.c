//
// SPDX-FileCopyrightText: 2017-2026 Lakshay Garg
// SPDX-License-Identifier: MIT
//

#include "ppnd.h"
#include <math.h>

#if defined(__GNUC__) || defined(__clang__)
#define ALWAYS_INLINE static inline __attribute__((always_inline))
#elif defined(_MSC_VER)
#define ALWAYS_INLINE static __forceinline
#else
#define ALWAYS_INLINE static inline
#endif

//                  2             N
//  a0 + a1 x + a2 x  + ... + aN x
// ---------------------------------
//                  2             M
//  b0 + b1 x + b2 x  + ... + bM x
ALWAYS_INLINE float eval_f32(
    float const x,
    float const* a, int n,
    float const* b, int m
) {
    float num = a[n];
    while (n > 0)
        num = fmaf(num, x, a[--n]);
    float den = b[m];
    while (m > 0)
        den = fmaf(den, x, b[--m]);
    return num / den;
}

ALWAYS_INLINE double eval_f64(
    double const x,
    double const* a, int n,
    double const* b, int m
) {
    double num = a[n];
    while (n > 0)
        num = fma(num, x, a[--n]);
    double den = b[m];
    while (m > 0)
        den = fma(den, x, b[--m]);
    return num / den;
}

static const float Af32[] = {
    3.3871327179E+0f,
    5.0434271938E+1f,
    1.5929113202E+2f,
    5.9109374720E+1f,
};
static const float Bf32[] = {
    1.0000000000E+0f,
    1.7895169469E+1f,
    7.8757757664E+1f,
    6.7187563600E+1f,
};
static const float Cf32[] = {
    1.4234372777E+0f,
    2.7568153900E+0f,
    1.3067284816E+0f,
    1.7023821103E-1f,
};
static const float Df32[] = {
    1.0000000000E+0f,
    7.3700164250E-1f,
    1.2021132975E-1f,
};
static const float Ef32[] = {
    6.6579051150E+0f,
    3.0812263860E+0f,
    4.2868294337E-1f,
    1.7337203997E-2f,
};
static const float Ff32[] = {
    1.0000000000E+0f,
    2.4197894225E-1f,
    1.2258202635E-2f,
};

static const double Af64[] = {
    3.3871328727963666080E+0,
    1.3314166789178437745E+2,
    1.9715909503065514427E+3,
    1.3731693765509461125E+4,
    4.5921953931549871457E+4,
    6.7265770927008700853E+4,
    3.3430575583588128105E+4,
    2.5090809287301226727E+3,
};
static const double Bf64[] = {
    1.0000000000000000000E+0,
    4.2313330701600911252E+1,
    6.8718700749205790830E+2,
    5.3941960214247511077E+3,
    2.1213794301586595867E+4,
    3.9307895800092710610E+4,
    2.8729085735721942674E+4,
    5.2264952788528545610E+3,
};
static const double Cf64[] = {
    1.42343711074968357734E+0,
    4.63033784615654529590E+0,
    5.76949722146069140550E+0,
    3.64784832476320460504E+0,
    1.27045825245236838258E+0,
    2.41780725177450611770E-1,
    2.27238449892691845833E-2,
    7.74545014278341407640E-4,
};
static const double Df64[] = {
    1.00000000000000000000E+0,
    2.05319162663775882187E+0,
    1.67638483018380384940E+0,
    6.89767334985100004550E-1,
    1.48103976427480074590E-1,
    1.51986665636164571966E-2,
    5.47593808499534494600E-4,
    1.05075007164441684324E-9,
};
static const double Ef64[] = {
    6.65790464350110377720E+0,
    5.46378491116411436990E+0,
    1.78482653991729133580E+0,
    2.96560571828504891230E-1,
    2.65321895265761230930E-2,
    1.24266094738807843860E-3,
    2.71155556874348757815E-5,
    2.01033439929228813265E-7,
};
static const double Ff64[] = {
    1.00000000000000000000E+0,
    5.99832206555887937690E-1,
    1.36929880922735805310E-1,
    1.48753612908506148525E-2,
    7.86869131145613259100E-4,
    1.84631831751005468180E-5,
    1.42151175831644588870E-7,
    2.04426310338993978564E-15,
};

#define UNLIKELY(x) __builtin_expect(!!(x), 0)

float ppnd_f32(float p) {
    if (UNLIKELY((p <= 0.f) || (p >= 1.f))) {
        if (p == 0.f) return -INFINITY;
        if (p == 1.f) return  INFINITY;
        return NAN;
    }

    float q = p - 0.5f;
    if (fabsf(q) <= 0.425f) {
        float r = fmaf(q, -q, 0.180625f);
        return q * eval_f32(r, Af32, 3, Bf32, 3);
    }

    float r = sqrtf(-logf(fminf(p, 1.f - p)));
    float s = (r <= 5.f)
        ? eval_f32(r - 1.6f, Cf32, 3, Df32, 2)
        : eval_f32(r - 5.0f, Ef32, 3, Ff32, 2);
    return copysignf(s, q);
}

double ppnd_f64(double p) {
    if (UNLIKELY((p <= 0.) || (p >= 1.))) {
        if (p == 0.) return -INFINITY;
        if (p == 1.) return  INFINITY;
        return NAN;
    }

    double q = p - 0.5;
    if (fabs(q) <= 0.425) {
        double r = fma(q, -q, 0.180625);
        return q * eval_f64(r, Af64, 7, Bf64, 7);
    }

    double r = sqrt(-log(fmin(p, 1. - p)));
    double s = (r <= 5.)
        ? eval_f64(r - 1.6, Cf64, 7, Df64, 7)
        : eval_f64(r - 5.0, Ef64, 7, Ff64, 7);
    return copysign(s, q);
}
