//
// SPDX-FileCopyrightText: 2017-2026 Lakshay Garg
// SPDX-License-Identifier: MIT
//

#include "ppnd.h"
#include <cstdio>

static float evaluate(float p) {
  return ppnd_f32(p);
}

static double evaluate(double p) {
  return ppnd_f64(p);
}

static long double evaluate(long double p) {
  return ppnd_f64(static_cast<double>(p));
}

template <typename T>
static bool check_reference(T p, T expected, T tolerance) {
  const T actual = evaluate(p);
  if (actual >= expected - tolerance && actual <= expected + tolerance)
    return true;

  std::fprintf(stderr, "p=%.21Lg: got %.21Lg, expected %.21Lg (tolerance %.21Lg)\n",
               static_cast<long double>(p), static_cast<long double>(actual),
               static_cast<long double>(expected), static_cast<long double>(tolerance));
  return false;
}

int main() {
  bool passed = true;

  passed &= check_reference(0.25f, -0.6744897501960817f, 1e-7f);
  passed &= check_reference(1e-3f, -3.090232306167814f, 1e-6f);
  passed &= check_reference(1e-20f, -9.262340089798408f, 2e-6f);

  passed &= check_reference(0.25, -0.6744897501960817, 2e-16);
  passed &= check_reference(1e-3, -3.090232306167814, 1e-15);
  passed &= check_reference(1e-20, -9.262340089798408, 4e-15);

  return passed ? 0 : 1;
}
