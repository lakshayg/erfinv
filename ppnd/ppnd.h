//
// SPDX-FileCopyrightText: 2017-2026 Lakshay Garg
// SPDX-License-Identifier: MIT
//

#ifndef LAKSHAYG_PPND
#define LAKSHAYG_PPND

#ifdef __cplusplus
#define EXTERN_C extern "C"
#else
#define EXTERN_C
#endif

EXTERN_C float ppnd_f32(float);
EXTERN_C double ppnd_f64(double);

#undef EXTERN_C
#endif // LAKSHAYG_PPND
