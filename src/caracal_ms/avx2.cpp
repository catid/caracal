#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__) || defined(_M_IX86)
#include <immintrin.h>
#if defined(__clang__) && !defined(__AVX2__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#define CMS_POP_AVX2_CLANG 1
#elif defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
#pragma GCC push_options
#pragma GCC target("avx2")
#define CMS_POP_AVX2_GCC 1
#endif
#define LANES 16
#define KERNEL avx2
#include "vector.hpp"
#ifdef CMS_POP_AVX2_CLANG
#pragma clang attribute pop
#endif
#ifdef CMS_POP_AVX2_GCC
#pragma GCC pop_options
#endif
#endif
