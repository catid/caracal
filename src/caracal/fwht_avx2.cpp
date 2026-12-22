#if defined(__x86_64__) || defined(_M_X64) || defined(__i386__)
#include "fwht.hpp"
#include <cstdlib>
#include <immintrin.h>
#include <utility>
#if defined(__clang__) && !defined(__AVX2__)
#pragma clang attribute push(__attribute__((target("avx2"))), apply_to = function)
#define CARACAL_POP_AVX2_CLANG 1
#elif defined(__GNUC__) && !defined(__clang__) && !defined(__AVX2__)
#pragma GCC push_options
#pragma GCC target("avx2")
#define CARACAL_POP_AVX2_GCC 1
#endif
#define LANES 16
#define KERNEL fwht_avx2
#include "fwht_simd.hpp"
#ifdef CARACAL_POP_AVX2_CLANG
#pragma clang attribute pop
#endif
#ifdef CARACAL_POP_AVX2_GCC
#pragma GCC pop_options
#endif
#endif
