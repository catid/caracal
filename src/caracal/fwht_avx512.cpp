#if defined(__x86_64__) || defined(_M_X64)
#include "fwht.hpp"
#include <cstdlib>
#include <immintrin.h>
#include <utility>
#if defined(__clang__) && !defined(__AVX512BW__)
#pragma clang attribute push(__attribute__((target("avx512f,avx512bw,avx512vl"))), apply_to = function)
#define CARACAL_POP_AVX512_CLANG 1
#elif defined(__GNUC__) && !defined(__clang__) && !defined(__AVX512BW__)
#pragma GCC push_options
#pragma GCC target("avx512f,avx512bw,avx512vl")
#define CARACAL_POP_AVX512_GCC 1
#endif
#define LANES 32
#define KERNEL fwht_avx512
#include "fwht_simd.hpp"
#ifdef CARACAL_POP_AVX512_CLANG
#pragma clang attribute pop
#endif
#ifdef CARACAL_POP_AVX512_GCC
#pragma GCC pop_options
#endif
#endif
