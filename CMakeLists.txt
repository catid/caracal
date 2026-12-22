cmake_minimum_required(VERSION 3.20)
project(caracal VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    set(_caracal_top_level ON)
else()
    set(_caracal_top_level OFF)
endif()

option(BUILD_SHARED_LIBS "Build caracal as a shared library" OFF)
option(CARACAL_BUILD_TESTS "Build Caracal tests" ${_caracal_top_level})
option(BUILD_TESTING "Build Caracal test suite" ${_caracal_top_level})
option(CARACAL_WERROR "Treat compiler warnings as errors" ${_caracal_top_level})
if(DEFINED CARACAL_WASM_SIMD128 AND NOT DEFINED CARACAL_ENABLE_WASM_SIMD128)
    set(CARACAL_ENABLE_WASM_SIMD128 "${CARACAL_WASM_SIMD128}" CACHE BOOL "Enable WebAssembly SIMD128 leaf kernels on wasm32" FORCE)
elseif(DEFINED CARACAL_WASM_SIMD AND NOT DEFINED CARACAL_ENABLE_WASM_SIMD128)
    set(CARACAL_ENABLE_WASM_SIMD128 "${CARACAL_WASM_SIMD}" CACHE BOOL "Enable WebAssembly SIMD128 leaf kernels on wasm32" FORCE)
endif()
option(CARACAL_ENABLE_MULTISCALE "Build experimental single-code multi-scale M1/M3 library (caracal_ms)" OFF)
option(CARACAL_ENABLE_WASM_SIMD128 "Enable WebAssembly SIMD128 leaf kernels on wasm32" ON)
option(CARACAL_WASM_RELAXED_SIMD "Enable opt-in WebAssembly Relaxed SIMD (-mrelaxed-simd) in SIMD128 leaf TUs" OFF)
if(ANDROID)
    set(_caracal_default_16k ON)
else()
    set(_caracal_default_16k OFF)
endif()
option(CARACAL_ANDROID_16K_PAGES
    "Align non-ARM64-Linux ELF PT_LOAD segments to >= 16 KiB for Android 15+ compatibility"
    ${_caracal_default_16k})

if(CARACAL_BUILD_TESTS AND BUILD_TESTING)
    include(CTest)
endif()

# Inspect the actual compiler target architecture (never host uname -m alone):
# supports iOS cross-builds, Apple universal arm64;x86_64, Android NDK, wasm32, and 32-bit armhf on 64-bit kernels.
set(_caracal_apple_universal OFF)
if(APPLE)
    list(LENGTH CMAKE_OSX_ARCHITECTURES _caracal_osx_arch_count)
    if(_caracal_osx_arch_count GREATER 1)
        set(_caracal_apple_universal ON)
    endif()
endif()

set(_caracal_target_x86_64 OFF)
set(_caracal_target_x86_32 OFF)
set(_caracal_target_aarch64 OFF)
set(_caracal_target_arm_neon OFF)
set(_caracal_target_wasm32 OFF)

if(EMSCRIPTEN OR CMAKE_SYSTEM_PROCESSOR MATCHES "^wasm")
    set(_caracal_target_wasm32 ON)
elseif(NOT _caracal_apple_universal)
    include(CheckCXXSourceCompiles)
    set(_caracal_saved_try_compile "${CMAKE_TRY_COMPILE_TARGET_TYPE}")
    set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
    check_cxx_source_compiles(
        "#if !defined(__wasm__)
#error not wasm
#endif
int caracal_probe;
"
        _caracal_probe_wasm)
    check_cxx_source_compiles(
        "#if (!defined(__x86_64__) && !defined(_M_X64)) || defined(__arm64ec__) || defined(_M_ARM64EC)
#error not x86_64
#endif
int caracal_probe;
"
        _caracal_probe_x86_64)
    check_cxx_source_compiles(
        "#if !defined(__i386__) && !defined(_M_IX86)
#error not x86_32
#endif
int caracal_probe;
"
        _caracal_probe_x86_32)
    check_cxx_source_compiles(
        "#if !defined(__aarch64__) && !defined(_M_ARM64)
#error not aarch64
#endif
int caracal_probe;
"
        _caracal_probe_aarch64)
    check_cxx_source_compiles(
        "#if defined(__aarch64__) || defined(_M_ARM64) || !defined(__ARM_NEON)
#error not arm32 neon
#endif
int caracal_probe;
"
        _caracal_probe_arm_neon)
    set(CMAKE_TRY_COMPILE_TARGET_TYPE "${_caracal_saved_try_compile}")

    if(_caracal_probe_wasm)
        set(_caracal_target_wasm32 ON)
    elseif(_caracal_probe_x86_64)
        set(_caracal_target_x86_64 ON)
    elseif(_caracal_probe_x86_32)
        set(_caracal_target_x86_32 ON)
    elseif(_caracal_probe_aarch64)
        set(_caracal_target_aarch64 ON)
    elseif(_caracal_probe_arm_neon)
        set(_caracal_target_arm_neon ON)
    endif()
endif()

# ELF PT_LOAD max-page-size:
# - Non-Android Linux AArch64: 65536 (0x10000, 64 KiB) for 4K / 16K (Pi 5) / 64K (Grace / Neoverse) kernels.
# - Android (all ABIs) and non-ARM64 Linux (x86_64, armhf): 16384 (0x4000, 16 KiB) for Android 15+ 16 KiB pages.
if(ANDROID OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
    if(_caracal_target_aarch64 AND NOT ANDROID)
        add_link_options("LINKER:-z,max-page-size=65536")
    else()
        add_link_options("LINKER:-z,max-page-size=16384")
    endif()
endif()

set(_CARACAL_BASELINE_SRCS
    src/caracal/code.cpp
    src/caracal/detect.cpp
    src/caracal/mesh.cpp
    src/caracal/pose.cpp
    src/caracal/fwht_scalar.cpp
)
add_library(caracal_obj OBJECT ${_CARACAL_BASELINE_SRCS})
set_target_properties(caracal_obj PROPERTIES
    POSITION_INDEPENDENT_CODE $<NOT:$<BOOL:${_caracal_target_wasm32}>>
    C_VISIBILITY_PRESET hidden
    CXX_VISIBILITY_PRESET hidden
    VISIBILITY_INLINES_HIDDEN ON
)
target_include_directories(caracal_obj PUBLIC include)
target_compile_options(caracal_obj PRIVATE
    -Wall -Wextra -Wpedantic
    $<$<BOOL:${CARACAL_WERROR}>:-Werror>
    $<$<COMPILE_LANGUAGE:CXX>:-fno-exceptions;-fno-rtti>
)

if(CARACAL_ENABLE_MULTISCALE)
    set(_CARACAL_MS_BASELINE_SRCS
        src/caracal_ms/code.cpp
        src/caracal_ms/fwht.cpp
        src/caracal_ms/reader.cpp
        src/caracal_ms/mesh.cpp
        src/caracal_ms/coarse.cpp
        src/caracal_ms/quad.cpp
    )
    add_library(caracal_ms_obj OBJECT ${_CARACAL_MS_BASELINE_SRCS})
    set_target_properties(caracal_ms_obj PROPERTIES
        POSITION_INDEPENDENT_CODE $<NOT:$<BOOL:${_caracal_target_wasm32}>>
        C_VISIBILITY_PRESET hidden
        CXX_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON
    )
    target_include_directories(caracal_ms_obj PUBLIC include PRIVATE src/caracal_ms)
    target_compile_options(caracal_ms_obj PRIVATE
        -Wall -Wextra -Wpedantic
        $<$<BOOL:${CARACAL_WERROR}>:-Werror>
        $<$<COMPILE_LANGUAGE:CXX>:-fno-exceptions;-fno-rtti>
    )
endif()

if(_caracal_apple_universal)
    target_sources(caracal_obj PRIVATE
        src/caracal/fwht_avx2.cpp
        src/caracal/fwht_avx512.cpp
        src/caracal/fwht_neon.cpp
    )
    set_source_files_properties(src/caracal/fwht_avx2.cpp PROPERTIES
        COMPILE_OPTIONS "-Xarch_x86_64;-mavx2")
    set_source_files_properties(src/caracal/fwht_avx512.cpp PROPERTIES
        COMPILE_OPTIONS "-Xarch_x86_64;-mavx512f;-Xarch_x86_64;-mavx512bw;-Xarch_x86_64;-mavx512vl")
    if(CARACAL_ENABLE_MULTISCALE)
        target_compile_definitions(caracal_ms_obj PRIVATE CMS_APPLE_UNIVERSAL)
        target_sources(caracal_ms_obj PRIVATE
            src/caracal_ms/avx2.cpp
            src/caracal_ms/avx512.cpp
            src/caracal_ms/neon.cpp
        )
        set_source_files_properties(src/caracal_ms/avx2.cpp PROPERTIES
            COMPILE_OPTIONS "-Xarch_x86_64;-mavx2")
        set_source_files_properties(src/caracal_ms/avx512.cpp PROPERTIES
            COMPILE_OPTIONS "-Xarch_x86_64;-mavx512f;-Xarch_x86_64;-mavx512bw;-Xarch_x86_64;-mavx512vl")
    endif()
elseif(_caracal_target_x86_64 OR _caracal_target_x86_32)
    target_sources(caracal_obj PRIVATE
        src/caracal/fwht_avx2.cpp
        src/caracal/fwht_avx512.cpp
    )
    set_source_files_properties(src/caracal/fwht_avx2.cpp PROPERTIES
        COMPILE_OPTIONS "-mavx2")
    set_source_files_properties(src/caracal/fwht_avx512.cpp PROPERTIES
        COMPILE_OPTIONS "-mavx512f;-mavx512bw;-mavx512vl")
    if(CARACAL_ENABLE_MULTISCALE)
        target_compile_definitions(caracal_ms_obj PRIVATE CMS_X86_64)
        target_sources(caracal_ms_obj PRIVATE
            src/caracal_ms/avx2.cpp
            src/caracal_ms/avx512.cpp
        )
        set_source_files_properties(src/caracal_ms/avx2.cpp PROPERTIES
            COMPILE_OPTIONS "-mavx2")
        set_source_files_properties(src/caracal_ms/avx512.cpp PROPERTIES
            COMPILE_OPTIONS "-mavx512f;-mavx512bw;-mavx512vl")
    endif()
elseif(_caracal_target_aarch64)
    target_sources(caracal_obj PRIVATE src/caracal/fwht_neon.cpp)
    if(NOT APPLE)
        target_compile_options(caracal_obj PRIVATE -march=armv8-a)
    endif()
    if(CARACAL_ENABLE_MULTISCALE)
        target_sources(caracal_ms_obj PRIVATE src/caracal_ms/neon.cpp)
        if(NOT APPLE)
            target_compile_options(caracal_ms_obj PRIVATE -march=armv8-a)
        endif()
    endif()
elseif(_caracal_target_arm_neon)
    target_sources(caracal_obj PRIVATE src/caracal/fwht_neon.cpp)
    if(CARACAL_ENABLE_MULTISCALE)
        target_sources(caracal_ms_obj PRIVATE src/caracal_ms/neon.cpp)
    endif()
elseif(_caracal_target_wasm32)
    target_compile_options(caracal_obj PRIVATE -ffunction-sections -fdata-sections)
    set_source_files_properties(${_CARACAL_BASELINE_SRCS} PROPERTIES
        COMPILE_OPTIONS "-mno-simd128;-mno-relaxed-simd")
    if(CARACAL_ENABLE_MULTISCALE)
        target_compile_options(caracal_ms_obj PRIVATE -ffunction-sections -fdata-sections)
        set_source_files_properties(${_CARACAL_MS_BASELINE_SRCS} PROPERTIES
            COMPILE_OPTIONS "-mno-simd128;-mno-relaxed-simd")
    endif()
    if(CARACAL_ENABLE_WASM_SIMD128)
        if(CARACAL_WASM_RELAXED_SIMD)
            set(_caracal_wasm_leaf_opts "-msimd128;-mrelaxed-simd;-DCARACAL_WASM_RELAXED_SIMD=1")
        else()
            set(_caracal_wasm_leaf_opts "-msimd128;-mno-relaxed-simd")
        endif()
        target_compile_definitions(caracal_obj PRIVATE CARACAL_WASM_SIMD128_ENABLED=1)
        target_sources(caracal_obj PRIVATE src/caracal/fwht_wasm_simd128.cpp)
        set_source_files_properties(src/caracal/fwht_wasm_simd128.cpp PROPERTIES
            COMPILE_OPTIONS "${_caracal_wasm_leaf_opts}")
        if(CARACAL_ENABLE_MULTISCALE)
            target_compile_definitions(caracal_ms_obj PRIVATE CARACAL_WASM_SIMD128_ENABLED=1)
            target_sources(caracal_ms_obj PRIVATE src/caracal_ms/wasm_simd128.cpp)
            set_source_files_properties(src/caracal_ms/wasm_simd128.cpp PROPERTIES
                COMPILE_OPTIONS "${_caracal_wasm_leaf_opts}")
        endif()
    endif()
endif()

add_library(caracal $<TARGET_OBJECTS:caracal_obj>)
target_include_directories(caracal PUBLIC include)
if(UNIX AND NOT APPLE AND NOT _caracal_target_wasm32)
    target_link_libraries(caracal PRIVATE m)
endif()

if(CARACAL_ENABLE_MULTISCALE)
    add_library(caracal_ms $<TARGET_OBJECTS:caracal_ms_obj>)
    target_include_directories(caracal_ms PUBLIC include)
    if(UNIX AND NOT APPLE AND NOT _caracal_target_wasm32)
        target_link_libraries(caracal_ms PRIVATE m)
    endif()
endif()

if(BUILD_SHARED_LIBS)
    set(_caracal_shared_pairs "caracal:caracal.map:caracal.exports")
    if(CARACAL_ENABLE_MULTISCALE)
        list(APPEND _caracal_shared_pairs "caracal_ms:caracal_ms.map:caracal_ms.exports")
    endif()
    foreach(_tgt_pair IN LISTS _caracal_shared_pairs)
        string(REPLACE ":" ";" _parts "${_tgt_pair}")
        list(GET _parts 0 _tgt)
        list(GET _parts 1 _map)
        list(GET _parts 2 _exp)
        set_target_properties(${_tgt} PROPERTIES
            VERSION ${PROJECT_VERSION}
            SOVERSION 0
            C_VISIBILITY_PRESET hidden
            CXX_VISIBILITY_PRESET hidden
            VISIBILITY_INLINES_HIDDEN ON
        )
        if(ANDROID OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
            target_link_options(${_tgt} PRIVATE
                "LINKER:--version-script,${CMAKE_CURRENT_SOURCE_DIR}/src/${_map}")
            set_target_properties(${_tgt} PROPERTIES
                LINK_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/${_map}")
        elseif(APPLE)
            target_link_options(${_tgt} PRIVATE
                "LINKER:-exported_symbols_list,${CMAKE_CURRENT_SOURCE_DIR}/src/${_exp}")
            set_target_properties(${_tgt} PROPERTIES
                LINK_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/${_exp}")
        endif()
    endforeach()
endif()

if(CARACAL_BUILD_TESTS AND BUILD_TESTING AND NOT _caracal_target_wasm32)
    if(BUILD_SHARED_LIBS)
        set(_caracal_test_lib caracal_obj)
        set(_caracal_ms_test_lib caracal_ms_obj)
    else()
        set(_caracal_test_lib caracal)
        set(_caracal_ms_test_lib caracal_ms)
    endif()

    add_executable(caracal_tests tests/caracal_tests.cpp tests/caracal_abi.c)
    set_target_properties(caracal_tests PROPERTIES C_STANDARD 99 C_EXTENSIONS OFF)
    target_include_directories(caracal_tests PRIVATE include src)
    target_compile_options(caracal_tests PRIVATE
        -Wall -Wextra -Wpedantic
        $<$<BOOL:${CARACAL_WERROR}>:-Werror>
    )
    target_link_libraries(caracal_tests PRIVATE ${_caracal_test_lib})
    if(UNIX AND NOT APPLE)
        target_link_libraries(caracal_tests PRIVATE m)
    endif()
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_compile_definitions(caracal_tests PRIVATE CARACAL_WRAP)
        target_link_options(caracal_tests PRIVATE
            -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc,--wrap=aligned_alloc)
    endif()
    if(_caracal_target_x86_64 OR _caracal_target_x86_32)
        target_sources(caracal_tests PRIVATE src/caracal/fwht_neon.cpp)
        target_compile_definitions(caracal_tests PRIVATE CARACAL_TEST_LANES)
    endif()
    add_test(NAME caracal_tests COMMAND caracal_tests)

    if(CARACAL_ENABLE_MULTISCALE)
        add_executable(caracal_ms_tests tests/caracal_ms_tests.cpp tests/caracal_ms_abi.c)
        set_target_properties(caracal_ms_tests PROPERTIES C_STANDARD 99 C_EXTENSIONS OFF)
        target_include_directories(caracal_ms_tests PRIVATE include src/caracal_ms)
        target_compile_options(caracal_ms_tests PRIVATE
            -Wall -Wextra -Wpedantic
            $<$<BOOL:${CARACAL_WERROR}>:-Werror>
        )
        target_link_libraries(caracal_ms_tests PRIVATE ${_caracal_ms_test_lib})
        if(UNIX AND NOT APPLE)
            target_link_libraries(caracal_ms_tests PRIVATE m)
        endif()
        if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
            target_compile_definitions(caracal_ms_tests PRIVATE CARACAL_WRAP)
            target_link_options(caracal_ms_tests PRIVATE
                -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc,--wrap=aligned_alloc)
        endif()
        add_test(NAME caracal_ms_tests COMMAND caracal_ms_tests)
    endif()

    if(BUILD_SHARED_LIBS)
        add_executable(caracal_abi_shared tests/caracal_abi.c)
        set_target_properties(caracal_abi_shared PROPERTIES C_STANDARD 99 C_EXTENSIONS OFF)
        target_compile_definitions(caracal_abi_shared PRIVATE CARACAL_ABI_STANDALONE_MAIN)
        target_compile_options(caracal_abi_shared PRIVATE
            -Wall -Wextra -Wpedantic
            $<$<BOOL:${CARACAL_WERROR}>:-Werror>
        )
        target_link_libraries(caracal_abi_shared PRIVATE caracal)
        add_test(NAME caracal_abi_shared COMMAND caracal_abi_shared)

        if(CARACAL_ENABLE_MULTISCALE)
            add_executable(caracal_ms_abi_shared tests/caracal_ms_abi.c)
            set_target_properties(caracal_ms_abi_shared PROPERTIES C_STANDARD 99 C_EXTENSIONS OFF)
            target_compile_definitions(caracal_ms_abi_shared PRIVATE CARACAL_MS_ABI_STANDALONE_MAIN)
            target_compile_options(caracal_ms_abi_shared PRIVATE
                -Wall -Wextra -Wpedantic
                $<$<BOOL:${CARACAL_WERROR}>:-Werror>
            )
            target_link_libraries(caracal_ms_abi_shared PRIVATE caracal_ms)
            add_test(NAME caracal_ms_abi_shared COMMAND caracal_ms_abi_shared)
        endif()
    endif()

    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT CMAKE_CROSSCOMPILING)
        add_test(NAME caracal_archive
            COMMAND python3 -B "${CMAKE_CURRENT_SOURCE_DIR}/tests/audit_caracal.py" $<TARGET_FILE:caracal>)
        if(CARACAL_ENABLE_MULTISCALE)
            add_test(NAME caracal_ms_archive
                COMMAND python3 -B "${CMAKE_CURRENT_SOURCE_DIR}/tests/audit_caracal.py" $<TARGET_FILE:caracal_ms>)
        endif()
    endif()

    find_package(OpenMP QUIET)
    if(OpenMP_CXX_FOUND)
        add_executable(caracal_windows tests/caracal_windows.cpp)
        target_include_directories(caracal_windows PRIVATE include src)
        target_compile_options(caracal_windows PRIVATE
            -Wall -Wextra -Wpedantic
            $<$<BOOL:${CARACAL_WERROR}>:-Werror>
        )
        target_link_libraries(caracal_windows PRIVATE ${_caracal_test_lib} OpenMP::OpenMP_CXX)
        if(UNIX AND NOT APPLE)
            target_link_libraries(caracal_windows PRIVATE m)
        endif()
        add_test(NAME caracal_windows COMMAND caracal_windows)
    endif()
endif()
