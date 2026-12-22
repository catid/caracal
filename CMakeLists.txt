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
# supports iOS cross-builds, Apple universal arm64;x86_64, Android NDK, and 32-bit armhf on 64-bit kernels.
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

if(NOT _caracal_apple_universal)
    include(CheckCXXSourceCompiles)
    set(_caracal_saved_try_compile "${CMAKE_TRY_COMPILE_TARGET_TYPE}")
    set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
    check_cxx_source_compiles(
        "#if (!defined(__x86_64__) && !defined(_M_X64)) || defined(__arm64ec__) || defined(_M_ARM64EC)\n#error not x86_64\n#endif\nint caracal_probe;\n"
        _caracal_probe_x86_64)
    check_cxx_source_compiles(
        "#if !defined(__i386__) && !defined(_M_IX86)\n#error not x86_32\n#endif\nint caracal_probe;\n"
        _caracal_probe_x86_32)
    check_cxx_source_compiles(
        "#if !defined(__aarch64__) && !defined(_M_ARM64)\n#error not aarch64\n#endif\nint caracal_probe;\n"
        _caracal_probe_aarch64)
    check_cxx_source_compiles(
        "#if defined(__aarch64__) || defined(_M_ARM64) || !defined(__ARM_NEON)\n#error not arm32 neon\n#endif\nint caracal_probe;\n"
        _caracal_probe_arm_neon)
    set(CMAKE_TRY_COMPILE_TARGET_TYPE "${_caracal_saved_try_compile}")

    if(_caracal_probe_x86_64)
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

add_library(caracal_obj OBJECT
    src/caracal/code.cpp
    src/caracal/detect.cpp
    src/caracal/mesh.cpp
    src/caracal/pose.cpp
    src/caracal/fwht_scalar.cpp
)
set_target_properties(caracal_obj PROPERTIES
    POSITION_INDEPENDENT_CODE ON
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

if(_caracal_apple_universal)
    # Multi-arch Apple universal (e.g. arm64;x86_64): compile all kernel TUs without arch CLI flags;
    # each TU self-selects via target macros and #pragma clang attribute.
    target_sources(caracal_obj PRIVATE
        src/caracal/fwht_avx2.cpp
        src/caracal/fwht_avx512.cpp
        src/caracal/fwht_neon.cpp
    )
elseif(_caracal_target_x86_64)
    target_sources(caracal_obj PRIVATE
        src/caracal/fwht_avx2.cpp
        src/caracal/fwht_avx512.cpp
    )
    set_source_files_properties(src/caracal/fwht_avx2.cpp PROPERTIES COMPILE_OPTIONS "-mavx2")
    set_source_files_properties(src/caracal/fwht_avx512.cpp PROPERTIES COMPILE_OPTIONS "-mavx512bw;-mavx512vl")
elseif(_caracal_target_x86_32)
    target_sources(caracal_obj PRIVATE src/caracal/fwht_avx2.cpp)
    set_source_files_properties(src/caracal/fwht_avx2.cpp PROPERTIES COMPILE_OPTIONS "-mavx2")
elseif(_caracal_target_aarch64)
    target_sources(caracal_obj PRIVATE src/caracal/fwht_neon.cpp)
    if(NOT APPLE)
        target_compile_options(caracal_obj PRIVATE -march=armv8-a)
    endif()
elseif(_caracal_target_arm_neon)
    target_sources(caracal_obj PRIVATE src/caracal/fwht_neon.cpp)
endif()

add_library(caracal $<TARGET_OBJECTS:caracal_obj>)
target_include_directories(caracal PUBLIC include)
if(UNIX AND NOT APPLE)
    target_link_libraries(caracal PRIVATE m)
endif()

if(BUILD_SHARED_LIBS)
    set_target_properties(caracal PROPERTIES
        VERSION ${PROJECT_VERSION}
        SOVERSION 0
        C_VISIBILITY_PRESET hidden
        CXX_VISIBILITY_PRESET hidden
        VISIBILITY_INLINES_HIDDEN ON
    )
    if(ANDROID OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_link_options(caracal PRIVATE
            "LINKER:--version-script,${CMAKE_CURRENT_SOURCE_DIR}/src/caracal.map")
        set_target_properties(caracal PROPERTIES
            LINK_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/caracal.map")
    elseif(APPLE)
        target_link_options(caracal PRIVATE
            "LINKER:-exported_symbols_list,${CMAKE_CURRENT_SOURCE_DIR}/src/caracal.exports")
        set_target_properties(caracal PROPERTIES
            LINK_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/src/caracal.exports")
    endif()
endif()

if(CARACAL_BUILD_TESTS AND BUILD_TESTING)
    if(BUILD_SHARED_LIBS)
        set(_caracal_test_lib caracal_obj)
    else()
        set(_caracal_test_lib caracal)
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
    endif()

    if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT CMAKE_CROSSCOMPILING)
        add_test(NAME caracal_archive
            COMMAND python3 -B "${CMAKE_CURRENT_SOURCE_DIR}/tests/audit_caracal.py" $<TARGET_FILE:caracal>)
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
