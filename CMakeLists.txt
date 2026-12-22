cmake_minimum_required(VERSION 3.20)
project(caracal VERSION 0.1.0 LANGUAGES C CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE Release CACHE STRING "Build type" FORCE)
endif()

include(CTest)

add_library(caracal STATIC
    src/caracal/code.cpp
    src/caracal/detect.cpp
    src/caracal/mesh.cpp
    src/caracal/pose.cpp
    src/caracal/fwht_scalar.cpp
)

if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|i.86")
    target_compile_definitions(caracal PRIVATE CARACAL_X86)
    target_sources(caracal PRIVATE src/caracal/fwht_avx2.cpp src/caracal/fwht_avx512.cpp)
    set_source_files_properties(src/caracal/fwht_avx2.cpp PROPERTIES COMPILE_OPTIONS "-mavx2")
    set_source_files_properties(src/caracal/fwht_avx512.cpp PROPERTIES COMPILE_OPTIONS "-mavx512bw;-mavx512vl")
elseif(CMAKE_SYSTEM_PROCESSOR MATCHES "aarch64|arm64")
    target_compile_definitions(caracal PRIVATE CARACAL_ARM)
    target_sources(caracal PRIVATE src/caracal/fwht_neon.cpp)
    set_source_files_properties(src/caracal/fwht_neon.cpp PROPERTIES COMPILE_OPTIONS "-march=armv8-a")
endif()

target_include_directories(caracal PUBLIC include)
target_compile_options(caracal PRIVATE
    -Wall -Wextra -Wpedantic
    $<$<COMPILE_LANGUAGE:CXX>:-fno-exceptions;-fno-rtti>
)

if(BUILD_TESTING)
    add_executable(caracal_tests tests/caracal_tests.cpp tests/caracal_abi.c)
    set_target_properties(caracal_tests PROPERTIES C_STANDARD 99 C_EXTENSIONS OFF)
    target_include_directories(caracal_tests PRIVATE src)
    target_link_libraries(caracal_tests PRIVATE caracal)
    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        target_compile_definitions(caracal_tests PRIVATE CARACAL_WRAP)
        target_link_options(caracal_tests PRIVATE
            -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc,--wrap=aligned_alloc)
    endif()
    if(CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|i.86")
        target_sources(caracal_tests PRIVATE src/caracal/fwht_neon.cpp)
        target_compile_definitions(caracal_tests PRIVATE CARACAL_TEST_LANES)
    endif()
    add_test(NAME caracal_tests COMMAND caracal_tests)

    if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
        add_test(NAME caracal_archive
            COMMAND python3 -B "${CMAKE_CURRENT_SOURCE_DIR}/tests/audit_caracal.py" $<TARGET_FILE:caracal>)
    endif()

    find_package(OpenMP QUIET)
    if(OpenMP_CXX_FOUND)
        add_executable(caracal_windows tests/caracal_windows.cpp)
        target_include_directories(caracal_windows PRIVATE src)
        target_link_libraries(caracal_windows PRIVATE caracal OpenMP::OpenMP_CXX)
        add_test(NAME caracal_windows COMMAND caracal_windows)
    endif()
endif()
