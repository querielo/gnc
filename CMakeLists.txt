cmake_minimum_required(VERSION 3.16)
if(POLICY CMP0135)
    cmake_policy(SET CMP0135 NEW)
endif()
project(gnc VERSION 1.0.0 LANGUAGES C CXX)

include(GNUInstallDirs)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

option(GNC_NATIVE_OPT "Enable -march=native optimizations" ON)
option(GNC_SIMD "Enable optional SIMD kernels (AVX2/SSE2/ARM NEON)" ON)
option(GNC_BUILD_SHARED "Build libgnc shared library (C ABI for pygnc)" ON)
option(GNC_FETCH_DEPS "Download and statically build zlib and zstd via FetchContent if not found" OFF)

find_package(Threads REQUIRED)

# --- ZLIB discovery (system / vcpkg / optional FetchContent) ---
set(GNC_ZLIB_TARGET "")
set(GNC_ZLIB_INCLUDE_DIRS "")
find_package(ZLIB QUIET)
if(ZLIB_FOUND)
    set(GNC_ZLIB_TARGET ZLIB::ZLIB)
elseif(GNC_FETCH_DEPS)
    include(FetchContent)
    set(CMAKE_POLICY_VERSION_MINIMUM 3.5 CACHE STRING "" FORCE)
    set(ZLIB_BUILD_EXAMPLES OFF CACHE BOOL "" FORCE)
    set(SKIP_INSTALL_ALL ON CACHE BOOL "" FORCE)
    FetchContent_Declare(
        gnc_zlib
        URL https://github.com/madler/zlib/releases/download/v1.3.1/zlib-1.3.1.tar.gz
        URL_HASH SHA256=9a93b2b7dfdac77ceba5a558a580e74667dd6fede4585b91eefb60f03b72df23
    )
    FetchContent_MakeAvailable(gnc_zlib)
    set(GNC_ZLIB_TARGET zlibstatic)
    set(GNC_ZLIB_INCLUDE_DIRS "${gnc_zlib_SOURCE_DIR}" "${gnc_zlib_BINARY_DIR}")
else()
    message(FATAL_ERROR "zlib development library not found. Install zlib1g-dev / zlib (vcpkg/conda), or pass -DGNC_FETCH_DEPS=ON.")
endif()

# --- ZSTD discovery (CMake config / pkg-config / manual / optional FetchContent) ---
set(GNC_ZSTD_TARGET "")
set(GNC_ZSTD_INCLUDE_DIRS "")
find_package(zstd CONFIG QUIET)
if(TARGET zstd::libzstd_static)
    set(GNC_ZSTD_TARGET zstd::libzstd_static)
elseif(TARGET zstd::libzstd_shared)
    set(GNC_ZSTD_TARGET zstd::libzstd_shared)
endif()

if(NOT GNC_ZSTD_TARGET)
    find_package(PkgConfig QUIET)
    if(PkgConfig_FOUND)
        pkg_check_modules(ZSTD IMPORTED_TARGET libzstd)
        if(TARGET PkgConfig::ZSTD)
            set(GNC_ZSTD_TARGET PkgConfig::ZSTD)
        endif()
    endif()
endif()

if(NOT GNC_ZSTD_TARGET)
    find_path(ZSTD_INCLUDE_DIR zstd.h)
    find_library(ZSTD_LIBRARY NAMES zstd libzstd zstd_static)
    if(ZSTD_INCLUDE_DIR AND ZSTD_LIBRARY)
        set(GNC_ZSTD_TARGET "${ZSTD_LIBRARY}")
        set(GNC_ZSTD_INCLUDE_DIRS "${ZSTD_INCLUDE_DIR}")
    elseif(GNC_FETCH_DEPS)
        include(FetchContent)
        set(CMAKE_POLICY_VERSION_MINIMUM 3.5 CACHE STRING "" FORCE)
        set(ZSTD_BUILD_PROGRAMS OFF CACHE BOOL "" FORCE)
        set(ZSTD_BUILD_TESTS OFF CACHE BOOL "" FORCE)
        set(ZSTD_BUILD_SHARED OFF CACHE BOOL "" FORCE)
        set(ZSTD_BUILD_STATIC ON CACHE BOOL "" FORCE)
        set(ZSTD_LEGACY_SUPPORT OFF CACHE BOOL "" FORCE)
        FetchContent_Declare(
            gnc_zstd
            URL https://github.com/facebook/zstd/releases/download/v1.5.7/zstd-1.5.7.tar.gz
            URL_HASH SHA256=eb33e51f49a15e023950cd7825ca74a4a2b43db8354825ac24fc1b7ee09e6fa3
            SOURCE_SUBDIR build/cmake
        )
        FetchContent_MakeAvailable(gnc_zstd)
        set(GNC_ZSTD_TARGET libzstd_static)
        set(GNC_ZSTD_INCLUDE_DIRS "${gnc_zstd_SOURCE_DIR}/lib")
    else()
        message(FATAL_ERROR "libzstd development headers/library not found. Install libzstd-dev / zstd (Homebrew/vcpkg/conda), or pass -DGNC_FETCH_DEPS=ON.")
    endif()
endif()

add_executable(gnc src/gnc.cpp)
set(GNC_TARGETS gnc)

if(GNC_BUILD_SHARED)
    add_library(libgnc SHARED src/gnc.cpp)
    set_target_properties(libgnc PROPERTIES
        OUTPUT_NAME gnc
        PDB_NAME libgnc
        VERSION ${PROJECT_VERSION}
        SOVERSION 1
    )
    target_compile_definitions(libgnc PRIVATE GNC_BUILD_LIB)
    target_include_directories(libgnc PUBLIC
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
    )
    list(APPEND GNC_TARGETS libgnc)
endif()

foreach(tgt IN LISTS GNC_TARGETS)
    if(GNC_ZLIB_INCLUDE_DIRS)
        target_include_directories(${tgt} PRIVATE ${GNC_ZLIB_INCLUDE_DIRS})
    endif()
    if(GNC_ZSTD_INCLUDE_DIRS)
        target_include_directories(${tgt} PRIVATE ${GNC_ZSTD_INCLUDE_DIRS})
    endif()
    # Some distributions build their static zstd without position-independent code.
    if(tgt STREQUAL "libgnc" AND TARGET zstd::libzstd_shared AND NOT WIN32)
        target_link_libraries(${tgt} PRIVATE zstd::libzstd_shared)
    else()
        target_link_libraries(${tgt} PRIVATE ${GNC_ZSTD_TARGET})
    endif()
    target_link_libraries(${tgt} PRIVATE ${GNC_ZLIB_TARGET} Threads::Threads)
    if(GNC_SIMD)
        target_compile_definitions(${tgt} PRIVATE GNC_ENABLE_SIMD=1)
    endif()

    if(MSVC)
        target_compile_definitions(${tgt} PRIVATE _CRT_SECURE_NO_WARNINGS NOMINMAX)
        target_compile_options(${tgt} PRIVATE /O2 /W3 /utf-8 /EHsc)
    else()
        target_compile_options(${tgt} PRIVATE -O3 -Wall -Wextra -Wno-unused-function)
        if(GNC_NATIVE_OPT)
            target_compile_options(${tgt} PRIVATE -march=native)
        endif()
    endif()
endforeach()

install(TARGETS gnc RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(FILES completions/gnc.bash DESTINATION ${CMAKE_INSTALL_DATADIR}/bash-completion/completions RENAME gnc)
if(GNC_BUILD_SHARED)
    install(TARGETS libgnc
        LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
        ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
        RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR}
    )
    install(FILES include/gnc.h DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})
    file(RELATIVE_PATH GNC_PC_PREFIX "${CMAKE_INSTALL_FULL_LIBDIR}/pkgconfig" "${CMAKE_INSTALL_PREFIX}")
    configure_file(packaging/gnc.pc.in ${CMAKE_CURRENT_BINARY_DIR}/gnc.pc @ONLY)
    install(FILES ${CMAKE_CURRENT_BINARY_DIR}/gnc.pc DESTINATION ${CMAKE_INSTALL_LIBDIR}/pkgconfig)
endif()

enable_testing()
find_package(Python3 COMPONENTS Interpreter QUIET)
if(Python3_FOUND)
    add_test(
        NAME gnc_lossless_and_compressed_ops
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_gnc.py --bin $<TARGET_FILE:gnc>
    )
    add_test(
        NAME gnc_exhaustive_fuzz_and_corruption
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_exhaustive.py --bin $<TARGET_FILE:gnc> --fuzz-trials 30
    )
    add_test(
        NAME gnc_carrier_sketch_oracle
        COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_carrier_sketch.py --bin $<TARGET_FILE:gnc>
    )
    add_test(NAME gnc_zero_decode COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_zero_decode.py --bin $<TARGET_FILE:gnc>)
    add_test(NAME gnc_pack COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_pack.py --bin $<TARGET_FILE:gnc>)
    add_test(NAME gnc_stream COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_stream.py --bin $<TARGET_FILE:gnc>)
    add_test(NAME gnc_anchor_projection COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_anchor_projection.py --bin $<TARGET_FILE:gnc>)
    add_test(NAME gnc_mixer_quantization COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_mixer_quantization.py)
    add_test(NAME gnc_referee_adversarial COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_referee_adversarial.py --bin $<TARGET_FILE:gnc>)
    add_test(NAME gnc_attack_oracle COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_attack_oracle.py --bin $<TARGET_FILE:gnc>)
    add_test(NAME gnc_strengthening_oracle COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_strengthening_oracle.py --bin $<TARGET_FILE:gnc>)
    add_test(NAME gnc_biological_contract COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_biological_contract.py --bin $<TARGET_FILE:gnc>)
    if(GNC_BUILD_SHARED)
        add_test(NAME gnc_integration COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_integration.py
                 --bin $<TARGET_FILE:gnc> --lib $<TARGET_FILE:libgnc>)
        add_test(
            NAME gnc_c_abi_and_pygnc
            COMMAND ${Python3_EXECUTABLE} ${CMAKE_SOURCE_DIR}/tests/test_pygnc.py --lib $<TARGET_FILE:libgnc>
        )
    endif()
endif()
