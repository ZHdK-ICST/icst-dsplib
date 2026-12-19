cmake_minimum_required(VERSION 3.16)
project(icst-dsplib VERSION 1.3.2 LANGUAGES CXX)

if(CMAKE_CURRENT_SOURCE_DIR STREQUAL CMAKE_SOURCE_DIR)
    set(ICSTDSP_IS_TOP_LEVEL ON)
else()
    set(ICSTDSP_IS_TOP_LEVEL OFF)
endif()

option(BUILD_SHARED_LIBS "Build shared libraries instead of static libraries" OFF)
option(ICSTDSP_BUILD_EXAMPLES "Build basic C++ example" ${ICSTDSP_IS_TOP_LEVEL})

if(MSVC AND BUILD_SHARED_LIBS)
    message(FATAL_ERROR
        "Shared library builds (BUILD_SHARED_LIBS=ON) are not supported on MSVC "
        "because explicit DLL symbol exports are not defined. "
        "Please configure with -DBUILD_SHARED_LIBS=OFF.")
endif()

if(CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64|i[3-6]86|x86)$")
    set(ICSTDSP_DEFAULT_SSE2 ON)
else()
    set(ICSTDSP_DEFAULT_SSE2 OFF)
endif()
option(ICSTDSP_USE_SSE2 "Enable x86 SSE2 intrinsics" ${ICSTDSP_DEFAULT_SSE2})

add_library(icst_dsp
    src/AudioAnalysis.cpp
    src/AudioFile.cpp
    src/AudioSynth.cpp
    src/BlkDsp.cpp
    src/Neuro.cpp
    src/SpecMath.cpp
    src/fftoourad.cpp
    src/fftoouraf.cpp
)
add_library(icst::dsp ALIAS icst_dsp)

set_target_properties(icst_dsp PROPERTIES POSITION_INDEPENDENT_CODE ON)

target_include_directories(icst_dsp
    PUBLIC
        ${CMAKE_CURRENT_SOURCE_DIR}/src
)
target_compile_features(icst_dsp PUBLIC cxx_std_11)

if(NOT ICSTDSP_USE_SSE2)
    target_compile_definitions(icst_dsp PUBLIC ICSTLIB_NO_SSEOPT)
endif()

if(UNIX)
    find_package(Threads REQUIRED)
    target_link_libraries(icst_dsp PUBLIC Threads::Threads)
endif()

target_compile_options(icst_dsp
    PRIVATE
        $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall;-Wextra>
)

if(ICSTDSP_IS_TOP_LEVEL)
    include(CTest)
    set(ICSTDSP_DEFAULT_TESTS ${BUILD_TESTING})
else()
    set(ICSTDSP_DEFAULT_TESTS OFF)
endif()
option(ICSTDSP_BUILD_TESTS "Build core unit tests" ${ICSTDSP_DEFAULT_TESTS})

if(ICSTDSP_BUILD_EXAMPLES)
    add_executable(icst_dsp_basic_example
        examples/basic/main.cpp
    )
    target_link_libraries(icst_dsp_basic_example PRIVATE icst::dsp)
    target_compile_options(icst_dsp_basic_example
        PRIVATE
            $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall;-Wextra>
    )

    if(BUILD_TESTING)
        add_test(NAME basic_example COMMAND icst_dsp_basic_example)
    endif()
endif()

if(ICSTDSP_BUILD_TESTS)
    add_executable(icst_dsp_core_tests
        tests/test_core.cpp
    )
    target_link_libraries(icst_dsp_core_tests PRIVATE icst::dsp)
    target_compile_features(icst_dsp_core_tests PRIVATE cxx_std_17)
    target_compile_options(icst_dsp_core_tests
        PRIVATE
            $<$<CXX_COMPILER_ID:GNU,Clang,AppleClang>:-Wall;-Wextra>
    )
    if(BUILD_TESTING)
        add_test(NAME core_tests COMMAND icst_dsp_core_tests)
    endif()
endif()
