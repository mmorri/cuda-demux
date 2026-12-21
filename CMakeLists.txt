cmake_minimum_required(VERSION 3.16...3.18)

find_program(HOST_CXX_14 NAMES g++-14)
if(HOST_CXX_14 AND EXISTS "${HOST_CXX_14}" AND NOT DEFINED CMAKE_CXX_COMPILER)
  set(CMAKE_CXX_COMPILER "${HOST_CXX_14}" CACHE FILEPATH "" FORCE)
  set(CMAKE_CUDA_HOST_COMPILER "${HOST_CXX_14}")
  message(STATUS "Using host C++ compiler and CUDA host compiler: ${HOST_CXX_14}")
endif()

# Set the project default before CUDA initialization so a caller can select a
# single target (e.g. 87 on Jetson Orin) with CMAKE_CUDA_ARCHITECTURES.
if(NOT DEFINED CMAKE_CUDA_ARCHITECTURES)
  if(NOT "$ENV{CUDAARCHS}" STREQUAL "")
    set(CMAKE_CUDA_ARCHITECTURES "$ENV{CUDAARCHS}" CACHE STRING "CUDA architectures")
  elseif(CMAKE_VERSION VERSION_GREATER_EQUAL 3.18)
    set(CMAKE_CUDA_ARCHITECTURES "80;86;87;89" CACHE STRING "CUDA architectures")
  endif()
endif()

project(cuda-demux LANGUAGES CXX CUDA)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CUDA_STANDARD 17)

# Find required packages
find_package(ZLIB REQUIRED)
find_package(OpenMP REQUIRED)

# libdeflate (optional): 2-3x faster than zlib for both the gzip output and
# CBCL inflate, and gzip is the bottleneck once the GPU path is fast. Static
# linking is preferred so the binary gains no extra runtime dependency, which
# matters for the released .deb/.rpm: their dependency lists name only libc,
# libgcc, libstdc++, zlib and libgomp.
option(ENABLE_FETCH_LIBDEFLATE "Download and statically link libdeflate" OFF)

set(HAVE_LIBDEFLATE OFF)
set(LIBDEFLATE_TARGET "")

if(ENABLE_FETCH_LIBDEFLATE)
  include(FetchContent)
  set(LIBDEFLATE_BUILD_SHARED_LIB OFF CACHE BOOL "" FORCE)
  set(LIBDEFLATE_BUILD_GZIP OFF CACHE BOOL "" FORCE)
  set(LIBDEFLATE_BUILD_TESTS OFF CACHE BOOL "" FORCE)
  FetchContent_Declare(
    libdeflate
    GIT_REPOSITORY https://github.com/ebiggers/libdeflate.git
    GIT_TAG 78051988f96dc8d8916310d8b24021f01bd9e102 # v1.23
  )
  FetchContent_MakeAvailable(libdeflate)
  set(LIBDEFLATE_TARGET libdeflate::libdeflate_static)
  set(HAVE_LIBDEFLATE ON)
  message(STATUS "Using libdeflate: fetched v1.23, linked statically")
else()
  # Prefer the static archive over the shared object for the same reason.
  find_path(LIBDEFLATE_INCLUDE_DIR libdeflate.h)
  find_library(LIBDEFLATE_LIBRARY NAMES libdeflate.a deflate)
  if(LIBDEFLATE_INCLUDE_DIR AND LIBDEFLATE_LIBRARY)
    add_library(cuda_demux_libdeflate INTERFACE)
    target_include_directories(cuda_demux_libdeflate INTERFACE ${LIBDEFLATE_INCLUDE_DIR})
    target_link_libraries(cuda_demux_libdeflate INTERFACE ${LIBDEFLATE_LIBRARY})
    set(LIBDEFLATE_TARGET cuda_demux_libdeflate)
    set(HAVE_LIBDEFLATE ON)
    message(STATUS "Using libdeflate: ${LIBDEFLATE_LIBRARY}")
  else()
    message(STATUS "libdeflate not found; gzip output will use zlib. Install "
                   "libdeflate-dev, or configure with -DENABLE_FETCH_LIBDEFLATE=ON.")
  endif()
endif()

# TinyXML2 detection: prefer system package, optional FetchContent
option(ENABLE_FETCH_TINYXML2 "Allow downloading TinyXML2 via FetchContent" OFF)

# Try config package names in common variants. Different distros export
# different target names (TinyXML2::TinyXML2 vs tinyxml2::tinyxml2 vs tinyxml2),
# so probe for the actual target after each find_package call.
set(TINYXML2_TARGET "")
find_package(TinyXML2 QUIET)
find_package(tinyxml2 QUIET)
foreach(_candidate TinyXML2::TinyXML2 tinyxml2::tinyxml2 tinyxml2)
  if(TARGET ${_candidate})
    set(TINYXML2_TARGET ${_candidate})
    break()
  endif()
endforeach()

if(NOT TINYXML2_TARGET)
  if(ENABLE_FETCH_TINYXML2)
    include(FetchContent)
    FetchContent_Declare(
      tinyxml2
      GIT_REPOSITORY https://github.com/leethomason/tinyxml2.git
      GIT_TAG 1dee28e51f9175a31955b9791c74c430fe13dc82 # 9.0.0
    )
    FetchContent_MakeAvailable(tinyxml2)
    set(TINYXML2_TARGET tinyxml2)
  else()
    message(FATAL_ERROR "tinyxml2 not found. Install libtinyxml2-dev or re-run with -DENABLE_FETCH_TINYXML2=ON to fetch.")
  endif()
endif()

# Include directories
include_directories(${PROJECT_SOURCE_DIR}/include)

# CUDA flags
set(CMAKE_CUDA_FLAGS "${CMAKE_CUDA_FLAGS} -allow-unsupported-compiler -Wno-deprecated-gpu-targets")

# Older JetPack distributions ship CMake 3.16, before the architectures
# property existed. Preserve nvcc's default there unless a target is requested.
if(CMAKE_VERSION VERSION_LESS 3.18)
  foreach(arch IN LISTS CMAKE_CUDA_ARCHITECTURES)
    if(NOT arch MATCHES "^[0-9]+$")
      message(FATAL_ERROR "CMake 3.16/3.17 requires numeric CUDA architectures (e.g. 87)")
    endif()
    string(APPEND CMAKE_CUDA_FLAGS " -gencode=arch=compute_${arch},code=sm_${arch}")
  endforeach()
endif()

# The same binary ships in standalone, deb and rpm builds. Embed both optional
# Python helpers so they move with the executable.
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS src/pod5_basecall.py src/split_bam.py)
file(READ "${PROJECT_SOURCE_DIR}/src/split_bam.py" SPLIT_BAM_SCRIPT)
configure_file(src/split_bam.h.in generated/split_bam.h @ONLY)
file(READ "${PROJECT_SOURCE_DIR}/src/pod5_basecall.py" POD5_SCRIPT)
configure_file(src/pod5_script.h.in generated/pod5_script.h @ONLY)

# Ship the compiled kernel inside the binary with the Python worker. A single
# virtual architecture produces PTX that the driver can load on Ampere/Orin.
set(pod5_ptx "${PROJECT_BINARY_DIR}/generated/pod5_traceback.ptx")
set(pod5_ptx_header "${PROJECT_BINARY_DIR}/generated/pod5_traceback.h")
set(pod5_host_flags)
if(CMAKE_CUDA_HOST_COMPILER)
    list(APPEND pod5_host_flags -ccbin "${CMAKE_CUDA_HOST_COMPILER}")
endif()
add_custom_command(OUTPUT "${pod5_ptx}" "${pod5_ptx_header}"
    COMMAND "${CMAKE_CUDA_COMPILER}" ${pod5_host_flags} -allow-unsupported-compiler
            --ptx -std=c++14 -arch=compute_75 "${PROJECT_SOURCE_DIR}/src/pod5_traceback.cu" -o "${pod5_ptx}"
    COMMAND "${CMAKE_COMMAND}" "-DPTX=${pod5_ptx}" "-DHEADER=${pod5_ptx_header}"
            -P "${PROJECT_SOURCE_DIR}/src/embed_pod5_ptx.cmake"
    DEPENDS src/pod5_traceback.cu src/embed_pod5_ptx.cmake
    VERBATIM)

# Add the source files
add_executable(cuda-demux
    "${pod5_ptx_header}"
    src/main.cpp
    src/nanopore.cpp
    src/pod5_input.cpp
    src/nanopore_match.cu
    src/demux.cu
    src/bcl_parser.cpp
    src/bcl_parser_cuda.cu
    src/fastq_writer.cpp
    src/common_adapters.cpp
)

target_include_directories(cuda-demux PRIVATE ${PROJECT_BINARY_DIR}/generated)

# Set CUDA properties
set_target_properties(cuda-demux PROPERTIES
    CUDA_SEPARABLE_COMPILATION ON
)
# nvcc does not forward OpenMP flags to its host compiler by itself; the .cu
# files use OpenMP for host-side staging.
target_compile_options(cuda-demux PRIVATE
    $<$<COMPILE_LANGUAGE:CUDA>:-Xcompiler=${OpenMP_CXX_FLAGS}>
)

# Link libraries
target_link_libraries(cuda-demux
    PRIVATE
    ZLIB::ZLIB
    ${TINYXML2_TARGET}
    OpenMP::OpenMP_CXX
    cudart
)
if(HAVE_LIBDEFLATE)
  target_compile_definitions(cuda-demux PRIVATE CUDA_DEMUX_HAVE_LIBDEFLATE=1)
  target_link_libraries(cuda-demux PRIVATE ${LIBDEFLATE_TARGET})
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(cuda-demux-unit-tests
        tests/test_demux.cpp
        src/fastq_writer.cpp
        src/common_adapters.cpp
    )
    target_include_directories(cuda-demux-unit-tests PRIVATE ${PROJECT_SOURCE_DIR}/include)
    # The tests check with a macro that is not stripped by -DNDEBUG in Release.
    target_compile_definitions(cuda-demux-unit-tests PRIVATE CUDA_DEMUX_TESTS=1)
    target_link_libraries(cuda-demux-unit-tests PRIVATE ZLIB::ZLIB OpenMP::OpenMP_CXX)
    if(HAVE_LIBDEFLATE)
      target_compile_definitions(cuda-demux-unit-tests PRIVATE CUDA_DEMUX_HAVE_LIBDEFLATE=1)
      target_link_libraries(cuda-demux-unit-tests PRIVATE ${LIBDEFLATE_TARGET})
    endif()
    add_test(NAME cuda-demux-unit-tests COMMAND cuda-demux-unit-tests)
    find_package(Python3 QUIET COMPONENTS Interpreter)
    if(Python3_Interpreter_FOUND)
        add_test(NAME bam-metadata COMMAND ${Python3_EXECUTABLE} -I
                 ${PROJECT_SOURCE_DIR}/tests/test_split_bam.py $<TARGET_FILE:cuda-demux>)
        set_tests_properties(bam-metadata PROPERTIES SKIP_RETURN_CODE 77)
        add_test(NAME nanopore-input-validation COMMAND ${Python3_EXECUTABLE}
                 ${PROJECT_SOURCE_DIR}/tests/test_nanopore.py $<TARGET_FILE:cuda-demux> --validate)
        add_test(NAME pod5-decode-cpu COMMAND ${Python3_EXECUTABLE}
                 ${PROJECT_SOURCE_DIR}/tests/check_pod5_decode.py --allow-missing-deps)
        set_tests_properties(pod5-decode-cpu PROPERTIES SKIP_RETURN_CODE 77 ENVIRONMENT "OMP_NUM_THREADS=2")
        add_test(NAME nanopore-gpu COMMAND ${Python3_EXECUTABLE}
                 ${PROJECT_SOURCE_DIR}/tests/test_nanopore.py $<TARGET_FILE:cuda-demux> --allow-no-gpu)
        set_tests_properties(nanopore-gpu PROPERTIES SKIP_RETURN_CODE 77)
    endif()
endif()
