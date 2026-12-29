cmake_minimum_required(VERSION 3.21 FATAL_ERROR)

if(POLICY CMP0091)
  cmake_policy(SET CMP0091 NEW)
  set(CMAKE_POLICY_DEFAULT_CMP0091 NEW)
endif()

project(Josaic VERSION 1.2.1 LANGUAGES C CXX)

# In another project, by add_subdirectory or FetchContent, only the library is built.
option(JOSAIC_BUILD_PROGRAMS "Build the programs josaic and josaic-worker" ${PROJECT_IS_TOP_LEVEL})
option(JOSAIC_INSTALL "Add Josaic to the installation" ${PROJECT_IS_TOP_LEVEL})

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT DEFINED CMAKE_C_STANDARD)
  set(CMAKE_C_STANDARD 11)
endif()
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_POSITION_INDEPENDENT_CODE ON)

option(SLU "Retired SuperLU selection (ON is unsupported)" OFF)
if(SLU)
  message(FATAL_ERROR "SuperLU backend has been retired. KLU is the supported solver; remove -DSLU=ON.")
endif()
option(USING_OPENMP "Retired parallel-processing placeholder (ON is unsupported)" OFF)
if(USING_OPENMP)
  message(FATAL_ERROR "The legacy OpenMP option is unsupported. Independent block workers are automatic; remove -DUSING_OPENMP=ON.")
endif()
option(BUILD_SHARED_LIBS "Build a shared library (it contains the solver KLU)" OFF)
option(MAKING_STATIC_BUILD "Build Josaic to be as static as possible" OFF)
if(MAKING_STATIC_BUILD)
  if(BUILD_SHARED_LIBS)
    message(FATAL_ERROR "BUILD_SHARED_LIBS and MAKING_STATIC_BUILD are mutually exclusive.")
  endif()
  set(BUILD_SHARED_LIBS OFF)
  if(MSVC)
    if(CMAKE_VERSION VERSION_LESS 3.15)
      message(FATAL_ERROR "Static Windows runtimes require CMake 3.15 or newer")
    endif()
    set(CMAKE_MSVC_RUNTIME_LIBRARY "MultiThreaded$<$<CONFIG:Debug>:Debug>")
  endif()
endif()

include(${PROJECT_SOURCE_DIR}/cmake/verification.cmake)
# Either form of the library contains KLU. The legacy wrappers do
# not implement portable shared solver libraries (duplicate DLONG symbols).
set(josaic_build_shared "${BUILD_SHARED_LIBS}")
set(BUILD_SHARED_LIBS OFF)
include(${PROJECT_SOURCE_DIR}/cmake/dependencies.cmake)
set(BUILD_SHARED_LIBS "${josaic_build_shared}")
set(josaic_solver_parts config amd btf colamd klu)
# Nobody outside sees the solver, so an application can have a KLU of its own.
set_target_properties(${josaic_solver_parts} PROPERTIES POSITION_INDEPENDENT_CODE ON C_VISIBILITY_PRESET hidden)
include(${PROJECT_SOURCE_DIR}/cmake/make_static_target.cmake)
include(${PROJECT_SOURCE_DIR}/cmake/warnings.cmake)
include(${PROJECT_SOURCE_DIR}/cmake/commit_hash.cmake)

set(JOSAIC_VERSION_LABEL "${PROJECT_VERSION}" CACHE STRING "Displayed release version label")
add_definitions(-DVERSION="${JOSAIC_VERSION_LABEL}")
if(MSVC)
  add_definitions(-D_CRT_SECURE_NO_WARNINGS)
  # Packets of four doubles are aligned to 32 bytes. Their library asks for a confirmation before it sorts such records.
  add_definitions(-D_ENABLE_EXTENDED_ALIGNED_STORAGE)
endif()
# Default to release
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

# The engine
# ----------
# Everything but the interface. The programs and the tests use it directly; it is not installed.

add_library(
  josaic-engine STATIC
  src/Capacitor.cpp
  src/CCCS.cpp
  src/CCVS.cpp
  src/CurrentSource.cpp
  src/DrivenInductors.cpp
  src/DomainNetwork.cpp
  src/DomainPlan.cpp
  src/DomainRuntime.cpp
  src/CompactDevices.cpp
  src/BlockRuntime.cpp
  src/NodalReduction.cpp
  src/SymmetricSolve.cpp
  src/VectorMath.cpp
  src/NumericChecks.cpp
  src/Errors.cpp
  src/Function.cpp
  src/Inductor.cpp
  src/InitialState.cpp
  src/Input.cpp
  src/JJ.cpp
  src/LineLoss.cpp
  src/Matrix.cpp
  src/FileNames.cpp
  src/Misc.cpp
  src/Model.cpp
  src/Netlist.cpp
  src/NonlinearInductor.cpp
  src/Output.cpp
  src/Parameters.cpp
  src/PhaseSource.cpp
  src/RelevantTrace.cpp
  src/Resistor.cpp
  src/Rng.cpp
  src/Simulation.cpp
  src/Transient.cpp
  src/TransmissionLine.cpp
  src/Tunnel.cpp
  src/TunnelNoise.cpp
  src/VCCS.cpp
  src/VCVS.cpp
  src/VoltageSource.cpp
  src/Noise.cpp
  src/NoiseAdvice.cpp
  src/Spread.cpp
  src/IV.cpp)

target_include_directories(josaic-engine PUBLIC ${PROJECT_SOURCE_DIR}/src)
target_link_libraries(josaic-engine PUBLIC suitesparse::klu)
target_compile_features(josaic-engine PUBLIC cxx_std_17)
set_target_properties(josaic-engine PROPERTIES POSITION_INDEPENDENT_CODE ON CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON)
make_target_static(josaic-engine)
target_add_warnings(josaic-engine)
josaic_instrument_target(josaic-engine)

# The library
# -----------
# The engine and its solver are part of the file, so an application needs one library and one header. The target of the
# program has another name, because both are called josaic.

set(josaic_parts $<TARGET_OBJECTS:josaic-engine>)
foreach(component IN LISTS josaic_solver_parts)
  # With 64-bit indices, as the engine uses them. All other files of the solver define the same functions once more.
  list(APPEND josaic_parts "$<FILTER:$<TARGET_OBJECTS:${component}>,INCLUDE,(_l|_l[12]|_l_[a-z_]+|_global|_config)[.](c|o)>")
endforeach()
add_library(josaic src/Library.cpp ${josaic_parts})
add_library(josaic::josaic ALIAS josaic)
target_include_directories(
  josaic PUBLIC $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include> $<INSTALL_INTERFACE:include>
         PRIVATE ${PROJECT_SOURCE_DIR}/src)
foreach(component IN LISTS josaic_solver_parts)
  target_include_directories(josaic PRIVATE $<TARGET_PROPERTY:${component},INTERFACE_INCLUDE_DIRECTORIES>)
endforeach()
target_compile_features(josaic PUBLIC cxx_std_17)
set_target_properties(josaic PROPERTIES POSITION_INDEPENDENT_CODE ON CXX_VISIBILITY_PRESET hidden VISIBILITY_INLINES_HIDDEN ON)
if(BUILD_SHARED_LIBS)
  target_compile_definitions(josaic PUBLIC JOSAIC_SHARED PRIVATE JOSAIC_BUILDING)
  # The library belongs to the interface alone: new functions keep the number, changed ones need the next.
  set(JOSAIC_ABI_VERSION 16)
  set_target_properties(josaic PROPERTIES VERSION ${JOSAIC_ABI_VERSION}.0.0 SOVERSION ${JOSAIC_ABI_VERSION})
endif()
make_target_static(josaic)
target_add_warnings(josaic)
josaic_instrument_target(josaic)

# What the engine needs from the system
# -------------------------------------

set(THREADS_PREFER_PTHREAD_FLAG ON)
find_package(Threads REQUIRED)
set(josaic_system_libraries Threads::Threads)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  list(APPEND josaic_system_libraries rt) # clock_gettime before glibc 2.17
endif()
if(NOT MSVC AND NOT APPLE)
  include(CheckCXXSourceCompiles)
  include(CMakePushCheckState)
  cmake_push_check_state(RESET)
  set(filesystem_probe "#include <filesystem>\nint main() { return std::filesystem::exists(\".\") ? 0 : 1; }")
  check_cxx_source_compiles("${filesystem_probe}" JOSAIC_FILESYSTEM_IN_STDLIB)
  if(NOT JOSAIC_FILESYSTEM_IN_STDLIB)
    set(CMAKE_REQUIRED_LIBRARIES stdc++fs)
    check_cxx_source_compiles("${filesystem_probe}" JOSAIC_FILESYSTEM_WITH_STDCXXFS)
    if(NOT JOSAIC_FILESYSTEM_WITH_STDCXXFS)
      message(FATAL_ERROR "C++17 filesystem support could not be linked with this toolchain.")
    endif()
    # The header of the library uses paths, so applications need it as well.
    target_link_libraries(josaic PUBLIC stdc++fs)
    list(APPEND josaic_system_libraries stdc++fs)
  endif()
  cmake_pop_check_state()
endif()

# Use the system vector-math ABI only where the compiler, library and CPU
# dispatch support it. Other platforms keep the scalar implementation.
include(CheckCXXSourceCompiles)
include(CMakePushCheckState)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang"
   AND CMAKE_SYSTEM_PROCESSOR MATCHES "x86_64|AMD64|amd64")
  cmake_push_check_state(RESET)
  set(CMAKE_REQUIRED_LIBRARIES mvec)
  check_cxx_source_compiles("#include <immintrin.h>
extern \"C\" __m256d _ZGVdN4v_sin(__m256d);
__attribute__((target(\"avx2\"))) int probe() { volatile double x=.1; __m256d y=_ZGVdN4v_sin(_mm256_set1_pd(x)); return _mm256_movemask_pd(y); }
int main() { return probe(); }" JOSAIC_HAVE_VECTOR_SINE)
  cmake_pop_check_state()
  if(JOSAIC_HAVE_VECTOR_SINE)
    target_compile_definitions(josaic-engine PRIVATE JOSAIC_HAVE_VECTOR_SINE)
    list(APPEND josaic_system_libraries mvec)
  endif()
endif()
target_link_libraries(josaic-engine PUBLIC ${josaic_system_libraries})
target_link_libraries(josaic PRIVATE ${josaic_system_libraries})

if(JOSAIC_BUILD_PROGRAMS)
# The programs
# ------------

# Where a * b + c must round the same way on every processor.
set(josaic_no_contraction "")
if(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
  set(josaic_no_contraction -ffp-contract=off)
  if(CMAKE_CXX_COMPILER_FRONTEND_VARIANT STREQUAL "MSVC")
    set(josaic_no_contraction /clang:-ffp-contract=off)
  endif()
endif()

add_executable(josaic-program src/main.cpp src/CliOptions.cpp src/Verbose.cpp)
# Other files that belong to the program must not have the name of those of the library.
set_target_properties(josaic-program PROPERTIES OUTPUT_NAME josaic PDB_NAME josaic-program)
target_link_libraries(josaic-program PRIVATE josaic-engine)
make_target_static(josaic-program)
target_add_warnings(josaic-program)
josaic_instrument_target(josaic-program)

add_executable(josaic-worker src/worker.cpp src/PhaseEvents.cpp)
target_link_libraries(josaic-worker PRIVATE josaic-engine)
make_target_static(josaic-worker)
target_compile_options(josaic-worker PRIVATE ${josaic_no_contraction})
josaic_instrument_target(josaic-worker)

add_executable(phase-events-probe test/phase_events_probe.cpp src/PhaseEvents.cpp)
target_include_directories(phase-events-probe PRIVATE src)
target_compile_options(phase-events-probe PRIVATE ${josaic_no_contraction})

# Default allocator: jemalloc reduces setup/allocation overhead for large
# netlists. The CLI and worker set a short dirty-page decay and zero muzzy decay
# so freed pages are returned promptly instead of inflating peak RSS. Set OFF
# to use the system allocator.
option(JOSAIC_USE_JEMALLOC "Link jemalloc when available" ON)
# Release packaging sets this for the Linux shared-library bundle. The CLI and
# worker then resolve libjemalloc.so.2 from ../lib relative to their executable.
option(JOSAIC_BUNDLE_JEMALLOC "Resolve bundled jemalloc from ../lib" OFF)
set(JOSAIC_JEMALLOC_RUNTIME_LIBRARY "" CACHE FILEPATH "Bundled jemalloc runtime library to install")
if(JOSAIC_USE_JEMALLOC)
  find_library(JEMALLOC_LIBRARY NAMES jemalloc)
  if(JEMALLOC_LIBRARY)
    target_link_libraries(josaic-program PRIVATE ${JEMALLOC_LIBRARY})
    target_link_libraries(josaic-worker PRIVATE ${JEMALLOC_LIBRARY})
    target_compile_definitions(josaic-program PRIVATE JOSAIC_HAS_JEMALLOC=1)
    target_compile_definitions(josaic-worker PRIVATE JOSAIC_HAS_JEMALLOC=1)
    target_sources(josaic-program PRIVATE src/JemallocConf.cpp)
    target_sources(josaic-worker PRIVATE src/JemallocConf.cpp)
    if(JOSAIC_BUNDLE_JEMALLOC AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
      set_target_properties(josaic-program PROPERTIES INSTALL_RPATH "$ORIGIN/../lib")
      set_target_properties(josaic-worker PROPERTIES INSTALL_RPATH "$ORIGIN/../lib")
      if(JOSAIC_JEMALLOC_RUNTIME_LIBRARY)
        install(FILES "${JOSAIC_JEMALLOC_RUNTIME_LIBRARY}" DESTINATION lib)
      endif()
    endif()
  else()
    message(WARNING "JOSAIC_USE_JEMALLOC is ON but libjemalloc was not found; using the system allocator")
  endif()
endif()

endif() # JOSAIC_BUILD_PROGRAMS

# Testing
# -------

if(PROJECT_IS_TOP_LEVEL)

# Neccesary includes
include(CTest)
include(${PROJECT_SOURCE_DIR}/cmake/integration_test.cmake)

# Enable testing
enable_testing()

# Add tests
add_subdirectory(test)
endif()

# Install
# -------

if(JOSAIC_INSTALL)
  include(GNUInstallDirs)
  install(FILES include/josaic/josaic.hpp DESTINATION "${CMAKE_INSTALL_INCLUDEDIR}/josaic")
  install(FILES LICENSE README.md CHANGELOG.md DESTINATION .)
  install(DIRECTORY docs/ DESTINATION docs PATTERN "context" EXCLUDE)

  install(
    TARGETS josaic
    EXPORT josaic-targets
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  if(JOSAIC_BUILD_PROGRAMS)
    install(TARGETS josaic-program josaic-worker RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
  endif()

  install(
    EXPORT josaic-targets
    NAMESPACE josaic::
    DESTINATION share/josaic)

  include(CMakePackageConfigHelpers)
  configure_package_config_file(cmake/josaic-config.cmake.in "${CMAKE_CURRENT_BINARY_DIR}/josaic-config.cmake" INSTALL_DESTINATION share/josaic)
  write_basic_package_version_file("${CMAKE_CURRENT_BINARY_DIR}/josaic-config-version.cmake" VERSION ${PROJECT_VERSION} COMPATIBILITY SameMajorVersion)
  install(FILES "${CMAKE_CURRENT_BINARY_DIR}/josaic-config.cmake" "${CMAKE_CURRENT_BINARY_DIR}/josaic-config-version.cmake" DESTINATION share/josaic)
endif()
