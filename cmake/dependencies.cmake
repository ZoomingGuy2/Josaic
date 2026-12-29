include(${CMAKE_CURRENT_LIST_DIR}/CPM.cmake)
include(${CMAKE_CURRENT_LIST_DIR}/dependency_sources.cmake)

foreach(dependency IN LISTS JOSAIC_DEPENDENCIES)
  CPMAddPackage(
    NAME ${dependency}
    VERSION 0.1.0
    URL ${JOSAIC_${dependency}_URL}
    URL_HASH SHA256=${JOSAIC_${dependency}_SHA256}
    DOWNLOAD_ONLY YES
  )
endforeach()

# The solver KLU with 64-bit indices. All other files define the same functions for other types of numbers. The build
# files of the package would add the solver to the installation, but the library contains it already.
set(josaic_solver_sources "")
set(josaic_solver_headers "")
foreach(component config amd btf colamd klu)
  file(GLOB files "${CMakeSuiteSparse_SOURCE_DIR}/${component}/src/*.c")
  list(FILTER files INCLUDE REGEX "(_l|_l[12]|_l_[a-z_]+|_global|_config)[.]c$")
  list(APPEND josaic_solver_sources ${files})
  list(APPEND josaic_solver_headers "${CMakeSuiteSparse_SOURCE_DIR}/${component}/include")
endforeach()
if(NOT josaic_solver_sources)
  message(FATAL_ERROR "No solver sources in ${CMakeSuiteSparse_SOURCE_DIR}")
endif()
add_library(josaic-klu STATIC ${josaic_solver_sources})
target_include_directories(josaic-klu PUBLIC ${josaic_solver_headers})
target_compile_definitions(josaic-klu PRIVATE DLONG)
# Nobody outside sees the solver, so an application can have a KLU of its own.
set_target_properties(josaic-klu PROPERTIES POSITION_INDEPENDENT_CODE ON C_VISIBILITY_PRESET hidden)
if(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_libraries(josaic-klu PUBLIC rt) # clock_gettime before glibc 2.17
endif()
