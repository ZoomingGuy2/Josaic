if(NOT TEST_SOURCE_DIR OR NOT TEST_BINARY_DIR)
  message(FATAL_ERROR "Build-option checks require source and build directories")
endif()
set(arguments -S "${TEST_SOURCE_DIR}"
              -G "${TEST_GENERATOR}"
              "-DCMAKE_C_COMPILER=${TEST_C_COMPILER}"
              "-DCMAKE_CXX_COMPILER=${TEST_CXX_COMPILER}"
              "-DFETCHCONTENT_SOURCE_DIR_CMAKESUITESPARSE=${TEST_SUITESPARSE_SOURCE}")
if(TEST_PLATFORM)
  list(APPEND arguments -A "${TEST_PLATFORM}")
endif()

foreach(option IN ITEMS SLU USING_OPENMP STATIC_SHARED_CONFLICT)
  set(option_flags "-D${option}=ON")
  if(option STREQUAL "SLU")
    set(diagnostic "SuperLU backend has been retired")
  elseif(option STREQUAL "USING_OPENMP")
    set(diagnostic "The legacy OpenMP option is unsupported")
  else()
    set(diagnostic "BUILD_SHARED_LIBS and MAKING_STATIC_BUILD are mutually exclusive")
    set(option_flags -DBUILD_SHARED_LIBS=ON -DMAKING_STATIC_BUILD=ON)
  endif()
  execute_process(COMMAND "${CMAKE_COMMAND}" ${arguments}
                  -B "${TEST_BINARY_DIR}/rejected-options/${option}" ${option_flags}
                  RESULT_VARIABLE result OUTPUT_VARIABLE output ERROR_VARIABLE error
                  TIMEOUT 45)
  file(MAKE_DIRECTORY "${TEST_BINARY_DIR}/rejected-options")
  file(WRITE "${TEST_BINARY_DIR}/rejected-options/${option}.log" "${output}\n${error}")
  if(result EQUAL 0 OR NOT "${output}\n${error}" MATCHES "${diagnostic}")
    message(FATAL_ERROR "${option}=ON was not explicitly rejected (${result}):\n${output}\n${error}")
  endif()
endforeach()
