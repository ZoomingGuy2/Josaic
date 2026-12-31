# Commad line options

#add_integration_test(
#  NAME output_after_cir
#  CIR basic_jtl.cir
#  OUT basic_jtl.csv
#  OVERWRITE_ARGS basic_jtl.cir -o basic_jtl.csv
#)

# Tests

add_integration_test(
  NAME test_capacitor
  CIR comp/capacitor.cir
)

add_integration_test(
  NAME test_cccs
  CIR comp/cccs.cir
)

add_integration_test(
  NAME test_ccvs
  CIR comp/ccvs.cir
)

add_integration_test(
  NAME test_inductor
  CIR comp/inductor.cir
)

add_integration_test(
  NAME test_jj
  CIR comp/jj.cir
)

add_integration_test(
  NAME test_ps
  CIR comp/ps.cir
)

add_integration_test(
  NAME test_resistor
  CIR comp/resistor.cir
)

add_integration_test(
  NAME test_tx
  CIR comp/tx.cir
)

add_integration_test(
  NAME test_vccs
  CIR comp/vccs.cir
)

add_integration_test(
  NAME test_vcvs
  CIR comp/vcvs.cir
)

add_integration_test(
  NAME test_vs
  CIR comp/vs.cir
)

add_integration_test(
  NAME ex_dcsfq_jtl_sink
  CIR ex_dcsfq_jtl_sink.cir
  OUT ex_dcsfq_jtl_sink.csv
)

add_integration_test(
  NAME ex_gen_pp_ipht
  CIR ex_gen_pp_ipht.cir
  OUT ex_gen_pp_ipht.csv
)

add_integration_test(
  NAME ex_jtl_basic
  CIR ex_jtl_basic.cir
  OUT ex_jtl_basic.csv
)

add_integration_test(
  NAME ex_jtl_string
  CIR ex_jtl_string.cir
  OUT ex_jtl_string.csv
)

add_integration_test(
  NAME ex_ksa4bit
  CIR ex_ksa4bit.cir
  OUT ex_ksa4bit.csv
)

add_integration_test(
  NAME ex_mitll_dff_wr
  CIR ex_mitll_dff_wr.cir
  OUT ex_mitll_dff_wr.csv
)

add_integration_test(
  NAME ex_mitll_xor
  CIR ex_mitll_xor_wr.cir
  OUT ex_mitll_xor_wr.csv
)

add_integration_test(
  NAME test_param_nest
  CIR param/test_param_nest.cir
)

add_integration_test(
  NAME test_param_undef
  CIR param/test_param_undef.cir
  WILL_FAIL
)

add_integration_test(
  NAME test_line_cont
  CIR syntax/test_line_cont.cir
)

add_integration_test(
  NAME test_line_comment
  CIR syntax/test_line_comment.cir
)

add_integration_test(
  NAME test_output
  CIR syntax/test_output.cir
)

if(BUILD_TESTING)
  add_executable(josaic-library-regression library_regression.cpp ${PROJECT_SOURCE_DIR}/src/CliOptions.cpp)
  target_link_libraries(josaic-library-regression PRIVATE josaic-engine)
  josaic_instrument_target(josaic-library-regression)
  add_test(NAME regression::library COMMAND josaic-library-regression)
  set_tests_properties(regression::library PROPERTIES TIMEOUT 30)
  # Exercise the public library and a separate example application.
  add_executable(josaic-interface-regression interface_regression.cpp)
  target_link_libraries(josaic-interface-regression PRIVATE josaic Threads::Threads)
  josaic_instrument_target(josaic-interface-regression)
  add_test(NAME regression::interface COMMAND josaic-interface-regression)
  set_tests_properties(regression::interface PROPERTIES TIMEOUT 90)
  add_executable(josaic-optimizer-example ${PROJECT_SOURCE_DIR}/examples/optimizer/main.cpp)
  target_link_libraries(josaic-optimizer-example PRIVATE josaic)
  josaic_instrument_target(josaic-optimizer-example)
  add_test(NAME regression::optimizer_example COMMAND josaic-optimizer-example)
  set_tests_properties(regression::optimizer_example PROPERTIES TIMEOUT 30 PASS_REGULAR_EXPRESSION "  pass")
  add_executable(josaic-optimizer-timing optimizer_timing.cpp)
  target_compile_features(josaic-optimizer-timing PRIVATE cxx_std_17)
  josaic_instrument_target(josaic-optimizer-timing)
  add_test(NAME regression::optimizer_timing COMMAND josaic-optimizer-timing)
  add_test(NAME regression::build_options
    COMMAND ${CMAKE_COMMAND}
      "-DTEST_SOURCE_DIR=${PROJECT_SOURCE_DIR}"
      "-DTEST_BINARY_DIR=${PROJECT_BINARY_DIR}"
      "-DTEST_GENERATOR=${CMAKE_GENERATOR}"
      "-DTEST_PLATFORM=${CMAKE_GENERATOR_PLATFORM}"
      "-DTEST_C_COMPILER=${CMAKE_C_COMPILER}"
      "-DTEST_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
      "-DTEST_SUITESPARSE_SOURCE=${CMakeSuiteSparse_SOURCE_DIR}"
      -P "${PROJECT_SOURCE_DIR}/cmake/test_rejected_options.cmake")
  set_tests_properties(regression::build_options PROPERTIES TIMEOUT 210)
  add_executable(josaic-function-regression function_regression.cpp)
  target_link_libraries(josaic-function-regression PRIVATE josaic-engine)
  josaic_instrument_target(josaic-function-regression)
  add_test(NAME regression::functions COMMAND josaic-function-regression)
  set_tests_properties(regression::functions PROPERTIES TIMEOUT 30)
  add_executable(josaic-number-text-regression number_text_regression.cpp)
  target_compile_features(josaic-number-text-regression PRIVATE cxx_std_17)
  target_include_directories(josaic-number-text-regression PRIVATE ${PROJECT_SOURCE_DIR}/src)
  josaic_instrument_target(josaic-number-text-regression)
  add_test(NAME regression::number_text COMMAND josaic-number-text-regression)
  set_tests_properties(regression::number_text PROPERTIES TIMEOUT 30)
  add_executable(josaic-noise-regression noise_regression.cpp)
  josaic_instrument_target(josaic-noise-regression)
  target_link_libraries(josaic-noise-regression PRIVATE josaic-engine)
  add_test(NAME regression::noise COMMAND josaic-noise-regression)
  set_tests_properties(regression::noise PROPERTIES TIMEOUT 90)
  add_executable(josaic-tunnel-regression tunnel_regression.cpp)
  target_link_libraries(josaic-tunnel-regression PRIVATE josaic-engine)
  josaic_instrument_target(josaic-tunnel-regression)
  add_test(NAME regression::tunnel_theory COMMAND josaic-tunnel-regression theory)
  add_test(NAME regression::tunnel_noise COMMAND josaic-tunnel-regression noise)
  add_test(NAME regression::tunnel_solvers COMMAND josaic-tunnel-regression solvers)
  set_tests_properties(regression::tunnel_theory regression::tunnel_noise regression::tunnel_solvers PROPERTIES TIMEOUT 90)
  add_executable(josaic-line-loss-regression line_loss_regression.cpp)
  target_link_libraries(josaic-line-loss-regression PRIVATE josaic-engine)
  josaic_instrument_target(josaic-line-loss-regression)
  add_test(NAME regression::line_loss_theory COMMAND josaic-line-loss-regression theory)
  add_test(NAME regression::line_loss_noise COMMAND josaic-line-loss-regression noise)
  add_test(NAME regression::line_loss_solvers COMMAND josaic-line-loss-regression solvers)
  set_tests_properties(regression::line_loss_theory regression::line_loss_noise regression::line_loss_solvers PROPERTIES TIMEOUT 90)
  add_executable(josaic-noise-kinds-regression noise_kinds_regression.cpp)
  target_link_libraries(josaic-noise-kinds-regression PRIVATE josaic-engine)
  josaic_instrument_target(josaic-noise-kinds-regression)
  add_test(NAME regression::noise_formulas COMMAND josaic-noise-kinds-regression formulas)
  add_test(NAME regression::noise_settings COMMAND josaic-noise-kinds-regression settings)
  set_tests_properties(regression::noise_formulas regression::noise_settings PROPERTIES TIMEOUT 90)
  if(JOSAIC_COVERAGE OR JOSAIC_SANITIZERS)
    set_tests_properties(regression::noise_formulas PROPERTIES TIMEOUT 600)
  endif()
  # GNU-compatible linkers can inject solver failures without production hooks.
  if(CMAKE_SYSTEM_NAME STREQUAL "Linux" AND NOT BUILD_SHARED_LIBS
     AND CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang")
    add_executable(josaic-nodal-recovery nodal_recovery.cpp)
    target_link_libraries(josaic-nodal-recovery PRIVATE josaic-engine)
    target_link_options(josaic-nodal-recovery PRIVATE
      "LINKER:--wrap=_ZN6josaic6engine6detail14SymmetricSolve5solveERSt6vectorIdSaIdEE"
      "LINKER:--wrap=_ZNK6josaic6engine6detail14NodalReduction11expand_intoERKSt6vectorIdSaIdEERS5_bPS6_")
    josaic_instrument_target(josaic-nodal-recovery)
    add_test(NAME regression::nodal_recovery COMMAND josaic-nodal-recovery
      "${CMAKE_CURRENT_SOURCE_DIR}/comp/nodal_chain.cir")
    set_tests_properties(regression::nodal_recovery PROPERTIES TIMEOUT 60)
    add_executable(josaic-runtime-solver-regression runtime_solver_regression.cpp)
    target_link_libraries(josaic-runtime-solver-regression PRIVATE josaic-engine)
    target_link_options(josaic-runtime-solver-regression PRIVATE
      "LINKER:--wrap=klu_l_factor" "LINKER:--wrap=klu_l_refactor" "LINKER:--wrap=klu_l_rgrowth")
    josaic_instrument_target(josaic-runtime-solver-regression)
    add_test(NAME regression::runtime_solver COMMAND josaic-runtime-solver-regression
      "${CMAKE_CURRENT_SOURCE_DIR}/comp/jj.cir"
      "${CMAKE_CURRENT_SOURCE_DIR}/comp/nonlinear_inductor.cir")
    set_tests_properties(regression::runtime_solver PROPERTIES TIMEOUT 45)
  endif()
  add_executable(josaic-runtime-variant runtime_variant_driver.cpp ${PROJECT_SOURCE_DIR}/src/CliOptions.cpp ${PROJECT_SOURCE_DIR}/src/Verbose.cpp)
  target_link_libraries(josaic-runtime-variant PRIVATE josaic-engine)
  josaic_instrument_target(josaic-runtime-variant)
  add_executable(josaic-nodal-regression nodal_regression.cpp)
  target_link_libraries(josaic-nodal-regression PRIVATE josaic-engine)
  josaic_instrument_target(josaic-nodal-regression)
  add_test(NAME regression::nodal COMMAND josaic-nodal-regression)
  set_tests_properties(regression::nodal PROPERTIES TIMEOUT 60)
  add_executable(josaic-block-runtime-regression block_runtime_regression.cpp)
  target_link_libraries(josaic-block-runtime-regression PRIVATE josaic-engine)
  josaic_instrument_target(josaic-block-runtime-regression)
  add_test(NAME regression::blocks COMMAND josaic-block-runtime-regression
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/parallel_blocks.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/nodal_chain.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/nodal_parallel.cir")
  set_tests_properties(regression::blocks PROPERTIES TIMEOUT 90)
  add_executable(josaic-structure-regression structure_regression.cpp)
  target_link_libraries(josaic-structure-regression PRIVATE josaic-engine)
  josaic_instrument_target(josaic-structure-regression)
  add_test(NAME regression::structure COMMAND josaic-structure-regression
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/driven_clock.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/driven_clock_switching.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/driven_clock_initial.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/jj.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/nonlinear_inductor.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/capacitor_initial_voltage.cir"
    "${CMAKE_CURRENT_SOURCE_DIR}/comp/tx.cir")
  set_tests_properties(regression::structure PROPERTIES TIMEOUT 90)
  add_executable(josaic-domain-regression domain_regression.cpp)
  target_link_libraries(josaic-domain-regression PRIVATE josaic-engine Threads::Threads)
  josaic_instrument_target(josaic-domain-regression)
  add_test(NAME regression::domains COMMAND josaic-domain-regression)
  set_tests_properties(regression::domains PROPERTIES TIMEOUT 120 SKIP_RETURN_CODE 77)
  if(JOSAIC_COVERAGE OR JOSAIC_SANITIZERS) # 15 times slower
    set_tests_properties(regression::domains PROPERTIES TIMEOUT 900)
  endif()
  # Compares random circuits with the reference path. For development only; see docs/DEVELOPMENT.md.
  if(UNIX)
    add_executable(josaic-domain-fuzz EXCLUDE_FROM_ALL domain_fuzz.cpp)
    target_link_libraries(josaic-domain-fuzz PRIVATE josaic-engine)
    josaic_instrument_target(josaic-domain-fuzz)
  endif()
  find_package(Python3 REQUIRED COMPONENTS Interpreter)
  add_test(NAME regression::interface_output
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_interface.py
                   $<TARGET_FILE:josaic-program> $<TARGET_FILE:josaic-interface-regression>)
  set_tests_properties(regression::interface_output PROPERTIES TIMEOUT 120)
  if(JOSAIC_COVERAGE OR JOSAIC_SANITIZERS)
    set_tests_properties(regression::interface regression::interface_output PROPERTIES TIMEOUT 900)
  endif()
  if(WIN32 AND BUILD_SHARED_LIBS)
    # The test is in another directory than josaic.dll. Only it needs the path.
    set(josaic_test_path "$<TARGET_FILE_DIR:josaic>;$ENV{PATH}")
    string(REPLACE ";" "\\;" josaic_test_path "${josaic_test_path}")
    set_tests_properties(regression::interface regression::interface_output regression::optimizer_example PROPERTIES ENVIRONMENT "PATH=${josaic_test_path}")
  endif()
  add_test(NAME regression::qualification
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_qualification.py)
  set_tests_properties(regression::qualification PROPERTIES TIMEOUT 30)
  add_test(NAME regression::gate
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/regression_gate.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::gate PROPERTIES TIMEOUT 90)
  add_test(NAME regression::cli
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/regression_cli.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::cli PROPERTIES TIMEOUT 90)
  add_test(NAME regression::accuracy
           COMMAND ${Python3_EXECUTABLE} -B ${PROJECT_SOURCE_DIR}/benchmarks/accuracy/run_accuracy.py
                   $<TARGET_FILE:josaic-program> --check)
  set_tests_properties(regression::accuracy PROPERTIES TIMEOUT 45)
  add_test(NAME regression::timestep
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_timestep.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::timestep PROPERTIES TIMEOUT 90)
  add_test(NAME regression::noise_scripts
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_noise_scripts.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::noise_scripts PROPERTIES TIMEOUT 120)
  if(JOSAIC_COVERAGE OR JOSAIC_SANITIZERS)
    set_tests_properties(regression::noise_scripts PROPERTIES TIMEOUT 900)
  endif()
  add_test(NAME regression::documentation
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_documentation.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::documentation PROPERTIES TIMEOUT 90)
  if(JOSAIC_COVERAGE OR JOSAIC_SANITIZERS)
    set_tests_properties(regression::documentation PROPERTIES TIMEOUT 900)
  endif()
  add_executable(josaic-junction-regression junction_numerics.cpp)
  target_link_libraries(josaic-junction-regression PRIVATE josaic-engine)
  josaic_instrument_target(josaic-junction-regression)
  add_test(NAME regression::junction_numerics COMMAND josaic-junction-regression)
  set_tests_properties(regression::junction_numerics PROPERTIES TIMEOUT 90)
  add_test(NAME regression::numerics
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/regression_numerics.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::numerics PROPERTIES TIMEOUT 90)
  add_test(NAME regression::capacitor_ic
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_capacitor_ic.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::capacitor_ic PROPERTIES TIMEOUT 45)
  add_test(NAME regression::nonlinear_inductor
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_nonlinear_inductor.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::nonlinear_inductor PROPERTIES TIMEOUT 60)
  add_test(NAME regression::buffer
           COMMAND ${Python3_EXECUTABLE} ${CMAKE_CURRENT_SOURCE_DIR}/regression_buffer.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::buffer PROPERTIES TIMEOUT 90)
  add_test(NAME regression::sweep
           COMMAND ${Python3_EXECUTABLE} -B ${CMAKE_CURRENT_SOURCE_DIR}/regression_sweep.py
                   $<TARGET_FILE:josaic-program>)
  set_tests_properties(regression::sweep PROPERTIES TIMEOUT 90)
  add_test(NAME regression::installed_package
    COMMAND ${CMAKE_COMMAND}
      "-DTEST_SOURCE_DIR=${PROJECT_SOURCE_DIR}"
      "-DTEST_BINARY_DIR=${PROJECT_BINARY_DIR}"
      "-DTEST_CONFIG=$<CONFIG>"
      "-DTEST_GENERATOR=${CMAKE_GENERATOR}"
      "-DTEST_PLATFORM=${CMAKE_GENERATOR_PLATFORM}"
      "-DTEST_CXX_COMPILER=${CMAKE_CXX_COMPILER}"
      "-DTEST_MSVC_RUNTIME_LIBRARY=${CMAKE_MSVC_RUNTIME_LIBRARY}"
      "-DTEST_OSX_ARCHITECTURES=${CMAKE_OSX_ARCHITECTURES}"
      "-DTEST_OSX_DEPLOYMENT_TARGET=${CMAKE_OSX_DEPLOYMENT_TARGET}"
      -P "${PROJECT_SOURCE_DIR}/cmake/test_installed_package.cmake")
  set_tests_properties(regression::installed_package PROPERTIES TIMEOUT 90)
endif()
