# CompFunction calls MPI, which the test runner does not initialize
if(NOT ENABLE_MPI)
  target_sources(mrcpp-tests PRIVATE
      ${CMAKE_CURRENT_SOURCE_DIR}/comp_function.cpp
      )

  add_Catch_test(NAME comp_function LABELS "comp_function;short")
endif()
