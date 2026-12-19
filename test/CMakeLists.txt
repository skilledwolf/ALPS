find_package(GTest REQUIRED)

add_executable(opendf_tests
  lattice_test.cpp
  bethe_salpeter_test.cpp
  noninteracting_test.cpp
  weak_coupling_test.cpp
  atomic_limit_test.cpp
  divergence_test.cpp
  io_test.cpp
  cli_test.cpp)
target_link_libraries(opendf_tests PRIVATE opendf GTest::gtest GTest::gtest_main)

target_compile_definitions(opendf_tests PRIVATE
  OPENDF_EXECUTABLE="$<TARGET_FILE:opendf_exe>"
  OPENDF_ATOMIC_EXECUTABLE="$<TARGET_FILE:opendf_atomic>")
add_dependencies(opendf_tests opendf_exe opendf_atomic)

include(GoogleTest)
gtest_discover_tests(opendf_tests)
