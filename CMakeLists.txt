cmake_minimum_required(VERSION 3.16)
project(opendf VERSION 2.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

# ALPS provides the parameter and HDF5 libraries (ALPS::params, ALPS::hdf5).
# Inside the ALPS source tree the targets exist already.
if(NOT TARGET ALPS::hdf5)
  find_package(ALPS REQUIRED)
endif()
if(NOT TARGET Eigen3::Eigen)
  find_package(Eigen3 REQUIRED NO_MODULE)
endif()

# FFTW3 (double precision)
find_path(FFTW3_INCLUDE_DIR fftw3.h HINTS ${FFTW_ROOT} $ENV{FFTW_ROOT} PATH_SUFFIXES include)
find_library(FFTW3_LIBRARY NAMES fftw3 HINTS ${FFTW_ROOT} $ENV{FFTW_ROOT} PATH_SUFFIXES lib lib64)
if(NOT FFTW3_INCLUDE_DIR OR NOT FFTW3_LIBRARY)
  message(FATAL_ERROR "FFTW3 not found. Set FFTW_ROOT to its installation prefix.")
endif()

add_library(opendf
  src/grids.cpp
  src/lattice.cpp
  src/fft.cpp
  src/bethe_salpeter.cpp
  src/ladder_df.cpp
  src/atomic_limit.cpp
  src/io.cpp)
target_include_directories(opendf PUBLIC
  $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include> $<INSTALL_INTERFACE:include>
  PRIVATE ${FFTW3_INCLUDE_DIR})
target_link_libraries(opendf PUBLIC Eigen3::Eigen ALPS::hdf5 PRIVATE ${FFTW3_LIBRARY})
set_target_properties(opendf PROPERTIES POSITION_INDEPENDENT_CODE ON)

add_executable(opendf_exe prog/opendf.cpp)
set_target_properties(opendf_exe PROPERTIES OUTPUT_NAME opendf)
target_link_libraries(opendf_exe PRIVATE opendf ALPS::params)

add_executable(opendf_atomic prog/opendf_atomic.cpp)
target_link_libraries(opendf_atomic PRIVATE opendf ALPS::params)

install(TARGETS opendf opendf_exe opendf_atomic RUNTIME DESTINATION bin ARCHIVE DESTINATION lib LIBRARY DESTINATION lib)
install(DIRECTORY include/opendf DESTINATION include FILES_MATCHING PATTERN "*.hpp")

option(OPENDF_BUILD_TESTING "Build the opendf tests" ON)
if(OPENDF_BUILD_TESTING)
  enable_testing()
  add_subdirectory(test)
endif()
