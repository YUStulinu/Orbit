cmake_minimum_required(VERSION 3.20)
project(orbit CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
  set(CMAKE_BUILD_TYPE Release)
endif()

if(MSVC)
  add_compile_options(/W4 /O2 /wd4244 /wd4267)
  add_compile_definitions(_CRT_SECURE_NO_WARNINGS _USE_MATH_DEFINES)
else()
  add_compile_options(-O2 -Wall -Wextra)
endif()

add_library(orbit_core STATIC core/src/sgp4.cpp core/src/coords.cpp core/src/passes.cpp)
add_executable(orbit core/src/main.cpp)
target_link_libraries(orbit orbit_core)
add_executable(orbit_tests core/tests/tests.cpp)
target_link_libraries(orbit_tests orbit_core)

enable_testing()
add_test(NAME orbit_tests COMMAND orbit_tests)
