cmake_minimum_required(VERSION 3.20)
project(kiro CXX)

set(CMAKE_CXX_STANDARD 20)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(nlohmann_json 3 REQUIRED)
find_package(Threads REQUIRED)

add_library(kiro_core src/instance.cpp src/solution.cpp src/checker.cpp
                      src/options.cpp src/state.cpp src/search.cpp src/reuse.cpp
                      src/lp.cpp)
target_include_directories(kiro_core PUBLIC src)
target_link_libraries(kiro_core PUBLIC nlohmann_json::nlohmann_json Threads::Threads)
target_compile_options(kiro_core PUBLIC -Wall -Wextra -Wpedantic)

add_executable(kiro src/main.cpp)
target_link_libraries(kiro PRIVATE kiro_core)

# Relaxation linéaire : seulement si le solveur libre HiGHS est disponible.
find_package(highs CONFIG QUIET)
if(highs_FOUND)
  add_executable(kiro_lp src/guide.cpp)
  target_link_libraries(kiro_lp PRIVATE kiro_core highs::highs)
endif()

enable_testing()
add_executable(test_checker tests/test_checker.cpp)
target_link_libraries(test_checker PRIVATE kiro_core)
add_test(NAME checker COMMAND test_checker)
