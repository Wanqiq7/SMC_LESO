cmake_minimum_required(VERSION 3.16)
project(smc_leso LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)

add_library(smc_leso STATIC
  SMC_LESO/smc.cpp
  SMC_LESO/leso.cpp
  SMC_LESO/smc_leso.cpp
)
target_include_directories(smc_leso PUBLIC ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_options(smc_leso PRIVATE -Wall -Wextra -Wpedantic)

enable_testing()

add_executable(test_smc_leso tests/test_smc_leso.cpp)
target_link_libraries(test_smc_leso PRIVATE smc_leso)
target_compile_options(test_smc_leso PRIVATE -Wall -Wextra -Wpedantic)
add_test(NAME test_smc_leso COMMAND test_smc_leso)

add_executable(sim_benchmark tests/sim_benchmark.cpp)
target_link_libraries(sim_benchmark PRIVATE smc_leso)
target_compile_options(sim_benchmark PRIVATE -Wall -Wextra -Wpedantic)
add_test(NAME sim_benchmark COMMAND sim_benchmark)
