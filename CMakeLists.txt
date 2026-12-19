cmake_minimum_required(VERSION 3.16)
project(SuperPhylo LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/bin")

add_executable(supermre cpp/supermre.cpp)
target_compile_options(supermre PRIVATE -O3 -Wall -Wextra)

add_executable(superphylo-diag cpp/superphylo_diag.cpp)
target_compile_options(superphylo-diag PRIVATE -O3 -Wall -Wextra)

if(OpenMP_CXX_FOUND)
    target_link_libraries(supermre PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(superphylo-diag PRIVATE OpenMP::OpenMP_CXX)
endif()
