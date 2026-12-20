cmake_minimum_required(VERSION 3.16)
project(SuperPhylo VERSION 1.0.0 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

option(PORTABLE "Enable portable x86-64-v3 optimization flags" OFF)

find_package(OpenMP)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/bin")

set(SP_CXX_FLAGS -O3 -Wall -Wextra)
if(PORTABLE AND NOT MSVC)
    list(APPEND SP_CXX_FLAGS -march=x86-64-v3)
endif()

add_executable(supermre cpp/supermre.cpp)
target_compile_options(supermre PRIVATE ${SP_CXX_FLAGS})

add_executable(superphylo-diag cpp/superphylo_diag.cpp)
target_compile_options(superphylo-diag PRIVATE ${SP_CXX_FLAGS})

if(OpenMP_CXX_FOUND)
    target_link_libraries(supermre PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(superphylo-diag PRIVATE OpenMP::OpenMP_CXX)
endif()

install(TARGETS supermre superphylo-diag DESTINATION bin)
