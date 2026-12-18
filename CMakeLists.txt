cmake_minimum_required(VERSION 3.16)
project(SuperPhylo LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_EXTENSIONS OFF)

find_package(OpenMP)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_SOURCE_DIR}/bin")

add_executable(mre_consensus cpp/mre_consensus.cpp)
target_compile_options(mre_consensus PRIVATE -O3 -Wall -Wextra)
if(OpenMP_CXX_FOUND)
    target_link_libraries(mre_consensus PRIVATE OpenMP::OpenMP_CXX)
endif()
