cmake_minimum_required(VERSION 3.16)
project(PIC LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

option(ENABLE_OPENMP "Enable OpenMP parallelization" OFF)

add_executable(pic main.cpp particle.cpp)
add_executable(boris_demo boris_demo.cpp particle.cpp)
add_executable(alfven alfven.cpp particle.cpp)

if(ENABLE_OPENMP)
    find_package(OpenMP REQUIRED)

    target_link_libraries(pic PRIVATE OpenMP::OpenMP_CXX)
    target_link_libraries(alfven PRIVATE OpenMP::OpenMP_CXX)
endif()
