cmake_minimum_required(VERSION 3.16)
project(PIC LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

add_executable(pic main.cpp particle.cpp)
add_executable(boris_demo boris_demo.cpp particle.cpp)
add_executable(alfven alfven.cpp particle.cpp)
