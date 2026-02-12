cmake_minimum_required(VERSION 3.14)
project(simulatore_cfd LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)

add_executable(cfd_simulator
  src/main.cpp
  src/lbm.cpp
  src/grid.cpp
)

target_include_directories(cfd_simulator PRIVATE src)

if(MSVC)
  target_compile_options(cfd_simulator PRIVATE /W4)
else()
  target_compile_options(cfd_simulator PRIVATE -Wall -Wextra -pedantic)
endif()
