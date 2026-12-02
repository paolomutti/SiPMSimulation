cmake_minimum_required(VERSION 3.16)
project(neutron_detector_sim CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

file(GLOB SRC CONFIGURE_DEPENDS src/*.cpp)
add_executable(detector_sim ${SRC})
target_compile_options(detector_sim PRIVATE -Wall -Wextra)
