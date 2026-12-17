cmake_minimum_required(VERSION 3.14)
project(vddp_emp_samplers LANGUAGES C CXX)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/bin")

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(OpenMP REQUIRED)
find_path(CMAKE_FOLDER NAMES cmake/emp-tool-config.cmake REQUIRED)
include("${CMAKE_FOLDER}/cmake/emp-base.cmake")

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -std=c++17 -O3 -fno-omit-frame-pointer -mno-omit-leaf-frame-pointer")

find_package(emp-ot REQUIRED)
find_package(emp-zk REQUIRED)

foreach(target bench_dlap bench_vddlm)
  add_executable(${target} "${target}.cpp")
  target_include_directories(${target} PRIVATE
    "${CMAKE_CURRENT_SOURCE_DIR}"
    ${EMP-OT_INCLUDE_DIRS}
    ${EMP-ZK_INCLUDE_DIRS})
  target_link_libraries(${target} PRIVATE ${EMP-OT_LIBRARIES} ${EMP-ZK_LIBRARIES} OpenMP::OpenMP_CXX)
endforeach()
