# ADCS-1 : C++ port of Team Anant's MATLAB ADCS code.
#
# Layout contract (so nobody has to edit this file):
#   src/**/*.cpp   -> compiled into the static library `adcs_core`
#   apps/*.cpp     -> each file becomes its own executable (one per MATLAB script)
#   tests/*.cpp    -> each file becomes a test executable registered with CTest
cmake_minimum_required(VERSION 3.16)
project(ADCS1 LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)   # build/compile_commands.json for clangd / IDEs
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
add_compile_options(-Wall -Wextra)

file(GLOB_RECURSE ADCS_CORE_SOURCES CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/src/*.cpp)
add_library(adcs_core STATIC ${ADCS_CORE_SOURCES})
target_include_directories(adcs_core PUBLIC ${CMAKE_SOURCE_DIR}/include)
target_compile_definitions(adcs_core PUBLIC ADCS1_DATA_DIR="${CMAKE_SOURCE_DIR}/data"
                                            ADCS1_LIBRARY_ROOT="${CMAKE_SOURCE_DIR}/..")

file(GLOB ADCS_APPS CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/apps/*.cpp)
foreach(app ${ADCS_APPS})
  get_filename_component(name ${app} NAME_WE)
  add_executable(${name} ${app})
  target_link_libraries(${name} PRIVATE adcs_core)
endforeach()

enable_testing()
file(GLOB ADCS_TESTS CONFIGURE_DEPENDS ${CMAKE_SOURCE_DIR}/tests/*.cpp)
foreach(t ${ADCS_TESTS})
  get_filename_component(name ${t} NAME_WE)
  add_executable(${name} ${t})
  target_link_libraries(${name} PRIVATE adcs_core)
  add_test(NAME ${name} COMMAND ${name})
endforeach()
