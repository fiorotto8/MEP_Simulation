cmake_minimum_required(VERSION 3.16)
project(gpd3d LANGUAGES CXX)

if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

find_package(Geant4 11.4 REQUIRED ui_all vis_all)
include(${Geant4_USE_FILE})

file(GLOB sources ${PROJECT_SOURCE_DIR}/src/*.cc)
add_executable(gpd3d main.cc ${sources})
target_include_directories(gpd3d PRIVATE include)
target_link_libraries(gpd3d PRIVATE ${Geant4_LIBRARIES})
