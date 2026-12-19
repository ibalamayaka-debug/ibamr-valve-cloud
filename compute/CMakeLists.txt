cmake_minimum_required(VERSION 3.15)
project(CardiacIBFE3D LANGUAGES C CXX Fortran)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)

find_package(IBAMR REQUIRED HINTS /opt/ibamr)

add_executable(cardiac_ibfe_3d cardiac_ibfe_3d.cpp)
target_link_libraries(cardiac_ibfe_3d PRIVATE IBAMR::IBAMR3d)

install(TARGETS cardiac_ibfe_3d RUNTIME DESTINATION bin)
