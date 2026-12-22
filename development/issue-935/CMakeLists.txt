cmake_minimum_required(VERSION 3.22)
project(inflate_sweep CXX)
set(CMAKE_CXX_STANDARD 17)
find_package(coal REQUIRED)
add_executable(inflate_sweep inflate_sweep.cpp)
target_link_libraries(inflate_sweep PRIVATE coal::coal)

add_executable(epa_coincident epa_coincident.cpp)
target_link_libraries(epa_coincident PRIVATE coal::coal)
