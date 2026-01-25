cmake_minimum_required(VERSION 3.10)

include(FetchContent)
FetchContent_Declare(
    Kokkos
    URL      https://github.com/kokkos/kokkos/releases/download/4.5.01/kokkos-4.5.01.tar.gz
    URL_HASH SHA256=52d003ffbbe05f30c89966e4009c017efb1662b02b2b73190670d3418719564c
)
FetchContent_MakeAvailable(Kokkos)


find_package(PkgConfig REQUIRED)
find_package(hdf5 REQUIRED)

pkg_check_modules(MPI REQUIRED ompi-cxx)
link_directories(${MPI_LIBRARY_DIRS})
link_libraries(${MPI_LIBRARIES})
include_directories(${MPI_INCLUDE_DIRS})

string(REPLACE ";" "" HDFLIB ${HDF5_INCLUDE_DIR})

message("USING HDF LIBRARY PATH = ${HDFLIB}/../lib")

project(integrator)

add_executable(integrator main.cpp)
add_executable(analysis analysis.cpp)

target_include_directories(integrator PUBLIC ./h5hut/build/include)
target_include_directories(integrator PUBLIC "${HDF5_INCLUDE_DIR}")
target_link_directories(integrator PUBLIC ./h5hut/build/lib)
target_link_directories(integrator PUBLIC "${HDFLIB}/../lib")
target_link_libraries(integrator PRIVATE "${HDF5_LIBRARIES}")
target_link_libraries(integrator PRIVATE Kokkos::kokkos)
target_link_libraries(integrator PRIVATE H5hut)
target_link_libraries(integrator PRIVATE hdf5)




target_include_directories(analysis PUBLIC ./h5hut/build/include)
target_include_directories(analysis PUBLIC "${HDF5_INCLUDE_DIR}")
target_link_directories(analysis PUBLIC ./h5hut/build/lib)
target_link_directories(analysis PUBLIC "${HDFLIB}/../lib")
target_link_libraries(analysis PRIVATE "${HDF5_LIBRARIES}")
target_link_libraries(analysis PRIVATE Kokkos::kokkos)
target_link_libraries(analysis PRIVATE H5hut)
target_link_libraries(analysis PRIVATE hdf5)