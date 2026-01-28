cmake_minimum_required (VERSION 3.5)

project (n_body_tree)
 
find_package (Eigen3 REQUIRED NO_MODULE)
find_package(OpenMP REQUIRED)

find_package(PkgConfig REQUIRED)

pkg_check_modules(MPI REQUIRED ompi-cxx)
link_directories(${MPI_LIBRARY_DIRS})
link_libraries(${MPI_LIBRARIES})
include_directories(${MPI_INCLUDE_DIRS})

add_compile_options(-g -ftree-vectorize -O3 -march=native)
add_executable (tree main.cpp)
add_executable (tree_solver tree_solver.cpp)
add_executable (tree_solver_mpi tree_solver_mpi.cpp)
target_link_libraries (tree Eigen3::Eigen OpenMP::OpenMP_CXX)
target_link_libraries (tree_solver Eigen3::Eigen OpenMP::OpenMP_CXX)
target_link_libraries (tree_solver_mpi Eigen3::Eigen OpenMP::OpenMP_CXX)

set_property(TARGET tree PROPERTY CXX_STANDARD 20)
set_property(TARGET tree PROPERTY CXX_STANDARD_REQUIRED ON)

