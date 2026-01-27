cmake_minimum_required (VERSION 3.5)

project (n_body_tree)
 
find_package (Eigen3 REQUIRED NO_MODULE)
add_compile_options(-g -ftree-vectorize -O3)
add_executable (tree main.cpp)
add_executable (tree_solver tree_solver.cpp)
target_link_libraries (tree Eigen3::Eigen)
target_link_libraries (tree_solver Eigen3::Eigen)
