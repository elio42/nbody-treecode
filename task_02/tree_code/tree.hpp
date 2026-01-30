#pragma once

#include "tree.h"

#include <limits>
#include <vector>
#include <cmath>
#include <algorithm>
#include <mpi.h>

template<typename T>
Tree<T>::Tree(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, const Eigen::Vector<T,Eigen::Dynamic>& masses) {
  num_particles = positions.cols();
  if (num_particles != 0) {
    T softining_multiplier = 0.01;
    softening_param_ = softining_multiplier*1.04049e-05;//get_softening(positions) * softining_multiplier;
    std::cout << softening_param_ << "\n";
    std::vector<int> indices(positions.cols());
    for (int i = 0; i < positions.cols(); i++) {
      indices[i] = i;
    }

    buildTree(root_, positions, masses, indices);
  }
}

template<typename T>
void Tree<T>::buildTree(
  Nodes<T>& nodes,
  const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, 
  const Eigen::Vector<T,Eigen::Dynamic>& masses,
  const std::vector<int>& indices){
  
  int my_idx = nodes.com_x.size();
  if (indices.size() == 1) {
    // Only have one particle therefore are in the basecase
    nodes.diam.push_back(0);
    nodes.m_tot.push_back(masses(indices[0]));
    nodes.com_x.push_back(positions(0,indices[0]));
    nodes.com_y.push_back(positions(1,indices[0]));
    nodes.com_z.push_back(positions(2,indices[0]));
    
    for (int i = 0; i < 8; ++i) {
      nodes.children[i].push_back(-1);
    }

    return;
  }

  std::vector<std::vector<int>> octant_indices(8);
  int octant = 0;

  nodes.m_tot.push_back(0);
  nodes.com_x.push_back(0);
  nodes.com_y.push_back(0);
  nodes.com_z.push_back(0);
  

  std::vector<T> actual_min_max(6);
  actual_min_max[0] = positions(0,indices[0]);
  actual_min_max[1] = positions(0,indices[0]);
  actual_min_max[2] = positions(1,indices[0]);
  actual_min_max[3] = positions(1,indices[0]);
  actual_min_max[4] = positions(2,indices[0]);
  actual_min_max[5] = positions(2,indices[0]);

  for (int i = 0; i < indices.size(); ++i) {
   // Update new min max
    if (positions(0, indices[i]) < actual_min_max[0]){
      actual_min_max[0] = positions(0, indices[i]);
    } else if (positions(0, indices[i]) > actual_min_max[1]){
      actual_min_max[1] = positions(0, indices[i]);
    }
    if (positions(1, indices[i]) < actual_min_max[2]){
      actual_min_max[2] = positions(1, indices[i]);
    } else if (positions(1, indices[i]) > actual_min_max[3]){
      actual_min_max[3] = positions(1, indices[i]);
    }
    if (positions(2, indices[i]) < actual_min_max[4]){
      actual_min_max[4] = positions(2, indices[i]);
    } else if (positions(2, indices[i]) > actual_min_max[5]){
      actual_min_max[5] = positions(2, indices[i]);
    }

    nodes.m_tot[my_idx] += masses(indices[i]);
    nodes.com_x[my_idx] += masses(indices[i]) * positions(0,indices[i]);
    nodes.com_y[my_idx] += masses(indices[i]) * positions(1,indices[i]);
    nodes.com_z[my_idx] += masses(indices[i]) * positions(2,indices[i]);
  }

  nodes.com_x[my_idx] /= nodes.m_tot[my_idx];
  nodes.com_y[my_idx] /= nodes.m_tot[my_idx];
  nodes.com_z[my_idx] /= nodes.m_tot[my_idx];

  T half_x = nodes.com_x[my_idx]; //0.5 * (actual_min_max[0] + actual_min_max[1]);
  T half_y = nodes.com_y[my_idx]; //0.5 * (actual_min_max[2] + actual_min_max[3]);
  T half_z = nodes.com_z[my_idx]; //0.5 * (actual_min_max[4] + actual_min_max[5]);


  for (int i = 0; i < indices.size(); i++){

    octant = 0;
    /*octant numbering
    oct x y z
    0 | - - -
    1 | + - -
    2 | - + -
    3 | + + -
    4 | - - +
    5 | + - +
    6 | - + +
    7 | + + +
    */
    if (positions(0, indices[i]) > half_x) octant += 1;
    if (positions(1, indices[i]) > half_y) octant += 2;
    if (positions(2, indices[i]) > half_z) octant += 4;

    octant_indices[octant].push_back(indices[i]);
  }


  /*
  nodes.diam.push_back(0);
  for (int i = 0; i < indices.size(); ++i) {
    T dx = positions(0,indices[i]) - nodes.com_x[my_idx];
    T dy = positions(1,indices[i]) - nodes.com_y[my_idx];
    T dz = positions(2,indices[i]) - nodes.com_z[my_idx];
    nodes.diam[my_idx] += std::max(nodes.diam[my_idx], dx*dx + dy*dy + dz*dz);
  }
  nodes.diam[my_idx] /= indices.size();
  */
  
  nodes.diam.push_back(0);
  for (int i = 0; i < indices.size(); ++i) {
    T dx = positions(0,indices[i]) - nodes.com_x[my_idx];
    T dy = positions(1,indices[i]) - nodes.com_y[my_idx];
    T dz = positions(2,indices[i]) - nodes.com_z[my_idx];
    nodes.diam[my_idx] += std::sqrt(dx*dx + dy*dy + dz*dz);
  }
  nodes.diam[my_idx] /= indices.size();
  
  
  /*
  nodes.diam.push_back(std::sqrt(
    std::pow(actual_min_max[1] - actual_min_max[0], 2) + 
    std::pow(actual_min_max[3] - actual_min_max[2], 2) + 
    std::pow(actual_min_max[5] - actual_min_max[4], 2)));
  */
  for (int i = 0; i < 8; ++i) {
    nodes.children[i].push_back(-1);
  }

  for (int i = 0; i < 8; i++){
    if (octant_indices[i].size()){
      nodes.children[i][my_idx] = nodes.children[0].size();
      buildTree(nodes, positions, masses, octant_indices[i]);
    }
  }
  return;
}

template<typename T>
template<typename F>
Eigen::Vector3<T> Tree<T>::GetForceOnParticle(const Eigen::Vector3<T>& particle_position, T particle_mass, F admissibility_condition, int* count) {
  // We will use a standart DFS algorithm in order to traverse the tree and figure out all the multipoles.

  // Get the same softening parameter as the one used in the direct summation

  T softening_param = softening_param_;

  // The stack we use for the DFS algorithm
  Stack<int> stack(100*num_particles*(std::log(num_particles)/std::log(8.)));
  stack.push(0);
  
  *count = 0;

  T eps = 100*std::numeric_limits<T>::epsilon();

  // The final force vector
  T fx = 0;
  T fy = 0;
  T fz = 0;
  T x = particle_position(0);
  T y = particle_position(1);
  T z = particle_position(2);
  
  while (stack.size()) {
    // The node we are looking at
    int current = stack.pop();
    *count += 1;

    
    // Get the direction and distance squared
    T dx = root_.com_x[current] - x;
    T dy = root_.com_y[current] - y;
    T dz = root_.com_z[current] - z;
    T dist2 = dx*dx + dy*dy + dz*dz;

    // Note that here we check that if the distance between the two 
    // particles is smaller than some numerical precision, this is to filter
    // out the cases where we are calculating force with ourselves.
    if (dist2 < eps) {
      continue;
    }

    T dist = std::sqrt(dist2);

    // Figure out if we can take this or have to go deeper
    bool can_take = admissibility_condition(root_.diam[current], dist);

    if (can_take) [[unlikely]] {
      // Have to add the current particle to the total force, note that we do not
      // multiply with the mass of the particle, but only do this at the end.
      T force_magni = root_.m_tot[current] / ((dist2*dist + softening_param));
      fx += force_magni * dx;
      fy += force_magni * dy;
      fz += force_magni * dz;
      
    } else [[likely]]{
      // Cannot take it therefore we will add all its children to the stack
      for (int i = 7; i >= 0; --i) {
        int child = root_.children[i][current];
        // The child only exists if it is not a nullptr.
        if (child >= 0) {
          stack.push(child);
        }
      }
    }
  }

  // We now multiply with the particle mass
  fx *= particle_mass;
  fy *= particle_mass;
  fz *= particle_mass;

  return Eigen::Vector3<T>(fx,fy,fz);
}


template<typename T>
template<typename F>
Eigen::Vector3<T> Tree<T>::helper(int node, int d, const Eigen::Vector3<T>& particle_position, T particle_mass, F admissibility_condition, int* count) {
  *count += 1;
  Eigen::Vector3<T> force(0.,0.,0.);
  Eigen::Vector3<T> direction(
      root_.com_x[node] - particle_position(0),
      root_.com_y[node] - particle_position(1),
      root_.com_z[node] - particle_position(2));
  T dist2 = direction(0)*direction(0) + direction(1)*direction(1) + direction(2)*direction(2);

  // Note that here we check that if the distance between the two 
  // particles is smaller than some numerical precision, this is to filter
  // out the cases where we are calculating force with ourselves.
  if (dist2 < 100*std::numeric_limits<T>::epsilon()) {
    return force;
  }

  T dist = std::sqrt(dist2);

  // Figure out if we can take this or have to go deeper
  //std::cout << root_.diam[current] << " " << dist << " " << root_.diam[current]/dist << "\n";
  bool can_take = root_.diam[node]/dist < 0.1; //admissibility_condition(root_.diam[current], dist);

  if (can_take) {
    //std::cout << d << ": accepting with diam: " << root_.diam[node] << " dist: " << dist << "\n";
    //std::cout << "Taking\n";
    // Have to add the current particle to the total force, note that we do not
    // multiply with the mass of the particle, but only do this at the end.
    //std::cout << "Taking\n";
    T force_magni = root_.m_tot[node] / dist2;
    force += force_magni * (direction/dist);
    
  } else {
    //std::cout << d << ": Rejecting with diam: " << root_.diam[node] << " dist: " << dist << "\n";
    // Cannot take it therefore we will add all its children to the stack
    for (int i = 7; i >= 0; --i) {
      int child = root_.children[i][node];
      // The child only exists if it is not a nullptr.
      if (child >= 0) {
        force += helper(child, d+1, particle_position, particle_mass, admissibility_condition, count);
      }
    }
  }

  return force;
}

template<typename T>
T Tree<T>::get_softening(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions){
    int N = positions.cols();
    std::vector<T> dist(N);
    T r1_2, hmv, v_particle;

    for (int i = 0; i < N; i++){
        dist[i] = positions.col(i).norm();
    }
    std::sort(dist.begin(), dist.end());

    r1_2 = dist[int(N / 2)];
    hmv = (4.0/3.0) * M_PI * std::pow(r1_2, 3);
    v_particle = hmv / (N/2);
    //Will overestimate the mean interparticle separation
    return std::cbrt(v_particle);
}

template <typename T>
void Tree<T>::exchange(int rank) {
  int n = root_.m_tot.size();
  MPI_Bcast(&n, 1, MPI_INT, 0, MPI_COMM_WORLD);
  for (int i = 0; i < 8; ++i) {
    if (rank != 0) {
      root_.children[i].resize(n);
    }
    MPI_Bcast(root_.children[i].data(), n, MPI_INT, 0, MPI_COMM_WORLD);
  }

  if (rank != 0) {
    root_.com_x.resize(n);
    root_.com_y.resize(n);
    root_.com_z.resize(n);

    root_.m_tot.resize(n);
    root_.diam.resize(n);
  }

  MPI_Bcast(root_.com_x.data(), n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(root_.com_y.data(), n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(root_.com_z.data(), n, MPI_DOUBLE, 0, MPI_COMM_WORLD);

  MPI_Bcast(root_.m_tot.data(), n, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Bcast(root_.diam.data(), n, MPI_DOUBLE, 0, MPI_COMM_WORLD);

  MPI_Bcast(&num_particles, 1, MPI_INT, 0, MPI_COMM_WORLD);
  MPI_Bcast(&softening_param_, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
}
