#pragma once

#include "tree.h"

#include <limits>
#include <vector>
#include <cmath>

template<typename T>
Tree<T>::Tree(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, const Eigen::Vector<T,Eigen::Dynamic>& masses) {

  std::vector<int> indices(positions.cols());
  for (int i = 0; i < positions.cols(); i++) {
    indices[i] = i;
  }

  buildTree(root_, positions, masses, indices);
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
  }

  T half_x = 0.5 * (actual_min_max[0] + actual_min_max[1]);
  T half_y = 0.5 * (actual_min_max[2] + actual_min_max[3]);
  T half_z = 0.5 * (actual_min_max[4] + actual_min_max[5]);


  for (int i = 0; i < indices.size(); i++){
    nodes.m_tot[my_idx] += masses(indices[i]);
    nodes.com_x[my_idx] += masses(indices[i]) * positions(0,indices[i]);
    nodes.com_y[my_idx] += masses(indices[i]) * positions(1,indices[i]);
    nodes.com_z[my_idx] += masses(indices[i]) * positions(2,indices[i]);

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

  nodes.com_x[my_idx] /= nodes.m_tot[my_idx];
  nodes.com_y[my_idx] /= nodes.m_tot[my_idx];
  nodes.com_z[my_idx] /= nodes.m_tot[my_idx];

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
  // We will use a standart DFS algorithm in order to traverse the tree and
  // figure out all the multipoles.

  // The stack we use for the DFS algorithm
  std::vector<int> stack;
  stack.push_back(0);
  T avg_mass = 0;
  *count = 0;
  assert(*count == 0);

  // The final force vector
  Eigen::Vector3<T> force = Eigen::Vector3<T>::Zero();
  bool a = true;
  while (stack.size()) {
    // The node we are looking at
    int current = stack.back();
    stack.pop_back();
    //std::cout << current << "\n";
    *count += 1;

    
    // Get the direction and distance squared
    Eigen::Vector3<T> direction(
      root_.com_x[current] - particle_position(0),
      root_.com_y[current] - particle_position(1),
      root_.com_z[current] - particle_position(2));
    T dist2 = direction(0)*direction(0) + direction(1)*direction(1) + direction(2)*direction(2);

    // Note that here we check that if the distance between the two 
    // particles is smaller than some numerical precision, this is to filter
    // out the cases where we are calculating force with ourselves.
    if (dist2 < 100*std::numeric_limits<T>::epsilon()) {
      continue;
    }

    T dist = std::sqrt(dist2);

    // Figure out if we can take this or have to go deeper
    //std::cout << root_.diam[current] << " " << dist << " " << root_.diam[current]/dist << "\n";
    bool can_take = root_.diam[current]/dist < 1.5; //admissibility_condition(root_.diam[current], dist);

    if (can_take) {
      //std::cout << "Taking\n";
      // Have to add the current particle to the total force, note that we do not
      // multiply with the mass of the particle, but only do this at the end.
      //std::cout << "Taking\n";
      //T force_magni = root_.m_tot[current] / dist2;
      //force += force_magni * (direction/dist);
      //avg_mass += root_.m_tot[current];
      
    } else {
      // Cannot take it therefore we will add all its children to the stack
      for (int i = 7; i >= 0; --i) {
        int child = root_.children[i][current];
        // The child only exists if it is not a nullptr.
        if (child >= 0) {
          stack.push_back(child);
        }
      }
    }
  }

  // We now multiply with the particle mass
  force *= particle_mass;
  //std::cout << "mass: " << avg_mass/count/92.42590000 << "\n";
  //exit(0);
  return force;
}