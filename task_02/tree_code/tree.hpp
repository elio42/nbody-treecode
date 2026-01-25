#pragma once

#include "tree.h"

#include <limits>
#include <vector>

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
  std::vector<Node<T>>& nodes,
  const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, 
  const Eigen::Vector<T,Eigen::Dynamic>& masses,
  const std::vector<int>& indices){
  
  nodes.emplace_back();
  int my_idx = nodes.size()-1;
  Node<T>* node = &nodes[my_idx];
  if (indices.size() == 1) {
    // Only have one particle therefore are in the basecase
    node->diam = 0;
    node->m_tot = masses(indices[0]);
    node->com = positions.col(indices[0]);
    for (int i = 0; i < 8; ++i) {
      node->children[i] = -1;
    }

    return;
  }

  std::vector<std::vector<int>> octant_indices(8);
  int octant = 0;

  node->m_tot = 0;
  node->com = Eigen::Vector3<T>::Zero();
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
    node->m_tot += masses(indices[i]);
    node->com += masses(indices[i]) * positions.col(indices[i]);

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

  node->com /= node->m_tot;

  node->diam = std::sqrt(
    std::pow(actual_min_max[1] - actual_min_max[0], 2) + 
    std::pow(actual_min_max[3] - actual_min_max[2], 2) + 
    std::pow(actual_min_max[5] - actual_min_max[4], 2));

  for (int i = 0; i < 8; i++){
    if (octant_indices[i].size()){
      nodes[my_idx].children[i] = nodes.size();
      buildTree(nodes, positions, masses, octant_indices[i]);
    } else {
      nodes[my_idx].children[i] = -1;
    }
  }
  return;
}

template<typename T>
template<typename F>
Eigen::Vector3<T> Tree<T>::GetForceOnParticle(const Eigen::Vector3<T>& particle_position, T particle_mass, F admissibility_condition) {
  // We will use a standart DFS algorithm in order to traverse the tree and
  // figure out all the multipoles.

  // The stack we use for the DFS algorithm
  std::vector<int> stack;
  stack.push_back(0);
  T avg_mass = 0;
  int count = 0;

  // The final force vector
  Eigen::Vector3<T> force = Eigen::Vector3<T>::Zero();

  while (stack.size()) {
    // The node we are looking at
    int current = stack.back();
    stack.pop_back();
    //std::cout << current << "\n";

    
    // Get the direction and distance squared
    Eigen::Vector3<T> direction = root_[current]. com - particle_position;
    T dist2 = direction.squaredNorm();

    // Note that here we check that if the distance between the two 
    // particles is smaller than some numerical precision, this is to filter
    // out the cases where we are calculating force with ourselves.
    if (dist2 < 100*std::numeric_limits<T>::epsilon()) {
      continue;
    }

    T dist = std::sqrt(dist2);

    // Figure out if we can take this or have to go deeper
    bool can_take = admissibility_condition(root_[current]. diam, dist);

    if (can_take) {
      // Have to add the current particle to the total force, note that we do not
      // multiply with the mass of the particle, but only do this at the end.
      //std::cout << "Taking\n";
      T force_magni = root_[current]. m_tot / dist2;
      force += force_magni * (direction/dist);
      avg_mass += root_[current]. m_tot;
      count += 1;
    } else {
      // Cannot take it therefore we will add all its children to the stack
      for (int i = 7; i >= 0; --i) {
        int child = root_[current].children[i];
        // The child only exists if it is not a nullptr.
        if (child >= 0) {
          stack.push_back(child);
        }
      }
    }
  }

  // We now multiply with the particle mass
  force *= particle_mass;
  //std::cout << "mass: " << avg_mass/count << "\n";
  //exit(0);
  return force;
}