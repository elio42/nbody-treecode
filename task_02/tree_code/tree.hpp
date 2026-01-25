#pragma once

#include "tree.h"


#include <limits>
#include <vector>

template<typename T>
Tree<T>::Tree(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, const Eigen::Vector<T,Eigen::Dynamic>& masses) {
  std::vector<T> max_min = findMaxMin(positions);
  root_ = new Node<T>();

  std::vector<int> indices(positions.cols());
  for (int i = 0; i < positions.cols(); i++) {
    indices[i] = i;
  }

  buildTree(root_, positions, masses, indices, max_min);
}

template<typename T>
std::vector<T> Tree<T>::findMaxMin(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions) {
  std::vector<T> min_max(6); // max_x, min_x, max_y, min_y, max_z, min_z

  min_max[0] = positions.row(0).minCoeff();
  min_max[1] = positions.row(0).maxCoeff();
  min_max[2] = positions.row(1).minCoeff();
  min_max[3] = positions.row(1).maxCoeff();
  min_max[4] = positions.row(2).minCoeff();
  min_max[5] = positions.row(2).maxCoeff();

  return min_max;
}

template<typename T>
void Tree<T>::buildTree(Node<T>* node, 
  const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, 
  const Eigen::Vector<T,Eigen::Dynamic>& masses,
  const std::vector<int>& indices,
  const std::vector<T>& max_min){

  if (indices.size() == 1) {
    // Only have one particle therefore are in the basecase
    node->diam = 0;
    node->m_tot = masses(indices[0]);
    node->com = positions.col(indices[0]);
    for (int i = 0; i < 8; ++i) {
      node->children[i] = nullptr;
    }

    return;
  }
  
  T half_x = 0.5 * (max_min[0] + max_min[1]);
  T half_y = 0.5 * (max_min[2] + max_min[3]);
  T half_z = 0.5 * (max_min[4] + max_min[5]);

  node->diam = std::sqrt((max_min[0] - max_min[1]) * (max_min[0] - max_min[1]) + (max_min[2] - max_min[3]) * (max_min[2] - max_min[3]) + (max_min[4] - max_min[5]) * (max_min[4] - max_min[5]));

  std::vector<std::vector<int>> octant_indices(8);
  int octant = 0;

  node->m_tot = 0;
  node->com = Eigen::Vector3<T>::Zero();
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

  for (int i = 0; i < 8; i++){
    if (octant_indices[i].size()){
      std::vector<T> new_max_min(6);

      new_max_min[0] = (i & 1) ? half_x : max_min[0];
      new_max_min[1] = (i & 1) ? max_min[1] : half_x;
      new_max_min[2] = (i >> 1 & 1) ? half_y : max_min[2];
      new_max_min[3] = (i >> 1 & 1) ? max_min[3] : half_y;
      new_max_min[4] = (i >> 2 & 1) ? half_z : max_min[4];
      new_max_min[5] = (i >> 2 & 1) ? max_min[5] : half_z;

      node->children[i] = new Node<T>();
      buildTree(node->children[i], positions, masses, octant_indices[i], new_max_min);
    } else {
      node->children[i] = nullptr;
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
  std::vector<Node<T>*> stack;
  stack.push_back(root_);
  T avg_mass = 0;
  int count = 0;

  // The final force vector
  Eigen::Vector3<T> force = Eigen::Vector3<T>::Zero();

  while (stack.size()) {
    // The node we are looking at
    Node<T>* current = stack.back();
    stack.pop_back();

    //std::cout << "New node with mass: " << current->m_tot << "\n";
    
    // Get the direction and distance squared
    Eigen::Vector3<T> direction = current->com - particle_position;
    T dist2 = direction.squaredNorm();

    // Note that here we check that if the distance between the two 
    // particles is smaller than some numerical precision, this is to filter
    // out the cases where we are calculating force with ourselves.
    if (dist2 < 100*std::numeric_limits<T>::epsilon()) {
      //std::cout << "Ourseves\n";
      continue;
    }

    T dist = std::sqrt(dist2);

    // Figure out if we can take this or have to go deeper
    //std::cout << current->diam << " " << dist << "\n";
    bool can_take = admissibility_condition(current->diam, dist);

    if (can_take) {
      //std::cout << "Are taking it\n";
      // Have to add the current force to the total force, note that we do not
      // multiply with the mass of the particle, but only do this at the end.
      T force_magni = current->m_tot / dist2;
      force += force_magni * (direction/dist);
      avg_mass += current->m_tot;
      count += 1;
    } else {
      // Cannot take it therefore we will add all its children to the stack
      for (Node<T>* child: current->children) {
        // The child only exists if it is not a nullptr.
        if (child) {
          stack.push_back(child);
        }
      }
    }
  }

  // We now multiply with the particle mass
  force *= particle_mass;
  std::cout << avg_mass/count << " ";
  return force;
}