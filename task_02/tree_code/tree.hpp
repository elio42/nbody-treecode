#pragma once

#include "tree.h"


#include <limits>
#include <vector>

template<typename T>
Tree<T>::Tree(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, const Eigen::Vector<T,Eigen::Dynamic>& masses) {

}


template<typename T>
template<typename F>
Eigen::Vector3<T> Tree<T>::GetForceOnParticle(const Eigen::Vector3<T>& particle_position, T particle_mass, F admissibility_condition) {
  // We will use a standart DFS algorithm in order to traverse the tree and
  // figure out all the multipoles.

  // The stack we use for the DFS algorithm
  std::vector<Node<T>*> stack;
  stack.push_back(root_);

  // The final force vector
  Eigen::Vector3<T> force = Eigen::Vector3<T>::Zero();

  while (stack.size()) {
    // The node we are looking at
    Node<T>* current = stack.back();
    stack.pop_back();
    
    // Get the direction and distance squared
    Eigen::Vector3<T> direction = current->com - particle_position;
    T dist2 = direction.squaredNorm();

    // Note that here we check that if the distance between the two 
    // particles is smaller than some numerical precision, this is to filter
    // out the cases where we are calculating force with ourselves.
    if (dist2 < 100*std::numeric_limits<T>::epsilon()) {
      continue;
    }

    T dist = std::sqrt(dist2);

    // Figure out if we can take this or have to go deeper
    bool can_take = admissibility_condition(current->diam, dist);

    if (can_take) {
      // Have to add the current force to the total force, note that we do not
      // multiply with the mass of the particle, but only do this at the end.
      T force_magni = current->m_tot / dist2;
      force += force_magni * (direction/dist);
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

  return force;
}