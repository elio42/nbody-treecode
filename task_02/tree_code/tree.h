#pragma once
#include <Eigen/Core>


template<typename T>
struct Node {
  // We have 8 potential children, if a child is nullptr it means it does not exist.
  Node* children[8];

  // Additionally we store some information which we then need later on.
  Eigen::Vector3<T> com; // Center of mass.
  T m_tot; // The total mass of this.
  T diam; // The diameter of the box, we need this in order to figure out if we can use this as approx.
};


template<typename T>
class Tree {
  private:
  std::vector<T> findMaxMin(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions);

  void buildTree(Node<T>* node, 
    const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, 
    const Eigen::Vector<T,Eigen::Dynamic>& masses,
    const std::vector<int>& indices,
    const std::vector<T>& max_min);

  public:
  // Constructor takes sequence of points and generates the tree
  Tree(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, const Eigen::Vector<T,Eigen::Dynamic>& masses);

  /**
   * This function will go though the tree and return the force that is acting on a particle.
   * 
   * @note We have to think about how we handle that we do not calculate self interactions.
   * Could add some index of the particle, or easier just check distance and if too small then do not caluclate.
   *
   * @tparam F Functional with signature bool(T,T) 
   * 
   * @param particle_position Position of the particle for which we want to calculate the force.
   * @param particle_mass The mass of this particle for which we want to do the calculations
   * @param admissibilty_condition A functional which takes as input the diameter of a box and its
   * distance and returns if the adimissibily condition is meat or not.
   */
  template<typename F>
  Eigen::Vector3<T> GetForceOnParticle(const Eigen::Vector3<T>& particle_position, T particle_mass, F admissibility_condition);

  private:
  Node<T>* root_;
};