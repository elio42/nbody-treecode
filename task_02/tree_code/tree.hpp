#include "tree.h"

template<typename T>
Tree<T>::Tree(const Eigen::Matrix<T,3,Eigen::Dynamic>& positions, const Eigen::Vector<T,Eigen::Dynamic>& masses) {

}


template<typename T>
template<typename F>
Eigen::Vector3<T> Tree<T>::GetForceOnParticle(const Eigen::Vector3<T>& particle_position, T particle_mass, F admissibility_condition) {
  return Eigen::Vector3<T>::Constant(0);
}