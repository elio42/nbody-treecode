#include <iostream>

#include <Eigen/Core>

#include "tree.hpp"


int main() {

  // Create some dummy particles
  std::size_t n = 10;
  Eigen::Matrix<double,3,Eigen::Dynamic> positions = Eigen::Matrix<double, 3, Eigen::Dynamic>::Random(3,n);
  Eigen::Vector<double, Eigen::Dynamic> masses = Eigen::Vector<double, Eigen::Dynamic>::Constant(n, 1.);

  // Create the tree
  Tree<double> tree(positions, masses);

  // Calculate the forces
  auto admissibility_condition = [](double diam, double dist)->bool {
    return diam/dist < 0.01;
  };

  for (std::size_t i = 0; i < n; ++i) {
    Eigen::Vector3<double> f = tree.GetForceOnParticle(positions.col(i), masses(i), admissibility_condition);
    std::cout << "Force on particle " << i << ":\n" << f << "\n";
  }

  return 0;
}