#include <iostream>
#include <fstream>
#include <chrono>
#include <algorithm>
#include <iomanip>
#include <numeric>
#include <random>

#include <Eigen/Core>

#include "tree.hpp"


int main(int argc, char** argv) {

  std::string filename(argv[1]);
  std::ifstream file(filename);
  std::string s;
  file >> s;
  // we start with a hashtag
  s.erase(0,1);

  int n = std::stoi(s);
  file >> s >> s;
  // now we can start to read all the shit
  Eigen::Vector<double, Eigen::Dynamic> masses(n);
  Eigen::Matrix<double, 3, Eigen::Dynamic> positions(3, n);

  for (int i = 0; i < n; ++i) {
    file >> s;
    masses(i) = std::stod(s);
  }

  for (int i = 0; i < n; ++i) {
    file >> s;
    positions(0,i) = std::stod(s);
  }

  for (int i = 0; i < n; ++i) {
    file >> s;
    positions(1,i) = std::stod(s);
  }

  for (int i = 0; i < n; ++i) {
    file >> s;
    positions(2,i) = std::stod(s);
  }
  std::vector<int> range(n);
  std::iota(range.begin(), range.end(),0);

  std::cout << std::setw(15) << "n" << std::setw(15) << "t_tree" << std::setw(15) << "t_force\n";
  for (int i = 6; i <= 16; ++i){
    int ln = std::min((int)std::pow(2,i), n);
    std::vector<int> selection;
    std::sample(range.begin(), range.end(), std::back_inserter(selection), ln, std::mt19937 {std::random_device{}()});

    Eigen::Matrix<double, 3, Eigen::Dynamic> local_positions(3,ln);
    Eigen::Vector<double, Eigen::Dynamic> local_masses(ln);

    for (int j = 0; j < ln; ++j) {
      local_positions.col(j) = positions.col(selection[j]);
      local_masses(j) = masses(selection[j]);
    }

    // Create the tree
    auto start = std::chrono::high_resolution_clock::now();
    Tree<double> tree(local_positions, local_masses);
    auto end = std::chrono::high_resolution_clock::now();
    int t_tree = std::chrono::duration_cast<std::chrono::milliseconds>(end-start).count();

    // Calculate the forces
    auto admissibility_condition = [](double diam, double dist)->bool {
      return diam/dist < 1;
    };

    start = std::chrono::high_resolution_clock::now();
    for (std::size_t i = 0; i < ln; ++i) {

      Eigen::Vector3<double> f = tree.GetForceOnParticle(local_positions.col(i), local_masses(i), admissibility_condition);
      //out_file << positions(0,i) << " " << positions(1,i) << " " << positions(2,i) << " " << f(0) << " " << f(1) << " " << f(2) << "\n";
    }
    end = std::chrono::high_resolution_clock::now();
    int t_force =std::chrono::duration_cast<std::chrono::milliseconds>(end-start).count();
    
    std::cout << std::setw(15) << ln << std::setw(15) << t_tree << std::setw(15) << t_force << "\n";

  }
  return 0;
}