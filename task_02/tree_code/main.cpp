#include <iostream>
#include <fstream>
#include <chrono>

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

  // Create the tree
  auto start = std::chrono::high_resolution_clock::now();
  Tree<double> tree(positions, masses);
  auto end = std::chrono::high_resolution_clock::now();
  std::cout << std::chrono::duration_cast<std::chrono::milliseconds>(end-start).count() << "\n";

  // Calculate the forces
  auto admissibility_condition = [](double diam, double dist)->bool {
    return diam/dist < 1;
  };

  std::ofstream out_file("forces.txt");
  int j = 0;
  int k = 100;
  int tot = 0;
  int c = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (i % k == 0) {
      j = i + k-1;
      start = std::chrono::high_resolution_clock::now();
    }
    Eigen::Vector3<double> f = tree.GetForceOnParticle(positions.col(i), masses(i), admissibility_condition);
    out_file << positions(0,i) << " " << positions(1,i) << " " << positions(2,i) << " " << f(0) << " " << f(1) << " " << f(2) << "\n";
    if (i == j) {
      end = std::chrono::high_resolution_clock::now();
      int dur =std::chrono::duration_cast<std::chrono::milliseconds>(end-start).count();
      std::cout << dur << "\n";
      tot += dur;
      c++;
    }
  }
  out_file.close();
  std::cout << tot/(double)c;
  return 0;
}