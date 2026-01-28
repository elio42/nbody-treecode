#include <iostream>
#include <fstream>
#include <chrono>
#include <algorithm>
#include <iomanip>
#include <numeric>
#include <random>
#include <cmath>

#include <Eigen/Core>

#include "tree.hpp"

void profile();
void profile_error(const Eigen::Vector<double, Eigen::Dynamic>& masses, const Eigen::Matrix<double, 3, Eigen::Dynamic>& positions);

int main(int argc, char** argv) {

  if (argc != 2) {
    std::cout << "Usage:\n";
    std::cout << argv[0] << " <input_filename>\n";
    exit(1);
  }

  std::string filename(argv[1]);
  std::ifstream file(filename);
  if (!file.is_open()) {
    std::cout << "Could not open the file: " << filename << "\n";
    exit(1);
  }
  std::string s;
  file >> s;
  // we start with a hashtag
  s.erase(0,1);


  //profile();
  //return 0;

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


  //profile_error(masses, positions);
  //exit(0);
  // Create the tree
  auto start = std::chrono::high_resolution_clock::now();
  Tree<double> tree(positions, masses);
  auto end = std::chrono::high_resolution_clock::now();
  int t_tree = std::chrono::duration_cast<std::chrono::milliseconds>(end-start).count();
  int max_d = tree.walk();
  

  // Calculate the forces
  auto admissibility_condition = [](double diam, double dist)->bool {
    return diam/dist <= 0.1;
  };


  std::ofstream out_file("forces.txt");
  start = std::chrono::high_resolution_clock::now();
  int tot_count = 0;
  for (std::size_t i = 0; i < n; ++i) {
    int count = 0;
    Eigen::Vector3<double> f = tree.GetForceOnParticle(positions.col(i), masses(i), admissibility_condition, &count);
    out_file << positions(0,i) << " " << positions(1,i) << " " << positions(2,i) << " " << f(0) << " " << f(1) << " " << f(2) << "\n";
    tot_count += count;
  }
  end = std::chrono::high_resolution_clock::now();
  int t_force =std::chrono::duration_cast<std::chrono::milliseconds>(end-start).count();
  out_file.close();
  std::cout << std::setw(15) << n << std::setw(15) << max_d << std::setw(15) << (double)tot_count << std::setw(15) << t_tree << std::setw(15) << t_force << "\n";


  return 0;
}


void profile() {
  std::cout << std::setw(15) << "n" << std::setw(15) << "d_max" << std::setw(15) << "n_nodes" << std::setw(15) << "t_tree" << std::setw(15) << "t_force\n";
  for (int i = 13; i <= 18; ++i){
    int ln = (int)std::pow(2,i);

    Eigen::Matrix<double, 3, Eigen::Dynamic> local_positions = Eigen::Matrix<double,3,Eigen::Dynamic>::Random(3,ln);
    Eigen::Vector<double, Eigen::Dynamic> local_masses = Eigen::Vector<double, Eigen::Dynamic>::Constant(ln,1);

    // Create the tree
    auto start = std::chrono::high_resolution_clock::now();
    Tree<double> tree(local_positions, local_masses);
    auto end = std::chrono::high_resolution_clock::now();
    int t_tree = std::chrono::duration_cast<std::chrono::milliseconds>(end-start).count();
    int max_d = tree.walk();
    

    // Calculate the forces
    auto admissibility_condition = [](double diam, double dist)->bool {
      return diam/dist < 0.1;
    };

    start = std::chrono::high_resolution_clock::now();
    int tot_count = 0;
    for (std::size_t i = 0; i < ln; ++i) {
      
      int count = 0;
      Eigen::Vector3<double> f = tree.GetForceOnParticle(local_positions.col(i), local_masses(i), admissibility_condition, &count);
      //out_file << positions(0,i) << " " << positions(1,i) << " " << positions(2,i) << " " << f(0) << " " << f(1) << " " << f(2) << "\n";
      tot_count += count;
    }
    end = std::chrono::high_resolution_clock::now();
    int t_force =std::chrono::duration_cast<std::chrono::milliseconds>(end-start).count();
    std::cout << std::setw(15) << ln << std::setw(15) << max_d << std::setw(15) << (double)tot_count << std::setw(15) << t_tree << std::setw(15) << t_force << "\n";

  }
}

void profile_error(const Eigen::Vector<double, Eigen::Dynamic>& masses, const Eigen::Matrix<double, 3, Eigen::Dynamic>& positions) {
  std::ifstream ref_file("../../../task_01/forces.txt");
  int n = positions.cols();
  Eigen::Matrix<double, 3, Eigen::Dynamic> ref_forces(3, n);
  std::string s;
  for (int i = 0; i < n; ++i) {
    ref_file >> s >> s >> s;
    
    ref_file >> s;
    ref_forces(0,i) = -std::stod(s);
    ref_file >> s;
    ref_forces(1,i) = -std::stod(s);
    ref_file >> s;
    ref_forces(2,i) = -std::stod(s);
  }


  Tree<double> tree(positions, masses);

  std::cout << std::setw(15) << "admis" << std::setw(15) << "rmse_x" << std::setw(15) << "rmse_y" << std::setw(15) << "rmse_z" << std::setw(15) << "rmse\n";
  for (int i = 1; i <= 10; ++i) {
    double admis = 1./std::pow((double)2, i);
    auto admissibility_condition = [=](double diam, double dist)->bool {
      return diam/dist <= admis;
    };

    double rmse_x = 0;
    double rmse_y = 0;
    double rmse_z = 0;
    double rmse = 0;
    for (std::size_t i = 0; i < n; ++i) {
      int count = 0;
      Eigen::Vector3<double> f = tree.GetForceOnParticle(positions.col(i), masses(i), admissibility_condition, &count);
      double dx = ref_forces(0, i) - f(0);
      double dy = ref_forces(1, i) - f(1);
      double dz = ref_forces(2, i) - f(2);
      rmse_x += std::abs(dx) / std::abs(ref_forces(0,i));
      rmse_y += std::abs(dy) / std::abs(ref_forces(1,i));
      rmse_z += std::abs(dz) / std::abs(ref_forces(2,i));
      rmse += std::sqrt(dx*dx + dy*dy + dz*dz) / std::sqrt(ref_forces(0,i)*ref_forces(0,i) + ref_forces(1,i)*ref_forces(1,i) + ref_forces(2,i)*ref_forces(2,i));
    }
    rmse_x = rmse_x/n;
    rmse_y = rmse_y/n;
    rmse_z = rmse_z/n;
    rmse = rmse/n;

    std::cout << std::setw(15) << admis << std::setw(15) << rmse_x << std::setw(15) << rmse_y << std::setw(15) << rmse_z << std::setw(15) << rmse <<  "\n";
  }

  
}