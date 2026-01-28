#include <iostream>
#include <fstream>
#include <chrono>
#include <algorithm>
#include <iomanip>
#include <numeric>
#include <random>

#include <Eigen/Core>

#include "tree.hpp"


template<typename T, typename F>
void gravityTreeSolver (Eigen::Matrix<T, 3, Eigen::Dynamic>& particle_positions, Eigen::Matrix<T, 3, Eigen::Dynamic>& particle_velocities, const Eigen::Vector<T, Eigen::Dynamic>& particle_masses, F admissibility_condition, int n, T dt, T final_time);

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

  int n = std::stoi(s);
  file >> s >> s;
  // now we can start to read all the shit
  Eigen::Vector<double, Eigen::Dynamic> masses(n);
  Eigen::Matrix<double, 3, Eigen::Dynamic> positions(3, n), velocities(3, n);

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

  for (int i = 0; i < n; i++) {
    file >> s;
    velocities(0,i) = std::stod(s);
  }

  for (int i = 0; i < n; i++) {
    file >> s;
    velocities(1,i) = std::stod(s);
  }

  for (int i = 0; i < n; i++) {
    file >> s;
    velocities(2,i) = std::stod(s);
  }

  // Calculate the forces
  auto admissibility_condition = [](double diam, double dist)->bool {
    return diam/dist <= 0.0;
  };

  double dt = 1e-7;
  double final_time = 1e-3;
  
  gravityTreeSolver<double>(positions, velocities, masses, admissibility_condition, n, dt, final_time);

  return 0;
}

template<typename T, typename F>
void gravityTreeSolver (Eigen::Matrix<T, 3, Eigen::Dynamic>& particle_positions, Eigen::Matrix<T, 3, Eigen::Dynamic>& particle_velocities, const Eigen::Vector<T, Eigen::Dynamic>& particle_masses, F admissibility_condition, int n, T dt, T final_time) {
  // Full gravity tree solver using leapfrog integration
  float time = 0.0;
  int step = 0;
  Eigen::Vector<T, 3> force(3);
  Eigen::Matrix<T, 3, Eigen::Dynamic> acceleration(3, n);
  Eigen::Matrix<T, 3, Eigen::Dynamic> pos_1_2(3, n);
  Eigen::Matrix<T, 3, Eigen::Dynamic> v_1(3, n);

  auto stop = std::chrono::high_resolution_clock::now();

  while (time < final_time) {
    // use kick drift kick to make sure we only calc the force once per time step
    // drift 1: Update position by half step
    pos_1_2 = particle_positions + 0.5 * dt * particle_velocities;

    Tree<T> tree(pos_1_2, particle_masses);
    int count = 0;

    auto start = std::chrono::high_resolution_clock::now();
    std::cout << "Time for everything else: " << std::chrono::duration_cast<std::chrono::milliseconds>(start - stop).count() << "\n";
    #pragma omp parallel for private(force) schedule(dynamic)
    for (int i = 0; i < n; ++i) {
      force = tree.GetForceOnParticle(pos_1_2.col(i), particle_masses(i), admissibility_condition, &count);
      acceleration.col(i) = force / particle_masses(i);
      //std::cout << "Particle " << i << " acceleration: " << acceleration.col(i).transpose() << "\n";
    }
    stop = std::chrono::high_resolution_clock::now();
    std::cout << "Time for force calc: " << std::chrono::duration_cast<std::chrono::milliseconds>(stop - start).count() << "\n";

    // then, update velocity by full step
    v_1 = particle_velocities + dt * acceleration;
    // finally, update position by another half step
    particle_positions = pos_1_2 + 0.5 * dt * v_1;

    particle_velocities = v_1;

    time += dt;

    if (step % 10 == 0) {
      std::cout << "saving timestp #" << step << "\n";
      std::ofstream out_file("../out_data/output_" + std::to_string(step) + ".txt");
      for (int i = 0; i < n; ++i) {
        out_file << particle_positions(0, i) << " " 
        << particle_positions(1, i) << " " 
        << particle_positions(2, i) << " " 
        << particle_velocities(0, i) << " " 
        << particle_velocities(1, i) << " " 
        << particle_velocities(2, i) << "\n";
      }
      out_file.close();
    }

    step++;
  }
}
