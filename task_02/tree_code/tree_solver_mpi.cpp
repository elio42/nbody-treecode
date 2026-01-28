#include <iostream>
#include <fstream>
#include <chrono>
#include <algorithm>
#include <iomanip>
#include <numeric>
#include <random>
#include <mpi.h>

#include <Eigen/Core>

#include "tree.hpp"


template<typename T, typename F>
void gravityTreeSolver (int rank, int size, int ln, std::vector<int>& recvcounts, std::vector<int>& displs, std::vector<int>& recvcounts3, std::vector<int>& displs3, Eigen::Matrix<T, 3, Eigen::Dynamic>& particle_positions, Eigen::Matrix<T, 3, Eigen::Dynamic>& particle_velocities, const Eigen::Vector<T, Eigen::Dynamic>& particle_masses, F admissibility_condition, int n, T dt, T final_time);

int main(int argc, char** argv) {
  MPI_Init(&argc,&argv);
  
  int rank;
  int size;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  MPI_Comm_size(MPI_COMM_WORLD, &size);

  if (argc != 2) {
    std::cout << "Usage:\n";
    std::cout << argv[0] << " <input_filename>\n";
    exit(1);
  }

  
  int n = 0;
  int gn = 0;
  if (rank == 0) {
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

    n = std::stoi(s);
    file >> s >> s;
    gn = n;
    file.close();
  }

  MPI_Bcast(&gn, 1, MPI_INT, 0, MPI_COMM_WORLD);


  std::vector<int> recvcounts(size);
  std::vector<int> recvcounts3(size);
  std::vector<int> displs(size);
  std::vector<int> displs3(size);
  int s = 0;
  int s3 = 0;
  for (int i = 0; i < size; ++i) <%
    displs<:i:> = s;
    displs3[i] = s3;
    recvcounts<:i:> = (i < (gn % size) ? gn/size + 1 : gn/size);
    recvcounts3[i] = 3*recvcounts[i];
    s += recvcounts<:i:>;
    s3 += recvcounts3[i];
  %>
  int ln = recvcounts<:rank:>;
  int localstart = displs<:rank:>;
  
  // now we can start to read all the shit
  Eigen::Vector<double, Eigen::Dynamic> masses(n);
  Eigen::Matrix<double, 3, Eigen::Dynamic> positions(3, n);
  Eigen::Matrix<double, 3, Eigen::Dynamic> velocities(3,n);
  

  if (rank == 0) {
    std::string filename(argv[1]);
    std::ifstream file(filename);
    if (!file.is_open()) {
      std::cout << "Could not open the file: " << filename << "\n";
      exit(1);
    }
    std::string s;
    file >> s >> s >> s;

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
  }

  // Calculate the forces
  auto admissibility_condition = [](double diam, double dist)->bool {
    return diam/dist <= 0.0;
  };

  double dt = 1e-7;
  double final_time = 1e-3;
  
  gravityTreeSolver<double>(rank, size, ln, recvcounts, displs, recvcounts3, displs3, positions, velocities, masses, admissibility_condition, n, dt, final_time);

  MPI_Finalize();
  return 0;
}

template<typename T, typename F>
void gravityTreeSolver (int rank, int size, int ln, std::vector<int>& recvcounts, std::vector<int>& displs, std::vector<int>& recvcounts3, std::vector<int>& displs3, Eigen::Matrix<T, 3, Eigen::Dynamic>& particle_positions, Eigen::Matrix<T, 3, Eigen::Dynamic>& particle_velocities, const Eigen::Vector<T, Eigen::Dynamic>& particle_masses, F admissibility_condition, int n, T dt, T final_time) {
  // Full gravity tree solver using leapfrog integration
  float time = 0.0;
  int step = 0;
  Eigen::Vector<T, 3> force(3);
  Eigen::Matrix<T, 3, Eigen::Dynamic> acceleration(3, ln);
  Eigen::Matrix<T, 3, Eigen::Dynamic> pos_1_2(3, ln);
  Eigen::Matrix<T, 3, Eigen::Dynamic> v_1(3, ln);
  Eigen::Vector<T, Eigen::Dynamic> local_masses(ln);

  MPI_Scatterv(particle_masses.data(), recvcounts.data(), displs.data(), MPI_DOUBLE, local_masses.data(), ln, MPI_DOUBLE, 0, MPI_COMM_WORLD);

  MPI_Scatterv(particle_positions.data(), recvcounts3.data(), displs3.data(), MPI_DOUBLE, pos_1_2.data(), 3*ln, MPI_DOUBLE, 0, MPI_COMM_WORLD);
  MPI_Scatterv(particle_velocities.data(), recvcounts3.data(), displs3.data(), MPI_DOUBLE, v_1.data(), 3*ln, MPI_DOUBLE, 0, MPI_COMM_WORLD);


  while (time < final_time) {
    // use kick drift kick to make sure we only calc the force once per time step
    // drift 1: Update position by half step
    auto start = std::chrono::high_resolution_clock::now();
    
    if (step % 10 == 0) {
      MPI_Gatherv(v_1.data(), 3*ln, MPI_DOUBLE, particle_velocities.data(), recvcounts3.data(), displs3.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);
      if (rank == 0) {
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
    }

    pos_1_2 = pos_1_2 + 0.5 * dt * v_1;

    MPI_Gatherv(pos_1_2.data(), 3*ln, MPI_DOUBLE, particle_positions.data(), recvcounts3.data(), displs3.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);
    Tree<T> tree(particle_positions, particle_masses);
    tree.exchange(rank);

    
    int count = 0;
    for (int i = 0; i < ln; ++i) {
      force = tree.GetForceOnParticle(pos_1_2.col(i), local_masses(i), admissibility_condition, &count);
      acceleration.col(i) = force / local_masses(i);
      //std::cout << "Particle " << i << " acceleration: " << acceleration.col(i).transpose() << "\n";
    }
    

    // then, update velocity by full step
    v_1 = v_1 + dt * acceleration;
    // finally, update position by another half step
    pos_1_2 = pos_1_2 + 0.5 * dt * v_1;

    time += dt;

    MPI_Barrier(MPI_COMM_WORLD);
    if (rank == 0) {
      std::cout << std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::high_resolution_clock::now() - start).count() << "\n";
    }
    step++;
  }
}
