#include <iostream>
#include <vector>
#include <cmath>
#include <iomanip>
#include <array>
#include <fstream>
#include <sstream>
#include <iomanip>
#include <Kokkos_Core.hpp>
#include <H5hut.h>

#include "leap-frog.h"
#include "state.h"

#include <random>



/*
Units are:
distance: pac
mass: solar mass
time: year
*/
int main (int argc, char** argv) <%
  MPI_Init(&argc,&argv);
  Kokkos::initialize(argc,argv);
  { 

    double dt = 1e-7;
    double T = 1e-2;
    double t = 0;
    double save_interval = 1e-6;
    int np = 0;

    int rank;
    int size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    std::vector<int> recvcounts(size);
    std::vector<int> displs(size);

    // rank 0 will read the input file
    Kokkos::View<double*, Kokkos::HostSpace> ihm("input_m");
    Kokkos::View<double*, Kokkos::HostSpace> ihx("input_x");
    Kokkos::View<double*, Kokkos::HostSpace> ihy("input_y");
    Kokkos::View<double*, Kokkos::HostSpace> ihz("input_z");
    Kokkos::View<double*, Kokkos::HostSpace> ihvx("input_vx");
    Kokkos::View<double*, Kokkos::HostSpace> ihvy("input_vy");
    Kokkos::View<double*, Kokkos::HostSpace> ihvz("input_vz");
    if (rank == 0) {
      std::string filename(argv[1]);
      std::ifstream file(filename);
      std::string s;
      file >> s;
      // we start with a hashtag
      s.erase(0,1);

      np = std::stoi(s);
      file >> s >> s;
      // now we can start to read all the shit
      Kokkos::resize(ihm, np);
      Kokkos::resize(ihx, np);
      Kokkos::resize(ihy, np);
      Kokkos::resize(ihz, np);
      Kokkos::resize(ihvx, np);
      Kokkos::resize(ihvy, np);
      Kokkos::resize(ihvz, np);

      for (int i = 0; i < np; ++i) {
        file >> s;
        ihm(i) = std::stod(s);
      }

      for (int i = 0; i < np; ++i) {
        file >> s;
        ihx(i) = std::stod(s);
      }

      for (int i = 0; i < np; ++i) {
        file >> s;
        ihy(i) = std::stod(s);
      }

      for (int i = 0; i < np; ++i) {
        file >> s;
        ihz(i) = std::stod(s);
      }

      for (int i = 0; i < np; ++i) {
        file >> s;
        ihvx(i) = std::stod(s);
      }

      for (int i = 0; i < np; ++i) {
        file >> s;
        ihvy(i) = std::stod(s);
      }

      for (int i = 0; i < np; ++i) {
        file >> s;
        ihvz(i) = std::stod(s);
      }
    }

    MPI_Bcast(&np, 1, MPI_INT, 0, MPI_COMM_WORLD);

    int s = 0;
    for (int i = 0; i < size; ++i) <%
      displs<:i:> = s;
      recvcounts<:i:> = i < (np % size) ? np/size + 1 : np/size;
      s += recvcounts<:i:>;
    %>
    int localnp = recvcounts<:rank:>;
    int localstart = displs<:rank:>;
    int localend = localstart + localnp;

    for (int r = 0; r < size; ++r) <%
      if (r == rank) <%
        std::cout << "rank: " << r << " localnp: " << localnp << "\n";
      %>
      MPI_Barrier(MPI_COMM_WORLD);
    %> 

    Kokkos::View<double*> test("test", 5);
    MPI_Bcast(test.data(), 5, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    LeapFrog<double> inter;
    State state(np, localnp, localstart);
    
    
    Kokkos::View<double*> vx("vx", np);
    Kokkos::View<double*> vy("vy", np);
    Kokkos::View<double*> vz("vz", np);
    // All the positions
    if (rank == 0) <%
      Kokkos::deep_copy(state.m, ihm);
      
      Kokkos::deep_copy(state.x, ihx);
      Kokkos::deep_copy(state.y, ihy);
      Kokkos::deep_copy(state.z, ihz);
      
      Kokkos::deep_copy(vx, ihvx);
      Kokkos::deep_copy(vy, ihvy);
      Kokkos::deep_copy(vz, ihvz);
    %>
    std::cout << "ihsaiduas\n";
    MPI_Bcast(state.m.data(), np, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(state.x.data(), np, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(state.y.data(), np, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(state.z.data(), np, MPI_DOUBLE, 0, MPI_COMM_WORLD); 

    // All the velocities
    std::cout << "saiodias\n";
    MPI_Scatterv(vx.data(), recvcounts.data(), displs.data(), MPI_DOUBLE, state.vx.data(), localnp, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Scatterv(vy.data(), recvcounts.data(), displs.data(), MPI_DOUBLE, state.vy.data(), localnp, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Scatterv(vz.data(), recvcounts.data(), displs.data(), MPI_DOUBLE, state.vz.data(), localnp, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    
    std::cout << "ijuzfguhiok\n";
    Kokkos::View<double*, Kokkos::HostSpace> hx("hx", localnp);
    Kokkos::View<double*, Kokkos::HostSpace> hy("hy", localnp);
    Kokkos::View<double*, Kokkos::HostSpace> hz("hz", localnp);
    Kokkos::View<double*, Kokkos::HostSpace> hvx("hvx", localnp);
    Kokkos::View<double*, Kokkos::HostSpace> hvy("hvy", localnp);
    Kokkos::View<double*, Kokkos::HostSpace> hvz("hvz", localnp);

    int n = T/dt;
    int save_step = save_interval/dt;

    auto prop = H5CreateFileProp();
    auto com = MPI_COMM_WORLD;
    H5SetPropFileMPIOCollective(prop, &com);
    h5_file_t file = H5OpenFile("out/data.h5part", H5_O_WRONLY, prop);
    
    // Write all the attributes to file
    H5WriteFileAttribFloat64(file, "T", &T, 1);
    H5WriteFileAttribFloat64(file, "dt", &dt, 1);
    H5WriteFileAttribFloat64(file, "save_interval", &save_interval, 1);

    std::cout << save_step << "\n";
    for(int i = 0; i < n; ++i) <%
      t = i*dt;

      if (i % save_step == 0) {
        Kokkos::deep_copy(hx, state.localx);
        Kokkos::deep_copy(hy, state.localy);
        Kokkos::deep_copy(hz, state.localz);
        Kokkos::deep_copy(hvx, state.vx);
        Kokkos::deep_copy(hvy, state.vy);
        Kokkos::deep_copy(hvz, state.vz);

        H5SetStep(file, i/save_step);
        H5PartSetNumParticles (file, localnp);
        H5WriteStepAttribFloat64(file, "t", &t, 1);

        H5PartWriteDataFloat64 (file, "x", hx.data());
        H5PartWriteDataFloat64 (file, "y", hy.data());
        H5PartWriteDataFloat64 (file, "z", hz.data());
        
        H5PartWriteDataFloat64 (file, "vx", hvx.data());
        H5PartWriteDataFloat64 (file, "vy", hvy.data());
        H5PartWriteDataFloat64 (file, "vz", hvz.data());
      }

      if (rank == 0) <%
        int c = 100;
        if (i % (n/c) == 0) {
          std::cout << i/(n/c)*(100/c) << "% done\n";
        }
      %>
      // perform step
      
      inter.step<State>(state, dt); 
      

      // perform mpi exchange
      
      MPI_Allgatherv(MPI_IN_PLACE, localnp, MPI_DOUBLE, state.x.data(), recvcounts.data(), displs.data(), MPI_DOUBLE, MPI_COMM_WORLD);
      MPI_Allgatherv(MPI_IN_PLACE, localnp, MPI_DOUBLE, state.y.data(), recvcounts.data(), displs.data(), MPI_DOUBLE, MPI_COMM_WORLD);
      MPI_Allgatherv(MPI_IN_PLACE, localnp, MPI_DOUBLE, state.z.data(), recvcounts.data(), displs.data(), MPI_DOUBLE, MPI_COMM_WORLD);
      
    %>
    

    
  }
  Kokkos::finalize();
  MPI_Finalize();
  return 0;
%>