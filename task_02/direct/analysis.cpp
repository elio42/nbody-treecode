#include <H5hut.h>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <vector>
#include <iostream>

#include <Kokkos_Core.hpp>

template< class T, int N>
struct ReduceArray {
  T data[N];

  KOKKOS_INLINE_FUNCTION ReduceArray() { 
    for (int i = 0; i < N; i++ ) {
      data[i] = 0;
    }
  }
  KOKKOS_INLINE_FUNCTION ReduceArray(const ReduceArray& rhs) { 
    for (int i = 0; i < N; i++ ){
      data[i] = rhs.data[i];
    }
  }
  KOKKOS_INLINE_FUNCTION ReduceArray& operator += (const ReduceArray& src) {
    for ( int i = 0; i < N; i++ ) {
      data[i] += src.data[i];
    }
    return *this;
  }
};

namespace Kokkos { //reduction identity must be defined in Kokkos namespace
   template<>
   struct reduction_identity<ReduceArray<double,2>> {
      KOKKOS_FORCEINLINE_FUNCTION static ReduceArray<double,2> sum() {
         return ReduceArray<double,2>();
      }
   };
}



int main(int argc, char** argv) <%

  Kokkos::initialize(argc,argv);
  {
    //H5AbortOnError ();
    const double G = 1;

    std::string filename =  argv<:1:>;
    h5_file_t file = H5OpenFile(filename.c_str(), H5_O_RDONLY, H5_PROP_DEFAULT);

    int e;
    if((e = H5CheckFile(file)) != H5_SUCCESS) <%
      std::cout << "file could not be opened: " << e << "\n";
      exit(e);
    %>

    H5SetStep(file, 0);
    int np = H5PartGetNumParticles(file);
    // read all the attributes
    int nt = H5GetNumSteps(file);
    std::cout << "np: " << np << "\n";
    std::cout << "nt " << nt << "\n";

    int n = 500;
    int s = nt / n;

    Kokkos::View<double*> x("x", np);
    Kokkos::View<double*> y("y", np);
    Kokkos::View<double*> z("z", np);
    Kokkos::View<double*> vx("vx", np);
    Kokkos::View<double*> vy("vy", np);
    Kokkos::View<double*> vz("vz", np);

    auto hx = Kokkos::create_mirror_view(x);
    auto hy = Kokkos::create_mirror_view(y);
    auto hz = Kokkos::create_mirror_view(z);
    auto hvx = Kokkos::create_mirror_view(vx);
    auto hvy = Kokkos::create_mirror_view(vy);
    auto hvz = Kokkos::create_mirror_view(vz);

    std::ofstream outfile("analysis.csv");
    outfile << std::setw(15) << "t" << std::setw(15) << "kin" << std::setw(15) << "pot" << std::setw(15) << "tot" << std::setw(15) << "vavg" << std::setw(15) << "davg\n"; 

    for (int t = 0; t < n; ++t) <%
      int timestep = t*s;
      H5SetStep(file, timestep);
      std::cout << t << " -> " << timestep << ": " << np << "\n";
      double actualt;
      H5ReadStepAttribFloat64(file, "t", &actualt);

      H5PartReadDataFloat64(file, "x", hx.data());
      H5PartReadDataFloat64(file, "y", hy.data());
      H5PartReadDataFloat64(file, "z", hz.data());
      H5PartReadDataFloat64(file, "vx", hvx.data());
      H5PartReadDataFloat64(file, "vy", hvy.data());
      H5PartReadDataFloat64(file, "vz", hvz.data());

      Kokkos::deep_copy(x, hx);
      Kokkos::deep_copy(y, hy);
      Kokkos::deep_copy(z, hz);
      Kokkos::deep_copy(vx, hvx);
      Kokkos::deep_copy(vy, hvy);
      Kokkos::deep_copy(vz, hvz);

      ReduceArray<double,2> pot_davg;
      ReduceArray<double,2> kin_vavg;
      
      Kokkos::parallel_reduce("double reduction", Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0 ,0}, {np, np}),
        KOKKOS_LAMBDA (int i, int j, ReduceArray<double,2>& local_redu){
          if (i != j) {
            double r = std::sqrt(std::pow(x(i) - x(j), 2) + std::pow(y(i) - y(j), 2) + std::pow(z(i) - z(j), 2));
            local_redu.data[0] += 1. / r;
            local_redu.data[1] += r;
          }
        },
        Kokkos::Sum<ReduceArray<double,2>>(pot_davg)
      );

      Kokkos::parallel_reduce("singe reduction", np,
        KOKKOS_LAMBDA (int i, ReduceArray<double,2>& local_redu) {
          double v = std::sqrt(vx(i)*vx(i) + vy(i)*vy(i) + vz(i)*vz(i));
          local_redu.data[0] += v*v;
          local_redu.data[1] += v;
        },
        Kokkos::Sum<ReduceArray<double,2>>(kin_vavg)
      );

      pot_davg.data[0] *= -G;
      kin_vavg.data[0] *= 0.5;
      kin_vavg.data[1] /= np;
      pot_davg.data[1] /= 0.5*((double)np*np - np);

      double pot = pot_davg.data[0];
      double davg = pot_davg.data[1];
      double kin = kin_vavg.data[0];
      double vavg = kin_vavg.data[1];

      outfile << std::setw(15) << actualt << std::setw(15) << kin << std::setw(15) << pot << std::setw(15) << kin + pot << std::setw(15) << vavg << std::setw(15) << davg << "\n";
    %>
  }
  Kokkos::finalize();
  return 0;
%>