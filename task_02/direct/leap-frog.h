#pragma once
#include <array>
#include <cmath>
#include <Kokkos_Core.hpp>
#include <fstream>

template <typename T>
class LeapFrog <%
  
  bool velocityFull;

public:
  const double eps = 1.04049e-05;
  const double G = 1; //6.67430;

  template <typename V>
  KOKKOS_FUNCTION
  void partf(const V& state, int globali, int locali, int j) const <%
    T dx = state.x(j) - state.x(globali);
    T dy = state.y(j) - state.y(globali);
    T dz = state.z(j) - state.z(globali);
    T dist2 = dx*dx + dy*dy + dz*dz;
    T dist = Kokkos::sqrt(dist2);
    
    Kokkos::atomic_add(&state.fx(locali), dx/dist*state.m(j)/(dist2 + eps));
    Kokkos::atomic_add(&state.fy(locali), dy/dist*state.m(j)/(dist2 + eps));
    Kokkos::atomic_add(&state.fz(locali), dz/dist*state.m(j)/(dist2 + eps));
  %>

  template <typename V>
  KOKKOS_FUNCTION
  void partv(const V& state, int globali, int locali, T gdth) const <%
    state.vx(locali) += gdth * state.fx(locali);
    state.vy(locali) += gdth * state.fy(locali);
    state.vz(locali) += gdth * state.fz(locali);
    state.fx(locali) = 0;
    state.fy(locali) = 0;
    state.fz(locali) = 0;
  %>

  template <typename V>
  KOKKOS_FUNCTION
  void partp(const V& state, int globali, int locali, T dt) const <%
    state.x(globali) += dt * state.vx(locali);
    state.y(globali) += dt * state.vy(locali);
    state.z(globali) += dt * state.vz(locali);
  %>

  LeapFrog () : velocityFull(true)<%%>

  template <typename V>
  void step(V& state, T dt) <%
    T gdth = G*dt/2.;
    T gdt = G*dt;
    T cdt;
    
    Kokkos::parallel_for("main loop 1", Kokkos::MDRangePolicy<Kokkos::Rank<2>>({0 ,0}, {state.localnp, state.np}),
      KOKKOS_CLASS_LAMBDA (int locali, int j){
        int globali = locali + state.localstart;
        if (globali != j) <%
          // Go through this and the 6 periodic boundaries
          this->partf<V>(state, globali, locali, j);
          
        %>
      }
    );
    /*
    std::ofstream file("out/forces.txt");
    for (int i = 0; i < state.localnp; ++i) {
      file << state.localx(i) << "\t" << state.localy(i) << "\t" << state.localz(i) << "\t";
      file << state.m(i)*state.fx(i) << "\t";
      file << state.m(i)*state.fy(i) << "\t";
      file << state.m(i)*state.fz(i) << "\n";
    }
    file.close();
    exit(0);
    */
    if (velocityFull) <%
      cdt = gdth;
      velocityFull = false;
    %> else <%
      cdt = gdt;
    %>

    Kokkos::parallel_for("main loop up v 1", state.localnp,
      KOKKOS_CLASS_LAMBDA (int locali){
        int globali = locali + state.localstart;
          // Go through this and the 6 periodic boundaries
          this->partv<V>(state, globali, locali, cdt);
      }
    );

    
    Kokkos::parallel_for("main loop 2", state.localnp,
      KOKKOS_CLASS_LAMBDA (int locali){
        int globali = locali + state.localstart;
          // Go through this and the 6 periodic boundaries
          this->partp<V>(state, globali, locali, dt);
      }
    );
    
  %>
%>;