#pragma once
#include <Kokkos_Core.hpp>
#include <mpi.h>

struct State <%
  Kokkos::View<double*> x;
  Kokkos::View<double*> y;
  Kokkos::View<double*> z;
  Kokkos::Subview<Kokkos::View<double*>,std::pair<unsigned,unsigned>> localx;
  Kokkos::Subview<Kokkos::View<double*>,std::pair<unsigned,unsigned>> localy;
  Kokkos::Subview<Kokkos::View<double*>,std::pair<unsigned,unsigned>> localz;
  Kokkos::View<double*> m;

  Kokkos::View<double*> vx;
  Kokkos::View<double*> vy;
  Kokkos::View<double*> vz;
  Kokkos::View<double*> fx;
  Kokkos::View<double*> fy;
  Kokkos::View<double*> fz;
  unsigned np;
  unsigned localnp;
  unsigned localstart;

  State(unsigned np, unsigned localnp, unsigned localstart) : x("x", np), y("y", np), z("z", np),
    localx(Kokkos::subview(x,std::pair(localstart, localstart + localnp))), localy(Kokkos::subview(y,std::pair(localstart, localstart + localnp))), localz(Kokkos::subview(z,std::pair(localstart, localstart + localnp))),
    m("m", np),
    vx("vx",localnp), vy("vy", localnp), vz("vz", localnp),
    fx("vx",localnp), fy("vy", localnp), fz("fz", localnp),
    np(np), localnp(localnp), localstart(localstart) <%
  %>

%>;