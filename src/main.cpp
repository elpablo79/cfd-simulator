/**
 * 2D CFD simulator: flow around a submerged obstacle
 * Method: Lattice Boltzmann (LBM) D2Q9
 * Output: VTK files for visualization (e.g. ParaView)
 */

#include "lbm.hpp"
#include <fstream>
#include <iomanip>
#include <iostream>
#include <string>

namespace {

void write_vtk(const std::string& path, const cfd::Grid& grid,
               const cfd::LBM& lbm, int step) {
  const int nx = grid.nx(), ny = grid.ny();
  std::ofstream f(path);
  if (!f) {
    std::cerr << "Error opening " << path << '\n';
    return;
  }
  f << "# vtk DataFile Version 3.0\n";
  f << "CFD step " << step << "\nASCII\nDATASET RECTILINEAR_GRID\n";
  f << "DIMENSIONS " << nx << " " << ny << " 1\n";

  f << "X_COORDINATES " << nx << " double\n";
  for (int i = 0; i < nx; ++i) f << (i + 0.5) << " ";
  f << "\nY_COORDINATES " << ny << " double\n";
  for (int j = 0; j < ny; ++j) f << (j + 0.5) << " ";
  f << "\nZ_COORDINATES 1 double\n0\n";

  f << "POINT_DATA " << (nx * ny) << "\n";

  f << "SCALARS density double 1\nLOOKUP_TABLE default\n";
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      f << lbm.rho(i, j) << "\n";

  f << "SCALARS obstacle int 1\nLOOKUP_TABLE default\n";
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      f << (grid.is_fluid(i, j) ? 0 : 1) << "\n";

  f << "VECTORS velocity double\n";
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i)
      f << lbm.ux(i, j) << " " << lbm.uy(i, j) << " 0\n";

  f << "SCALARS velocity_magnitude double 1\nLOOKUP_TABLE default\n";
  for (int j = 0; j < ny; ++j)
    for (int i = 0; i < nx; ++i) {
      double ux = lbm.ux(i, j), uy = lbm.uy(i, j);
      f << std::sqrt(ux*ux + uy*uy) << "\n";
    }
  std::cout << "Written " << path << "\n";
}

} // namespace

int main() {
  const int nx = 200;
  const int ny = 80;
  const double reynolds = 50.0;  // characteristic Reynolds number
  const double u_max = 0.1;     // maximum inlet velocity
  const int max_steps = 10000;
  const int vtk_interval = 500;

  std::cout << "=== CFD Simulator - Flow around obstacle ===\n";
  std::cout << "Grid " << nx << " x " << ny << "\n";
  std::cout << "Re ~ " << reynolds << ", u_in = " << u_max << "\n\n";

  cfd::Grid grid(nx, ny);
  // Circular obstacle (radius ~10 cells)
  double cx = nx * 0.35;
  double cy = ny * 0.5;
  double radius = ny * 0.15;
  grid.set_circular_obstacle(cx, cy, radius);
  std::cout << "Circular obstacle: center (" << cx << ", " << cy << "), radius " << radius << "\n\n";

  cfd::LBM lbm(grid);
  // Viscosity: Re = U*L/nu -> nu = U*L/Re (L = obstacle diameter)
  double L = 2.0 * radius;
  double nu = u_max * L / reynolds;
  lbm.set_viscosity(nu);
  lbm.set_inflow_velocity(u_max);

  for (int step = 0; step <= max_steps; ++step) {
    lbm.step();
    if (step % 500 == 0)
      std::cout << "Step " << step << "\n";
    if (step % vtk_interval == 0 && step > 0) {
      std::string path = "output_";
      path += std::to_string(step);
      path += ".vtk";
      write_vtk(path, grid, lbm, step);
    }
  }

  write_vtk("final_output.vtk", grid, lbm, max_steps);
  std::cout << "\nSimulation complete. Open .vtk files with ParaView.\n";
  return 0;
}
