#pragma once

#include "grid.hpp"
#include <vector>

namespace cfd {

/** D2Q9 Lattice Boltzmann model (9 velocities in 2D) */
class LBM {
public:
  LBM(const Grid& grid);

  /** Physical parameters */
  void set_viscosity(double nu);           // kinematic viscosity
  void set_inflow_velocity(double u_max);  // inlet velocity (Poiseuille-like)

  /** One time step: collision + streaming + boundary conditions */
  void step();

  /** Output fields (after step): density and velocity (ux, uy) */
  double rho(int i, int j) const;
  double ux(int i, int j) const;
  double uy(int i, int j) const;

  /** For export: data pointers (row-major, ny x nx) */
  const std::vector<double>& rho_data() const { return rho_; }
  const std::vector<double>& ux_data() const { return ux_; }
  const std::vector<double>& uy_data() const { return uy_; }

private:
  void collide();
  void stream();
  void apply_bounce_back();
  void apply_inflow_outflow();
  void compute_macroscopic();

  const Grid& grid_;
  int nx_, ny_;
  double tau_;       // relaxation time (related to nu)
  double u_inflow_;  // inlet velocity

  // D2Q9: 9 populations per cell
  static constexpr int Q = 9;
  std::vector<double> f_;     // f[idx*Q + q]
  std::vector<double> f_tmp_; // for streaming

  // Macroscopic quantities
  std::vector<double> rho_, ux_, uy_;

  // D2Q9 weights and velocity vectors
  static const double w_[Q];
  static const int cx_[Q], cy_[Q];
  static const int opposite_[Q];
};

} // namespace cfd
