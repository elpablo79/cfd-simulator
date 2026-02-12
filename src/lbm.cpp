#include "lbm.hpp"
#include <algorithm>
#include <cmath>

namespace cfd {

// D2Q9: weights
const double LBM::w_[Q] = {
  4.0/9.0,   // 0: (0,0)
  1.0/9.0, 1.0/9.0, 1.0/9.0, 1.0/9.0,  // 1-4: axes
  1.0/36.0, 1.0/36.0, 1.0/36.0, 1.0/36.0  // 5-8: diagonals
};

// velocity vectors (cx, cy) for each direction q
const int LBM::cx_[Q] = { 0, 1, 0, -1,  0, 1, -1, -1,  1 };
const int LBM::cy_[Q] = { 0, 0, 1,  0, -1, 1,  1, -1, -1 };

// opposite direction index (for bounce-back)
const int LBM::opposite_[Q] = { 0, 3, 4, 1, 2, 7, 8, 5, 6 };

LBM::LBM(const Grid& grid)
  : grid_(grid), nx_(grid.nx()), ny_(grid.ny()),
    tau_(1.0), u_inflow_(0.1),
    f_(nx_ * ny_ * Q, 0.0), f_tmp_(nx_ * ny_ * Q, 0.0),
    rho_(nx_ * ny_, 1.0), ux_(nx_ * ny_, 0.0), uy_(nx_ * ny_, 0.0) {

  // Initialize equilibrium with rho=1, u=0
  for (int j = 0; j < ny_; ++j) {
    for (int i = 0; i < nx_; ++i) {
      int k = grid_.idx(i, j);
      if (grid_.is_fluid(k)) {
        for (int q = 0; q < Q; ++q)
          f_[k * Q + q] = w_[q];
      }
    }
  }
}

void LBM::set_viscosity(double nu) {
  // nu = c_s^2 * (tau - 0.5) * dt, with c_s^2 = 1/3, dt = 1
  tau_ = 3.0 * nu + 0.5;
  if (tau_ < 0.51) tau_ = 0.51;
}

void LBM::set_inflow_velocity(double u_max) {
  u_inflow_ = u_max;
}

void LBM::step() {
  collide();
  stream();
  apply_bounce_back();
  apply_inflow_outflow();
  compute_macroscopic();
}

void LBM::collide() {
  for (int j = 0; j < ny_; ++j) {
    for (int i = 0; i < nx_; ++i) {
      int k = grid_.idx(i, j);
      if (!grid_.is_fluid(k)) continue;

      double r = rho_[k], ux = ux_[k], uy = uy_[k];
      double u2 = ux*ux + uy*uy;

      for (int q = 0; q < Q; ++q) {
        double cu = cx_[q] * ux + cy_[q] * uy;
        double feq = w_[q] * r * (1.0 + 3.0*cu + 4.5*cu*cu - 1.5*u2);
        f_tmp_[k * Q + q] = f_[k * Q + q] - (1.0/tau_) * (f_[k * Q + q] - feq);
      }
    }
  }
  std::swap(f_, f_tmp_);
}

void LBM::stream() {
  // Initial copy (for cells not overwritten)
  f_tmp_ = f_;
  for (int j = 0; j < ny_; ++j) {
    for (int i = 0; i < nx_; ++i) {
      int k = grid_.idx(i, j);
      if (!grid_.is_fluid(k)) continue;
      for (int q = 0; q < Q; ++q) {
        int i2 = (i + cx_[q] + nx_) % nx_;
        int j2 = (j + cy_[q] + ny_) % ny_;
        int k2 = grid_.idx(i2, j2);
        if (grid_.is_fluid(k2))
          f_tmp_[k2 * Q + q] = f_[k * Q + q];
        else
          f_tmp_[k * Q + opposite_[q]] = f_[k * Q + q];  // bounce-back
      }
    }
  }
  std::swap(f_, f_tmp_);
}

void LBM::apply_bounce_back() {
  // Bounce-back already applied during streaming
}

void LBM::apply_inflow_outflow() {
  // Inlet: x=0, parabolic profile (channel), velocity u_inflow_ at centre
  // Outlet: x=nx-1, outflow (Zou-He or copy)
  for (int j = 0; j < ny_; ++j) {
    double y_norm = (j + 0.5) / ny_;
    double u = 4.0 * u_inflow_ * y_norm * (1.0 - y_norm);
    int k0 = grid_.idx(0, j);
    if (grid_.is_fluid(k0)) {
      rho_[k0] = 1.0;
      ux_[k0] = u;
      uy_[k0] = 0.0;
      // Zou-He inlet
      double rho_in = rho_[k0];
      f_[k0 * Q + 1] = f_[k0 * Q + 3] + (2.0/3.0)*rho_in*u;
      f_[k0 * Q + 5] = f_[k0 * Q + 7] - 0.5*(f_[k0 * Q + 2]-f_[k0 * Q + 4]) + (1.0/6.0)*rho_in*u;
      f_[k0 * Q + 8] = f_[k0 * Q + 6] + 0.5*(f_[k0 * Q + 2]-f_[k0 * Q + 4]) + (1.0/6.0)*rho_in*u;
    }
    int k1 = grid_.idx(nx_ - 1, j);
    if (grid_.is_fluid(k1)) {
      // Outflow: zero gradient (copy from inner cell)
      int k_in = grid_.idx(nx_ - 2, j);
      if (grid_.is_fluid(k_in)) {
        for (int q = 0; q < Q; ++q)
          f_[k1 * Q + q] = f_[k_in * Q + q];
      }
    }
  }
  compute_macroscopic();
}

void LBM::compute_macroscopic() {
  for (int j = 0; j < ny_; ++j) {
    for (int i = 0; i < nx_; ++i) {
      int k = grid_.idx(i, j);
      if (!grid_.is_fluid(k)) {
        rho_[k] = 0;
        ux_[k] = uy_[k] = 0;
        continue;
      }
      double r = 0, mx = 0, my = 0;
      for (int q = 0; q < Q; ++q) {
        double fq = f_[k * Q + q];
        r += fq;
        mx += cx_[q] * fq;
        my += cy_[q] * fq;
      }
      rho_[k] = r;
      ux_[k] = (r > 1e-12) ? (mx / r) : 0;
      uy_[k] = (r > 1e-12) ? (my / r) : 0;
    }
  }
}

double LBM::rho(int i, int j) const { return rho_[grid_.idx(i, j)]; }
double LBM::ux(int i, int j) const { return ux_[grid_.idx(i, j)]; }
double LBM::uy(int i, int j) const { return uy_[grid_.idx(i, j)]; }

} // namespace cfd
