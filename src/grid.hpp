#pragma once

#include <vector>
#include <cmath>

namespace cfd {

/** 2D grid for LBM: dimensions and submerged obstacle mask */
class Grid {
public:
  Grid(int nx, int ny);

  int nx() const { return nx_; }
  int ny() const { return ny_; }
  int n_cells() const { return nx_ * ny_; }

  /** Linear index (i, j) -> idx */
  int idx(int i, int j) const { return j * nx_ + i; }

  /** True if cell (i,j) is fluid, false if obstacle */
  bool is_fluid(int i, int j) const { return !obstacle_[idx(i, j)]; }
  bool is_fluid(int idx_lin) const { return !obstacle_[idx_lin]; }

  /** Set a circular obstacle in the domain */
  void set_circular_obstacle(double cx, double cy, double radius);

  /** Set a rectangular obstacle */
  void set_rectangular_obstacle(int x0, int y0, int x1, int y1);

  const std::vector<bool>& obstacle() const { return obstacle_; }

private:
  int nx_, ny_;
  std::vector<bool> obstacle_;
};

} // namespace cfd
