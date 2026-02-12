#include "grid.hpp"

namespace cfd {

Grid::Grid(int nx, int ny) : nx_(nx), ny_(ny), obstacle_(nx * ny, false) {}

void Grid::set_circular_obstacle(double cx, double cy, double radius) {
  const double r2 = radius * radius;
  for (int j = 0; j < ny_; ++j) {
    for (int i = 0; i < nx_; ++i) {
      double dx = (i + 0.5) - cx;
      double dy = (j + 0.5) - cy;
      if (dx * dx + dy * dy <= r2)
        obstacle_[idx(i, j)] = true;
    }
  }
}

void Grid::set_rectangular_obstacle(int x0, int y0, int x1, int y1) {
  for (int j = y0; j < y1 && j < ny_; ++j) {
    for (int i = x0; i < x1 && i < nx_; ++i) {
      if (i >= 0 && j >= 0)
        obstacle_[idx(i, j)] = true;
    }
  }
}

} // namespace cfd
