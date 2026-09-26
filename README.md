# 2D CFD Simulator

C++ simulator for **fluid flow around a submerged object**, based on the **Lattice Boltzmann Method (LBM)** with the **D2Q9** model (9 velocity directions in 2D).

## Description

- **Grid**: rectangular domain with an obstacle (circular or rectangular).
- **Equations**: incompressible fluid, Navier–Stokes approximation via LBM.
- **Boundary conditions**: inlet with parabolic velocity profile, zero-gradient outlet, **no-slip** on the obstacle (bounce-back).
- **Output**: VTK files to visualize density, velocity, and velocity magnitude (e.g. with ParaView).

## Requirements

- C++17 compiler (MSVC, GCC, Clang)
- CMake 3.14+

## Build

```bash
mkdir build
cd build
cmake ..
cmake --build .
```

On Windows with Visual Studio:

```powershell
mkdir build
cd build
cmake .. -G "Visual Studio 17 2022" -A x64
cmake --build . --config Release
```

## Run

From the `build` folder (or project root if the executable is there):

```bash
./cfd_simulator
```

(or `cfd_simulator.exe` on Windows).  
This creates `output_500.vtk`, `output_1000.vtk`, … and `output_finale.vtk`.

## Visualization

1. Open [ParaView](https://www.paraview.org/).
2. **File → Open** and select a `.vtk` file.
3. Click **Apply** in the Properties panel.
4. For the vector field: use the **Glyph** filter (or **Slice** / **Streamline** for streamlines).

## Parameters (in `src/main.cpp`)

- **nx, ny**: number of cells in x and y.
- **reynolds**: Reynolds number (default ≈ 50).
- **u_max**: maximum inlet velocity.
- **max_steps**: time steps.
- **Obstacle**: `grid.set_circular_obstacle(cx, cy, radius)` or `grid.set_rectangular_obstacle(x0, y0, x1, y1)`.

## Code structure

- `src/grid.hpp`, `src/grid.cpp`: 2D grid and obstacle mask.
- `src/lbm.hpp`, `src/lbm.cpp`: D2Q9 LBM (BGK collision, streaming, bounce-back, inlet/outlet).
- `src/main.cpp`: time loop and VTK export.

## License

This project is licensed under the [MIT License](LICENSE).
