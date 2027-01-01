# Msg123 documentation

## What Msg123 is

Msg123 is a multi-scale groundwater model: one phase, two resolutions, three dimensions. It
solves variably saturated flow on a coarse grid while representing subgrid-scale processes
within each cell, such as the relief of the land surface inside a cell.

The flow follows the Richards equation in three dimensions, for saturated and unsaturated
cells together, on a structured grid whose layers can follow the terrain. Retention and
relative permeability follow van Genuchten and Mualem.

The model includes recharge, precipitation and evapotranspiration, seepage at the ground
surface, rivers, lakes, wells and a sea boundary. It runs steady-state, long-term steady and
transient simulations, and it can continue a run from a restart file.

Msg123 is written in Fortran. It runs serially, with OpenMP, with MPI, with both, and with a
GPU through OpenACC.

## Contents

- [getting_started.md](getting_started.md): build the model and make a first run
- [building.md](building.md): compilers, build options, Docker
- [input_files.md](input_files.md): the input files and their layouts
- [namelist.md](namelist.md): every setting of the main file `msg123.main`
- [outputs.md](outputs.md): the output files and how to read them
- [model.md](model.md): the equations and the boundary conditions
- [numerics.md](numerics.md): the solver, and what to do when a run does not converge
- [parallel.md](parallel.md): OpenMP, MPI and GPU runs
- [restart.md](restart.md): writing a restart file and starting from it

## Reading order

To set up and run a model:

1. [getting_started.md](getting_started.md)
2. [input_files.md](input_files.md)
3. [namelist.md](namelist.md)
4. [outputs.md](outputs.md)

To understand what the model computes, and how: [model.md](model.md), then
[numerics.md](numerics.md).

For large or long runs: [parallel.md](parallel.md) and [restart.md](restart.md).

[building.md](building.md) is for when you need a build other than the default serial one.

## Version

These pages follow the latest minor version of Msg123 (now v1.10). The exact version is in
[CITATION.cff](../CITATION.cff). Where a behaviour changed in a minor version, the page says
which one.

## Conventions

- Lengths, elevations and heads are in metres. Heads are total heads: elevation plus
  pressure head
- Hydraulic conductivity is in m/s
- Recharge, precipitation and evapotranspiration are in mm/h. Well rates are in m³/day
- The cell indices are `i` along x, `j` along y and `k` along z. `x` grows with `i`, `y`
  falls as `j` grows, and `k = 1` is the top layer
- Settings, file names and values are written as `code`. A group of the main file is
  written as `&set_simulation`
- Messages are quoted as Msg123 writes them to `msg123_log.txt`
