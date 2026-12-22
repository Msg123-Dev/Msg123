# Msg123: Multi-scale groundwater model — 1-phase, 2-resolution, 3-dimensional
Msg123 solves variably saturated flow on a coarse grid while representing subgrid-scale processes within each cell.

# Quick Start on Unix/Linux
This quickstart shows how to build and run the model with a minimal example.

### Requirements
- Linux or macOS
- GNU make
- Fortran compiler (one of the following)
  - gfortran 11.4.0
  - ifx 2025.3.2 (Intel Fortran Compiler)
  - ifort 2021.11.1 (Intel Fortran Compiler Classic, not checked recently)
  - nvfortran 26.1 (NVIDIA HPC SDK, for GPU runs)

### Clone
```bash
git clone git@github.com:Msg123-Dev/Msg123.git
cd Msg123
```

## Build
```bash
cd make
make
```

This builds a serial executable `msg123` with gfortran in the top directory. Choose the
compiler, the mode and the parallelism with make arguments, for example:

```bash
make PARA=OpenMP
make COMPILER=ifx PARA=MPI
make COMPILER=nvfortran ACC=on
make MODE=debug
```

See [docs/building.md](docs/building.md).

## Usage
See [docs/getting_started.md](docs/getting_started.md).

## Documentation
See [docs/README.md](docs/README.md).

## Citation
If you use this model, please cite:  
See CITATION.cff.

## License
This project is licensed under the GNU Lesser General Public License v3.0 or later (LGPL-3.0-or-later).
