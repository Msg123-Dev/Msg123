# Building

Msg123 is built with GNU make from the `make/` directory. You choose the compiler, the
build mode and the kind of parallelism with arguments on the `make` command line. You do
not need to edit the makefile.

```bash
cd make
make                                  # gfortran, release, serial
make PARA=OpenMP                      # shared-memory parallel
make COMPILER=ifx PARA=MPI            # Intel ifx with MPI
make COMPILER=nvfortran ACC=on        # NVIDIA GPU with OpenACC
make MODE=debug                       # checks for bugs; much slower
```

From the top of the repository, `make -C make PARA=OpenMP` does the same.

## Requirements

- Linux or macOS
- GNU make and bash
- One Fortran compiler from the table below
- For `PARA=MPI` or `PARA=Hybrid`: an MPI library that provides the `mpif90` wrapper
- For `ACC=on`: the NVIDIA HPC SDK and an NVIDIA GPU

Compiler versions in use by the developers:

| Compiler | Version | Notes |
|---|---|---|
| gfortran | 11.4.0 | Ubuntu 22.04. The reference builds and the Docker image use this version |
| ifx | 2025.3.2 | Intel Fortran Compiler |
| ifort | 2021.11.1 | Intel Fortran Compiler Classic. Not checked recently. Intel has deprecated ifort; use ifx |
| nvfortran | 26.1 | NVIDIA HPC SDK. Needed for GPU builds |

The code also builds on macOS (arm64) with gfortran 16.2.0 from Homebrew.

## Make options

Each option is a `NAME=value` argument. Values are case sensitive.

### COMPILER

The Fortran compiler. It also selects the compiler flags.

- `gfortran` (default)
- `ifort`
- `ifx`
- `nvfortran`

With `PARA=MPI` or `PARA=Hybrid`, make calls `mpif90` instead of the compiler itself, but the
flags still follow `COMPILER`. Make sure your `mpif90` wraps the compiler you name here.

### MODE

- `release` (default): optimized build (`-O3`)
- `debug`: no optimization, with array bound checks, floating-point traps and a backtrace on
  errors. Use it to find the cause of a crash, not for production runs

### PARA

- `Serial` (default): one process, one thread
- `OpenMP`: one process, several threads
- `MPI`: several processes. The grid is split between processes by columns
- `Hybrid`: MPI and OpenMP together

An empty value (`PARA=`) is also accepted and builds a serial executable. The Docker image
uses it.

See [parallel.md](parallel.md) for how to run each kind.

### CONTRACT

Floating-point contraction: whether the compiler may fuse a multiply and an add into one
instruction (FMA).

- `fast` (default): the compiler decides
- `off`: no fused multiply-add (`-ffp-contract=off` for gfortran, `-no-fma` for ifort and
  ifx, `-Mnofma` for nvfortran)

FMA changes the last bits of the results. Use `off` when you compare runs and need the
differences to come from the inputs, not from the compiler.

### ACC

GPU offload with OpenACC.

- `off` (default)
- `on`: needs `COMPILER=nvfortran` and `PARA=Serial`

An `ACC=on` build uses the GPU only with some solver settings. With them, the GPU computes
the Newton iteration and, since v1.4.0, the output terms of each step (`mass` and the flows
`rivr`, `lakr`, `sufr`, `dunr`, `horr`, `seal`, `rech` and `well`). See
[parallel.md](parallel.md).

### GPU_CC

The GPU to compile for. Used only with `ACC=on`.

- `native` (default): the GPU in the machine that builds
- `all`: every GPU the compiler supports
- a compute capability, for example `80`

Make does not check this value. It goes to the compiler as `-gpu=cc<value>`.

### ACC_SUM

How sums are added on the GPU. Used only with `ACC=on`.

- `fast` (default): 128 threads share each block sum
- `ordered`: the sums are added in the same order as on the CPU

Use `ordered` when you compare GPU results with a CPU build.

## Combinations that stop the build

Make stops before compiling when an option has a value that is not listed on this page.
The message names the option:

```
COMPILER must be gfortran, ifort, ifx or nvfortran.
MODE must be release or debug.
PARA must be Serial, OpenMP, MPI or Hybrid.
CONTRACT must be fast or off.
ACC must be on or off.
ACC_SUM must be fast or ordered.
```

A value of two or more words also stops. So does an empty value, except for `PARA` (see
[PARA](#para)). For example, `make PARA=openmp` (lower case) stops with the third message. Make prints the
message with the makefile line in front and `Stop.` at the end.

Make also stops when `ACC=on` is used with another compiler or another `PARA`:

```
ACC=on needs COMPILER=nvfortran.
ACC=on needs PARA=Serial.
```

## Output locations

- The executable is `msg123` at the top of the repository (`../msg123` from `make/`). Every
  build writes the same file, so the last build replaces the previous one. Copy or rename it
  if you want to keep several builds.
- Object and module files go to `make/obj_temp_<MODE>_<PARA>_<CONTRACT>`, with `_acc` added
  for `ACC=on` and `_ordered` for `ACC_SUM=ordered`. Builds that differ in these options do
  not share object files.
- The directory name does not include `COMPILER` or `GPU_CC`. Instead, the file
  `build_flags` in the directory records the compiler and its flags. When they differ from
  the last build in that directory, make rebuilds every file there.
- The makefile does not track the dependencies between Fortran modules. If you change the
  source, run `make cleanobj` before you build again.

## Cleaning

- `make clean`: removes every `obj_temp*` directory, the executable and any `*.mod` file in
  `make/`
- `make cleanobj`: removes only the object directory of the options you give, for example
  `make cleanobj PARA=OpenMP`

## Docker

To build and run Msg123 in a container, see [DOCKER.md](../DOCKER.md). The image is built with
gfortran on Ubuntu 22.04 and takes `PARA` and `MODE`. It has no GPU build.

## Reproducible results

Results can differ in the last digits between compilers, compiler versions, optimization
levels and machines. Do not expect bit-for-bit equal results from two different machines.

- To compare runs on one machine, use the same executable for all of them
- `CONTRACT=off` removes the differences that come from fused multiply-add
- With `ACC=on`, `ACC_SUM=ordered` adds the sums of the solver in the CPU order. The results
  can still differ from a CPU build in the last digits, because the terms of the equations
  are computed on the GPU. See [parallel.md](parallel.md#reproducibility-across-builds)
