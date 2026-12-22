# Parallel runs

Msg123 can use several CPU cores with OpenMP, several processes with MPI, both together, or
an NVIDIA GPU with OpenACC. The kind of parallelism is chosen when you build; see
[building.md](building.md). The input files and the outputs are the same for every build.

## Choosing a build

- `PARA=Serial`: one core. The simplest build, and the reference for the others
- `PARA=OpenMP`: several cores of one machine. Start here for a faster run
- `PARA=MPI`: several processes, on one machine or on several machines
- `PARA=Hybrid`: MPI processes, each with several OpenMP threads
- `ACC=on`: an NVIDIA GPU, for some solver settings

## OpenMP

Build with `make PARA=OpenMP`. Set the number of threads with `OMP_NUM_THREADS` before the
run:

```bash
export OMP_NUM_THREADS=8
/path/to/Msg123/msg123
```

If `OMP_NUM_THREADS` is not set, the OpenMP library chooses the number of threads, usually
one for each core.

## MPI

Build with `make PARA=MPI`. Start the run with the launcher of your MPI library, for example:

```bash
mpirun -np 4 /path/to/Msg123/msg123
```

- The grid is split between the processes by columns: all the cells of a column are on the
  same process
- The split follows the calculation regions of `&set_calc_reg` (see
  [namelist.md](namelist.md#set_calc_reg))
- The `calg` output lists the cells of each process (see
  [outputs.md](outputs.md#calculation-cell-list))
- All the processes write to the same output files. Only the first process writes the log
  file, the convergence file, the `mass` file and the `calg` file

## Hybrid

Build with `make PARA=Hybrid`. Set the number of threads for each process, then start the
processes:

```bash
export OMP_NUM_THREADS=4
mpirun -np 4 /path/to/Msg123/msg123
```

Keep the number of processes times the number of threads at or below the number of cores.
How your MPI library places the processes and threads on the cores depends on the library;
see its documentation.

## GPU with OpenACC

Build with nvfortran, with one process:

```bash
make COMPILER=nvfortran ACC=on
```

`GPU_CC` chooses the GPU to build for, and `ACC_SUM` how sums are added on the GPU; see
[building.md](building.md#acc).

The GPU is used only with these settings in `&set_solution` (see
[namelist.md](namelist.md#linear-solver)):

```fortran
precon_type=0
dilu_type=1
```

`dilu_type = 1` is not the default, so you must set it. With other settings, the same
executable runs on the CPU.

The log file says which one it uses:

```
The Newton iteration runs on the GPU (OpenACC).
```

or

```
The Newton iteration runs on the CPU. The GPU needs precon_type = 0 and dilu_type = 1.
```

On the GPU run:

- the Newton iteration
- since v1.4.0, the output terms of each time step: `mass`, and the flows `rivr`, `lakr`,
  `sufr`, `dunr`, `horr`, `seal`, `rech` and `well`

The other work, such as reading the input and writing the files, runs on the CPU. The
output terms are summed on the GPU and copied to the CPU only when they are written.

## Reproducibility across builds

- `Serial` and `OpenMP` give the same results, for any number of threads. The sums in the
  solver are added in blocks of a fixed length, in a fixed order, so the number of threads
  does not change them
- With MPI, the results change slightly with the number of processes, because each process
  adds its own part of a sum before the parts are combined. The time steps can also come out
  differently. Compare MPI runs only with the same number of processes
- An MPI run with one process gives the same results as `Serial`. A `Hybrid` run gives the
  same results as an MPI run with the same number of processes, for any number of threads
- With `ACC=on` and `ACC_SUM=ordered`, the GPU adds the sums of the solver in the CPU order.
  The terms of the equations are still computed on the GPU, so the results can differ from
  a CPU build in the last digits. To compare, build the CPU version with the same compiler,
  `make COMPILER=nvfortran ACC=off`, and use `CONTRACT=off` in both builds. In the
  developers' tests the heads differed by less than 1e-9 m, and the time steps were the same
- With `ACC=on` and `ACC_SUM=fast` (the default), the results differ slightly more from a CPU
  build. In the developers' tests, two runs of the same build on the same GPU gave the same
  results, but OpenACC does not promise this

For the effect of the compiler and of `CONTRACT`, see
[building.md](building.md#reproducible-results).
