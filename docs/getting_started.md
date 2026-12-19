# Getting started

This page takes you from the source code to a first run: build a serial executable, prepare
a run directory, run the model and check that it finished.

## Requirements

- Linux or macOS
- GNU make
- A Fortran compiler. gfortran is the default

Other compilers, MPI and GPU builds are described in [building.md](building.md).

## Get the source

```bash
git clone https://github.com/Msg123-Dev/Msg123.git
cd Msg123
```

## Build a serial executable

```bash
cd make
make
```

This builds with gfortran, in release mode, without parallelism. The executable `msg123`
is written to the top directory of the repository, next to `README.md`.

To build with OpenMP instead, run `make PARA=OpenMP`. All the build options are in
[building.md](building.md).

## Prepare a run directory

Msg123 reads its settings from a file named `msg123.main` in the directory where it is
started. It takes no command-line arguments, so each case needs its own directory:

```
case1/
 ├─ msg123.main       settings (Fortran namelist groups)
 ├─ case1.grid        grid
 ├─ case1.clas        classification
 ├─ case1.retn        retention parameters
 ├─ case1.parm        hydraulic parameters
 └─ case1.list        time-series list, and the forcing files it names
```

The file names other than `msg123.main` are your choice; the main file names them. Paths in
the main file are relative to the run directory. The files are described in
[input_files.md](input_files.md), and every setting of the main file in
[namelist.md](namelist.md).

## A minimal example

A small example will be added here.

## Run the model

Start the executable from the run directory:

```bash
cd case1
/path/to/Msg123/msg123
```

For an OpenMP build, set the number of threads first, for example
`export OMP_NUM_THREADS=8`. For MPI and GPU runs, see [parallel.md](parallel.md).

Msg123 writes its progress and its errors to `msg123_log.txt` in the run directory. The
terminal shows little: when the run stops on an error, it shows only `ERROR STOP 1`, and the
exit status is 1. Look in the log file for the reason.

## Check the results

A run that finished ends its log file with the run times and the end date:

```
Time loop cpu time :    1.234567E+01 (sec)

Total cpu time :    1.245678E+01 (sec)

Run end date and time(yyyy/mm/dd hh:mm:ss) : 2026/12/18 10:53:52
```

A run that stopped ends with a line that starts with `Error!!`, for example:

```
Error!! Open msg123 main file.
```

If some time steps did not converge and were accepted (`noconv_type = 1`), the log file has
a warning for each of them, and a count before the run times:

```
Warning!! Simulation convergence failure occurred 3 time(s).
```

A run always writes three files, named after `sim_type` and `sim_name`:

- `conv_<type>_<name>.txt`: the convergence history of each time step
- `head_<type>_<name>.bin`: the heads, in binary
- `rest_<type>_<name>.bin`: the restart file

`<type>` is `stat`, `long` or `tran` for `sim_type` `-1`, `0` or `1`. How to read these
files, and the other outputs you can ask for, is in [outputs.md](outputs.md).

## Next steps

- [input_files.md](input_files.md): the input files and their layouts
- [namelist.md](namelist.md): every setting of the main file
- [outputs.md](outputs.md): the output files and how to read them
- [model.md](model.md): the equations and the boundary conditions
- [numerics.md](numerics.md): the solver, and what to do when a run does not converge
- [parallel.md](parallel.md): OpenMP, MPI and GPU runs
- [restart.md](restart.md): continuing a run from a restart file
