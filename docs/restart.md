# Restart

Every run writes a restart file. It holds the heads of the calculated cells at one time, so
that a later run can start from them.

## When to use a restart

- To start a transient run from a steady state. Run `sim_type = -1` first, then start the
  transient run from its restart file
- To split a long transient run into parts. Each part starts where the previous one ended
- To go on after a run stopped. The restart file holds the last state that was written
  before the stop
- To change a setting from a given time on, for example a solver setting

## Writing a restart file

The restart file is `rest_<type>_<sim_name>.bin` (see
[outputs.md](outputs.md#file-names)). It is always written; you do not list it in
`out_list`.

When it is written is set by `rest_time` and `rest_unit` in `&set_out_time` and
`&set_out_unit`, as for the other outputs (see [namelist.md](namelist.md#set_out_time)):

- `rest_time = 0` (the default): after every converged time step
- `rest_time = N`: every `N` units of `rest_unit`, with the same limits as the other
  outputs
- `rest_time = -1`: at the end of the run only

It is also written at the end of every run that finishes.

Each write replaces the previous one, so the file holds only the latest state. To keep the
state at several times, run in parts and copy the file after each part.

## File format

The file is a plain stream of 8-byte real numbers (real64), with no record markers, in the
byte order of the machine:

1. the time, in the `calc_unit` of the run that wrote it
2. the total head (m) of each calculated cell
3. the next time step, in the same `calc_unit`. It is `0` after a steady-state run

The file has `8 × (n + 2)` bytes, where `n` is the number of calculated cells in the whole
grid. Sea cells and inactive cells are not in it.

The heads are in the order of the cell number `i + nx × (j − 1) + nx × ny × (k − 1)`,
smallest first. The order is the same for every build, so a file written by an MPI run can
be read by a run without MPI, or with another number of processes, and the other way. Do
not use the cell numbers of the `calg` file of an MPI run for this order: they are counted
separately in each process.

A run coupled with other models (the ILS build) must be restarted with the same number of
processes. The coupler has its own restart files, one for each process
(`ici.RESTART.*.MSG.PE*****`), and the run stops when some of them are missing.

A file without the last value, the next time step (`8 × (n + 1)` bytes), is also read. The
first time step is then `init_step`. A file of any other size stops the run:

```
Error!! Initial file size does not match calculation cells.
```

The file has no other grid information. Read it only in a run with the same grid and the
same calculation region. A known limitation: a file without the next time step has the same
size as a file with it from a grid with one calculated cell less, so Msg123 cannot tell the
two apart.

## Starting from a restart file

Give the restart file in `&set_init`, and choose the start time with `stime_type` in
`&set_calc_time` (see [namelist.md](namelist.md#set_calc_time)):

```fortran
&set_calc_time
stime_type=1
sdate=2020,1,1,0,0,0
edate=2021,1,1,0,0,0
calc_unit='HOU'
/
&set_init
init_type=0
init_file='rest_tran_part1.bin'
init_unit='HOU'
/
```

`stime_type`:

- `0`: start at time 0 from the heads in the file. The time in the file is not used. Use
  this to start a new run from a steady state
- `1`: start at the time in the file, with the next time step in the file. If that step is
  `0`, as after a steady-state run, the first step is `init_step`
- `2`: start at the time in the file, with `init_step` as the first time step

`init_unit` is the `calc_unit` of the run that wrote the file. With `stime_type` `1` or `2`
it is required; without it the run stops with:

```
Error!! Specify initial unit in main file.
```

With `stime_type = 0`, an empty `init_unit` means `calc_unit`.

In a transient run, time is counted from `sdate`. The time in the restart file is also
counted from the `sdate` of the run that wrote it. So keep `sdate` the same in all the
parts of a run, and change only `edate`. The new run ends at `edate`.

The water level on the ground surface is not in the file. It is set from the heads in the
file.

The output times of the new run go on from the start time. The head file starts with the
heads at that time, and the outputs that are summed over time start from zero.

## Forcing after a restart

With `stime_type` `1` or `2` in a transient run, give the same time-series files as in the
first part, counted from the same `sdate`. Each series skips its blocks that end at or
before the start time. The block that holds the start time is used from the start time on.
If a series ends at or before the start time, its last block is kept, as in a run that goes
on past the end of a series (see [input_files.md](input_files.md#time-series)).

With `stime_type = 0`, the forcing starts from its first block, as in any new run.

## Common mistakes

- Reading and writing the same file. With the same `sim_name` in the same directory, the
  new run would write its restart file under the name it reads from, and the file is
  emptied when the run opens it for writing. The run stops instead:

  ```
  Error!! Initial file is the same as output restart file.
  ```

  Copy or rename the restart file first, or use a new `sim_name`
- A wrong `init_unit`. The time and the time step in the file are read in this unit, so a
  wrong unit moves the start time
- A changed `sdate`. The start date of the new run is its `sdate` plus the time in the
  file
- A changed grid or calculation region. Only the size of the file is checked, so a grid
  with the same number of calculated cells is not caught
- Expecting the restart file to hold more than the heads. The time step history, the
  outputs that are summed over time and the forcing are not in it
