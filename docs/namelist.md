# Namelist reference

This page lists every setting of the main file `msg123.main`, group by group. The files the
settings point to are described in [input_files.md](input_files.md).

## How to read this page

Each group starts with its status:

- Required: the run stops if the group is missing
- Optional: leave the group out to use the defaults of all its settings

Each setting is listed with its type and its default. "No default" means that you must give
the setting: if you leave it out, the run stops, or the value is not usable. When a setting
takes a few fixed values, each value is on its own line.

Units:

- Lengths, elevations and heads are in metres
- Times are in the unit of `calc_unit` in `&set_calc_time`, unless the setting says otherwise

Settings that do not change the equations, only how hard Msg123 works to solve them, are in
`&set_solution` and `&set_amg`. Settings that change the equations, and so the answer, are
in `&set_scheme`.

The groups `&set_ils` and the build file `make/makefile_ils` belong to the ILS build only.
They are not covered here.

## &set_simulation

Required.

```fortran
&set_simulation
sim_type=1
sim_name='column'
/
```

`sim_type` (integer, no default): the kind of run.

- `-1`: steady state. One nonlinear solve with no time stepping
- `0`: long-term steady. Time steps from 0 to `end_time`, with each forcing held at the
  values of its first block
- `1`: transient. Time steps from `sdate` to `edate`, with forcing that changes in time

Any other value stops the run with `Specified wrong simulation type.`

`sim_name` (text, default empty): a name added to every output file name. See
[outputs.md](outputs.md#file-names).

## &set_calc_time

Required.

```fortran
&set_calc_time
stime_type=0
sdate=2020,1,1,0,0,0
edate=2020,12,31,0,0,0
calc_unit='HOU'
calen_type=0
/
```

`stime_type` (integer, no default): where the run starts.

- `0`: at time 0
- `1`: at the time stored in the initial file, with the next time step stored in a restart
  file
- `2`: at the time stored in the initial file, with `init_step` as the first time step

With `1` or `2` in a transient run, each forcing series skips the blocks that end at or
before the start time. See [restart.md](restart.md).

`sdate`, `edate` (6 integers, no default for `sim_type = 1`): the start and end date of a
transient run, as year, month, day, hour, minute, second. The end must be after the start.
They are ignored when `sim_type` is not `1`.

`end_time` (real, default 0): the end time, in `calc_unit`. Give it for `sim_type = 0`.
When `sim_type = 1` it is ignored, and the end comes from `sdate` and `edate`.

`calc_unit` (text, no default): the time unit of the run.

- `SEC`: second
- `MIN`: minute
- `HOU`: hour
- `DAY`: day
- `YEA`: year

`MON` cannot be used here. `init_step`, `min_tstep`, `max_tstep` and `end_time` are in this
unit, and so are the times written to the output files.

`calen_type` (integer, default 0): the calendar used for dates and for the units `MON` and
`YEA`.

- `0`: Gregorian, with leap years
- `1`: 365 days in every year

## &set_calc_reg

Required.

```fortran
&set_calc_reg
clas_file='model.clas'
calc_type=1
calcreg_name='aquifer'
inact_name='outside'
calcreg_neib=1
/
```

`clas_file` (text, default empty): the classification file. See
[input_files.md](input_files.md#classification-file). It is needed when `calc_type = 1`, and
when any input gives its values by class (type `1`).

`calc_type` (integer, no default): how each cell gets its region value. The values are
explained after the list of settings. Any other value, or leaving it out, stops the run
with `Error!! Input 0, 1, 3, 4, 5 or 6 for calc_type.`

- `0`: every cell of the grid is in region 1
- `1`: from the classes named in `calcreg_name` and `inact_name`
- `3`: a 2D text file with one region value for each column
- `4`: the same as `3`, in binary
- `5`: a 3D text file with one region value for each cell
- `6`: the same as `5`, in binary

`calcreg_name` (text, default empty):

- With `calc_type = 1`: class names separated by commas. The cells of the first class are
  region 1, those of the second class region 2, and so on
- With `calc_type` `3` to `6`: the path of the region file

`inact_name` (text, default empty): with `calc_type = 1`, the class whose cells are
inactive. If you give it, at least one cell must belong to it. Otherwise the run stops
with:

```
Error!! check the no calculation region name.
```

This catches a misspelled name.

`calcreg_neib` (integer, no default): whether water flows between different regions. Any
other value, or leaving it out, stops the run with `Error!! Input 0 or 1 for calcreg_neib.`

- `0`: no. Two cells in different regions are not connected
- `1`: yes. Cells are connected across region borders

Each cell gets one region value:

- a positive number: the region of the cell. The cell is calculated
- `0`: a sea cell. It is not calculated: its head is the sea level, given by `seal` in the
  time-series list (see [input_files.md](input_files.md#sea-level)). A cell with a positive
  value that is given a sea level also becomes a sea cell
- `-1`: an inactive cell. It is not part of the model

Every sea cell needs a sea level. If one has none, for example because no sea level is
given at all, the run stops with:

```
Error!! Null value in sea region.
```

With `calc_type = 1`, every cell starts as `0`. The classes are then applied in the order
they are written in the classification file, and a later class overwrites an earlier one
for the cells they share. A class named in `inact_name` sets its cells to `-1`, and a class
named in `calcreg_name` sets its cells to its region number. A cell that is in none of these
classes stays `0`, a sea cell. So, without a sea level, the named classes must cover the
whole grid.

A region file has the same layout as a data file of type 3, 4, 5 or 6 (see
[input_files.md](input_files.md#data-file-layouts)), but holds integers. Binary region files
are int32.

## &set_solution

Required. These settings control the solver. They do not change the equations; see
[numerics.md](numerics.md) for how they act.

```fortran
&set_solution
init_step=0.01
incr_multi=1.2
decr_multi=0.5
max_tstep=24.0
maxout_iter=20
criteria=1.0E-03
maxinn_iter=50
/
```

### Time step

These settings are not used when `sim_type = -1`.

`init_step` (real, no default): the first time step, in `calc_unit`. Give a positive value.

`incr_multi` (real, no default): the factor by which the time step grows after a step
converges. Give a value of 1 or more.

`decr_multi` (real, no default): the factor by which the time step shrinks before a step is
tried again. Give a value between 0 and 1.

`max_tstep` (real, default no limit): the longest time step, in `calc_unit`. Must be
positive.

`min_tstep` (real, default 0): the shortest time step, in `calc_unit`. When a failed step
would have to shrink below this length, the run stops, or goes on if `noconv_type = 1`.
Must be between 0 and `max_tstep`.

`tstep_type` (integer, default 0): how the next time step is chosen.

- `0`: after each converged step, multiply the time step by `incr_multi`
- `1`: choose by the number of outer iterations the step took. `incr_iter` or fewer:
  multiply by `incr_multi`. More than `decr_iter`: multiply by `decr_multi`. Between the
  two: keep the time step

`incr_iter`, `decr_iter` (integer, default 0): the bounds for `tstep_type = 1`. `0` means
`int(0.4 × maxout_iter)` and `int(0.8 × maxout_iter)`. Only for `tstep_type = 1`; giving
them with another `tstep_type` stops the run. `incr_iter` must not be larger than
`decr_iter`.

`dstor_max` (real, default 0): a target for the largest change of water storage in one
step, as a volume fraction. When it is positive, the next time step is also limited so
that the change stays near this target. `0` switches it off.

### Nonlinear iteration

`maxout_iter` (integer, default 20): the largest number of outer (nonlinear) iterations in
one time step. Must be positive.

`picard_iter` (integer, default 0): which method the outer iterations use.

- `-1`: Picard for every iteration
- `0`: Newton for every iteration
- `N` (positive): Picard for the first `N` iterations, then Newton

`N` must not be larger than `maxout_iter`.

`maxbeta_iter` (integer, default 10): the number of failed line-search tests allowed in one
try of a time step. When it is passed, the try is rejected and the time step shrinks. `0`
switches the limit off.

`dsat_max` (real, default 0): the largest change of saturation in one outer iteration.
Larger steps are scaled down. `0` switches it off. It has no effect when `sim_type = -1`.

`expd_type` (integer, default 0): whether the line search can lengthen a Newton step.

- `0`: no; the step is never longer than the full Newton step
- `1`: yes, when the full step decreases the residual too much compared with what the
  model of the step predicts

`picard_btr` (integer, default 0): the largest number of times a Picard step is shortened
when it makes the residual grow. `0` switches this off.

`picard_btol` (real, default 1.05): a Picard step is accepted when the new residual is at
most `picard_btol` times the old one. Must be 1 or more.

`picard_bfact` (real, default 0.10): the factor by which a rejected Picard step is
shortened. Must be between 0 and 1.

`picard_blim` (real, default 0): stop shortening Picard steps when the residual is at or
below this value. `0` switches it off.

`deri_type` (integer, default 1): the Jacobian of the Newton iteration. Only `1` (analytic)
is accepted; leave it out.

`column_type` (integer, default 0): whether Msg123 also solves columns of cells on their own,
to help the outer iterations. Added in v1.8.0. See
[numerics.md](numerics.md#column-solution).

- `0`: no
- `1`: yes; the columns whose water balance is far off are solved first

It is used only when `sim_type` is `0` or `1` and `picard_iter` is `0` or more. A value other
than `0` and `1` stops the run with `Input a valid value for column solution type.`

### Convergence

`criteria` (real, default 1.0E-03): the largest change of head between two outer
iterations, in metres, for the step to count as converged.

`conv_type` (integer, default 1): the convergence test.

- `0`: the change of head only
- `1`: the change of head, then a test of the residual of each cell

`res_rel_tol` (real, default 1.0E-05): the residual test passes in a cell when the residual
is at most `res_rel_tol` times the size of the terms of that cell.

`res_abs_tol` (real, default 0): the residual test also passes in a cell when the residual
is at most this value, in m³/s. `0` switches it off.

The residual test also passes in a cell in these cases:

- When `res_rel_tol` is positive: the size of the terms of the cell, or its residual, is at
  most a floor. The floor is 1e-9 times the largest size of the terms over all the cells, in
  m³/s. With MPI, the largest size is taken over all the processes
- The residual is at most the rounding floor of the cell: 4 times the machine epsilon of
  double precision (about 2.2e-16), times the sum of the absolute values of the terms in the
  equation of the cell

These floors let cells with very small flows pass, where `res_rel_tol` times the size of the
terms would be smaller than the arithmetic can reach.

With `conv_type = 1`, at least one of `res_rel_tol` and `res_abs_tol` must be positive.

`noconv_type` (integer, default 0): what happens when a step does not converge and the time
step cannot shrink any more. In a steady-state run, it acts when the outer iterations end
without converging.

- `0`: stop the run
- `1`: accept the last iteration and go on. The log file gets a warning for each accepted
  step, and the count at the end

`datum_type` (integer, default 0): the elevation and length used to scale the heads inside
the solver.

- `0`: from elevation 0, over the largest absolute elevation of the grid
- `1`: from the lowest elevation of the grid, over the elevation range of the grid

The answer changes only at the level of rounding.

### Linear solver

The linear solver is the preconditioned conjugate gradient method for Picard iterations and
BiCGSTAB for Newton iterations.

`maxinn_iter` (integer, default 10): the largest number of inner (linear) iterations in one
outer iteration. Must be positive. This is a cap, not a convergence test: if the `INNER`
column of the convergence file often reaches it, the linear systems are not solved fully.
See [outputs.md](outputs.md#convergence-file).

`precon_type` (integer, default 0): the preconditioner.

- `0`: DILU (diagonal incomplete LU)
- `1`: algebraic multigrid. Its settings are in `&set_amg`

`dilu_type` (integer, default 0): the order of the cells in DILU. Only with
`precon_type = 0`.

- `0`: natural order
- `1`: multicolour order. The GPU build needs this value; see [parallel.md](parallel.md)

`color_num` (integer, default 4): the number of colours for `dilu_type = 1`. Must be 2 or
more, even when `dilu_type = 0`.

`dilu_shift` (real, default 0): a floor for the diagonal in DILU, as a fraction of the
original diagonal. `0` switches it off.

## &set_amg

Optional. Read only when `precon_type = 1`.

```fortran
&set_amg
amg_nlevel=5
maxvcy_iter=1
max_sweep=1
/
```

`amg_nlevel` (integer, default 5): the number of multigrid levels. Must be 2 or more.

`maxvcy_iter` (integer, default 1): the number of V-cycles in one application of the
preconditioner. Must be 1 or more.

`max_sweep` (integer, default 1): the number of smoothing sweeps on each level. Must be 1 or
more.

`jac_omega` (real, default 0.67): the weight of the Jacobi step that smooths the operator
from a coarse level to the finer one. It is not used by the smoother of the V-cycle.

`amg_theta` (real, default 0.05): the threshold for a strong connection when the coarse
levels are built.

## &set_scheme

Optional. These settings change the equations that are solved, so they change the answer.
See [model.md](model.md).

```fortran
&set_scheme
krpos_type=0
surfw_type=2
/
```

`krpos_type` (integer, default 0): where the pressure head for the relative permeability is
taken.

- `0`: at the top of the cell
- `1`: at the centre of the cell

Give it the same value as `stor_avg_type`; see there.

`stor_type` (integer, default 1): the water storage of an unsaturated cell.

- `0`: water content only
- `1`: water content plus specific storage times pressure head times saturation

`stor_avg_type` (integer, default 0): how the storage of a cell is evaluated.

- `0`: with the head at the top of the cell
- `1`: averaged over the thickness of the cell

Give `krpos_type` and `stor_avg_type` the same value:

- Both `0`: the storage and the relative permeability are both taken at the top of the cell
- Both `1`: the storage is averaged over the thickness of the cell, and the relative
  permeability is taken at the centre

If only one of them is `1`, the amount of water in a cell and how easily it flows are taken
at different heights. Above all, avoid `krpos_type = 0` with `stor_avg_type = 1`. There, when
the head falls below the top of a cell, the relative permeability drops towards 0 even if
much water is left in the cell. The water then drains too slowly and stays in the upper
layers. The thicker the cells, the larger the effect. The run does not stop, and the log
file does not report it.

`krlin_head` (real, default 2.0E-03): the width, in metres of pressure head, of a window
below saturation in which the relative permeability is bridged linearly to 1. `0` switches
it off.

`surfw_type` (integer, default 2): the water level used at the ground surface.

- `0`: the head of the top cell. In a steady-state run there is no exchange with the
  surface. In a run with time steps the level is the head at the start of the step. Water
  is then exchanged when the head changes during the step, if the head or that level is
  above the ground surface; see [model.md](model.md#surface-water)
- `1`: the lower of the head of the top cell and the surface elevation
- `2`: the surface elevation. The top of the model acts as a seepage face
- `3`: the lowest surface elevation in the column, `geoz` of `&set_geog`. Without
  `&set_geog` this is the same as `2`

With `&set_geog`, `2` stops the run with `Set surfw_type to 3 when set_geog is used.`

`abyd_type` (integer, default 0): the distance used for the exchange between a river or lake
and its cell, when no bed thickness is given.

- `0`: from the bottom of the river or lake to the centre of the cell
- `1`: the same, but at least `abyd_ratio` times the distance from the top of the cell to
  its centre
- `2`: from the top of the cell to its centre

`abyd_ratio` (real, default 0): the ratio for `abyd_type = 1`. Must not be negative.

`rbed_type` (integer, default 0): what to do when river bed values (`ribk`, `ribt`) are
given but some river cells have none.

- `0`: stop the run
- `1`: use the aquifer conductance in those cells, and write their number to the log file

`lbed_type` (integer, default 0): the same as `rbed_type`, for lake bed values (`labk`,
`labt`).

`rech_dreg_type` (integer, default 0): whether negative recharge (evapotranspiration) is
reduced as the top cell dries.

- `0`: no
- `1`: yes, between the pressure heads `rech_dreg_hmin` and `rech_dreg_hmin + rech_dreg_hwid`

`rech_dreg_hmin` (real, default 0): the pressure head, in metres, at which negative recharge
stops. Must be negative when `rech_dreg_type = 1`.

`rech_dreg_hwid` (real, default 0): the width of the reduction, in metres. Must be positive
when `rech_dreg_type = 1`.

`rech_root_type` (integer, default 0): which cells negative recharge is taken from.

- `0`: the top cell only
- `1`: the root cells, in proportion to the root fraction
- `2`: the top cell first, then the rest from the root cells below
- `3`: the root cells in proportion, then the rest from the cells below

`2` and `3` need `rech_dreg_type = 1`. The root fraction is an input; see
[input_files.md](input_files.md#root-fraction).

`rech_hort_type` (integer, default 0): whether positive recharge above the infiltration
capacity is rejected (Horton overland flow).

- `0`: no
- `1`: yes, with the head at the start of the step. In a steady-state run this is the same as
  `2`
- `2`: yes, inside the nonlinear iteration

`rech_hort_form` (integer, default 0): the infiltration capacity for `rech_hort_type`.

- `0`: vertical conductivity times area, times the larger of 1 and the head gradient from
  the ground surface to the centre of the top cell
- `1`: vertical conductivity times area

`rech_hort_rwid` (real, default 0.10 when `rech_hort_type` is used): the half-width of the
smoothing around the point where rain equals the capacity, as a fraction of the rain.
Between 0 and 1; `0` means 0.10.

`rech_dunn_type` (integer, default 0): whether positive recharge is rejected where the water
table reaches the surface (Dunne overland flow).

- `0`: no
- `1`: yes, with the head at the start of the step. In a steady-state run this is the same as
  `2`
- `2`: yes, inside the nonlinear iteration

`rech_dunn_hwid` (real, no default when `rech_dunn_type` is used): a depth, in metres.
No recharge is rejected when the water table is this far or more below the top of the
model, and all of it is rejected when the water table reaches the top. It stands for the
spread of the water table depth inside a cell. Must be positive.

Horton and Dunne rejection need `surfw_type` 1, 2 or 3. Dunne rejection cannot be used with
`&set_geog`. Giving `rech_dreg_*`, `rech_hort_*` or `rech_dunn_hwid` without its `*_type`
stops the run.

`well_head_type` (integer, default 2): the heads that split the rate of a well between its
screen cells.

- `1`: the heads at the start of the step. The flows are fixed for the whole step. Before
  v1.5.0 this was the only way. In a steady-state run this is the same as `2`
- `2`: the current heads, in every iteration

`well_bott_type` (integer, default 1): what happens when the head in a pumping well falls to
the bottom of its lowest screen cell.

- `0`: the head in the well can go below the bottom, and the pumping is not limited there.
  With `well_head_type = 1` a well can still take less than its rate; see
  [model.md](model.md#wells).
  With `well_head_type = 2` the well always takes its full rate. If the aquifer cannot give
  that much, the heads fall far below the well, and the run can stop with
  `Error!! Time Step is too small.`
- `1`: the head in the well stays at the bottom, and the pumping is reduced. The log file
  says so; see [outputs.md](outputs.md#log-file)
- `2`: the missing part of the rate is taken from the screen cells that still have water, and
  dry cells give nothing. The pumping is reduced only when the last water in the screen cells
  runs out. The log file says so, as for `1`. Added in v1.7.0. It needs `well_head_type = 2`.
  Otherwise the run stops with
  `Error!! Set well_head_type to 2 to use well_bott_type 2.`

Any other value of `well_head_type` or `well_bott_type` stops the run. For the equations, see
[model.md](model.md#wells).

## &set_grid

Required.

```fortran
&set_grid
gridx=1
gridy=1
gridz=100
grid_type=7
grid_file='column.grid'
/
```

`gridx`, `gridy`, `gridz` (integer, no default): the number of cells in x, y and z. Each
must be positive.

`grid_type` (integer, no default): the kind of grid file.

- `0`: a file that names node files for x, y and z
- `7`: a uniform grid, given by a corner and the cell widths

`grid_file` (text, no default): the grid file. See [input_files.md](input_files.md#grid).

## &set_retn_parm

Required.

```fortran
&set_retn_parm
retn_type=1
parm_type=1
retn_file='model.retn'
parm_file='model.parm'
/
```

`retn_type`, `parm_type` (integer, no default): how the retention and hydraulic parameters
are given.

- `0`: a file that names data files
- `1`: a table with one row for each class

`retn_file`, `parm_file` (text, no default): the two files. See
[input_files.md](input_files.md#retention-and-parameter-files).

## &set_init

Required.

```fortran
&set_init
init_type=7
init_dept=2.0
/
```

`init_type` (integer, no default): how the initial heads are given.

- `0`: a restart file
- `3`: one head for each column, 2D text
- `4`: the same as `3`, in binary
- `5`: one head for each cell, 3D text
- `6`: the same as `5`, in binary
- `7`: no file. The water table starts `init_dept` metres below the surface

`init_file` (text): the initial file. No default, except for `init_type = 7`, which needs
none.

`init_dept` (real): the depth of the initial water table below the surface, in metres. No
default for `init_type = 7`; not used otherwise.

`init_unit` (text, default empty): the time unit of the time stored in the initial file.
`MON` cannot be used. See [input_files.md](input_files.md#initial-condition).

## &set_time_input

Required.

```fortran
&set_time_input
time_input_file='model.list'
/
```

`time_input_file` (text, no default): the time-series list, which names the forcing files.
See [input_files.md](input_files.md#time-series-list).

## &set_well

Optional. Added in v1.6.0.

```fortran
&set_well
screen_type=1
screen_file='model.screen'
/
```

`screen_type` (integer, default 0): whether the well screens are read from a file.

- `0`: no screen file. A well is open over the whole thickness of its cells
- `1`: read `screen_file`. This needs `well_type = 2` in the time-series list and
  `well_head_type = 2` in `&set_scheme`. Otherwise the run stops with an error

`screen_file` (text): the well screen file. No default when `screen_type = 1`. See
[input_files.md](input_files.md#wells). For the equations, see [model.md](model.md#wells).

## &set_geog

Optional.

```fortran
&set_geog
geog_type=0
geog_file='model_geog.comp'
/
```

`geog_type` (integer, default not used): `0` reads the geography file. Any other value, or
leaving the group out, means no geography.

`geog_flow_type` (integer, default 0): how groundwater leaves through ground with relief.
Added in v1.9.0. See [model.md](model.md#surface-water).

- `0`: from the top cell of each column only
- `1`: from the deeper cells too, through the ground at every height of the column. Needs
  `geog_type = 0` and `surfw_type = 3`

`geog_file` (text): the geography file. No default when `geog_type = 0`. See
[input_files.md](input_files.md#geography).

With geography, `rech_dunn_type` must be `0`, and `surfw_type` must not be `2` (use `3`).

## &set_mass

Optional. Needed for the `mass` output.

```fortran
&set_mass
mass_type=7
/
```

`mass_type` (integer, default not used): the regions of the mass-balance output.

- `1`: one region for each class named in the file
- `3`: a 2D text file with a region number for each column
- `4`: the same as `3`, in binary
- `5`: a 3D text file with a region number for each cell
- `6`: the same as `5`, in binary
- `7`: the whole calculation region. No file

Any other value means no regions. `mass` in `out_list` then stops the run with
`Set mass_type (1 or 3 to 7) to output mass.`

`mass_file` (text): the region file. No default for `mass_type` `1` and `3` to `6`. See
[input_files.md](input_files.md#mass-balance-regions).

## &set_out_vari

Required.

```fortran
&set_out_vari
out_list='srat,wtab,mass'
/
```

`out_list` (text, default empty): the optional outputs, by name, separated by commas.
Spaces around the commas are allowed. Write the names in lower case. A name that is not in
the list below, an upper-case name or an empty name stops the run:

```
Error!! Specified wrong output variable in out_list: 'wtb'.
```

The convergence file (`conv`), the heads (`head`) and the restart file (`rest`) are always
written. The optional outputs are:

- `srat`: saturation of each cell
- `wtab`: water table elevation of each column
- `wrat`: wet part of the ground in each column (needs `geog_flow_type = 1` in `&set_geog`)
- `mass`: mass balance of each region (needs `&set_mass`)
- `velc`: flow in x, y and z (three files)
- `rivr`: exchange with rivers
- `lakr`: exchange with lakes
- `sufr`: exchange through the ground surface
- `dunr`: recharge rejected by Dunne rejection, or held back by the relief of `&set_geog`
- `horr`: recharge rejected by Horton rejection
- `seal`: exchange with the sea
- `well`: well rates
- `rech`: given recharge minus applied recharge, for each column
- `calg`: the list of calculated cells (written once)

For `wtab`: the group `&set_wtab` is not needed since v1.1.0. It is accepted so that older
main files still run; its contents are ignored. Use `wtab` in `out_list`.

Each output is described in [outputs.md](outputs.md).

## &set_out_unit

Optional.

```fortran
&set_out_unit
head_unit='DAY'
mass_unit='DAY'
/
```

`<name>_unit` (text, default empty): the time unit of `<name>_time` for each output. The
names are `head`, `rest`, `srat`, `wtab`, `mass`, `velc`, `rivr`, `lakr`, `sufr`, `dunr`,
`horr`, `seal`, `well`, `rech` and `wrat`. The units are those of `calc_unit`, and `MON`.

## &set_out_time

Optional.

```fortran
&set_out_time
head_time=1
mass_time=1
outstep_type=1
/
```

`<name>_time` (integer, default 0): when each output is written. The names are the same as
for `&set_out_unit`.

- `-1`: at the end of the run only
- `0`: at every chance to write
- `N` (positive): every `N` units of `<name>_unit`

`outstep_type` (integer, default 0): the chances to write in a transient run.

- `0`: when a forcing series moves to its next block, and at the end
- `1`: after every converged time step. Time steps are cut so that they land on the output
  times

In a long-term steady run (`sim_type = 0`) the chances are always as for `1`.

A positive `<name>_time` is used only when `sim_type = 0` or `outstep_type = 1`. In a
transient run with `outstep_type = 0`, it writes at the same times as `0`, and the log file
names the outputs this applies to:

```
Written at the input changes and the end, as outstep_type = 0 does not use a positive *_time: head, ...
```

`-1` works with either `outstep_type`.

When `<name>_time` is positive, `<name>_unit` must be a valid unit, even if the value is not
used. An empty unit stops the run:

```
Error!! Specified wrong time unit in output head.
```

See [outputs.md](outputs.md#output-timing).

## Errors in the main file

All errors go to `msg123_log.txt`, with `Error!!` in front. The terminal shows only
`ERROR STOP 1`.

Problems with the group names are found first, and all of them are listed before the run
stops:

```
&set_init is required but not found in msg123.main.
&set_out_vary is an unknown name list group.
Error!! Check name list group in msg123.main. See log file.
```

A group that cannot be read, for example because of a misspelled variable name or a wrong
value type, stops the run with the name of its section:

```
Error!! While reading solution section in main file.
```

An optional group is checked this way only when it is present.

A value outside its range stops the run with a message that names the setting in words:

```
Error!! Input a positive value for maximum number of outer iteration.
Error!! Set tstep_type=1 to use incr_iter and decr_iter.
```

The checks run in the order of the groups in this page, so fix the first error and run
again to find the next one.
