# Outputs

Msg123 writes its outputs in the directory where it runs. A file with the same name as an
output is replaced without a warning, so use a new directory, or a new `sim_name`, for each
run you want to keep.

The settings are in `&set_out_vari`, `&set_out_unit` and `&set_out_time`; see
[namelist.md](namelist.md#set_out_vari).

## Choosing outputs

These files are always written:

- the log file `msg123_log.txt`
- the convergence file (`conv`)
- the heads (`head`)
- the restart file (`rest`)

The other outputs are written only when their name is in `out_list`:

| Name | Values for | Quantity | Unit |
|---|---|---|---|
| `head` | each cell | total head | m |
| `srat` | each cell | saturation | − |
| `wtab` | each column | water table elevation | m |
| `wrat` | each column | wet part of the ground, from 0 to 1 | − |
| `velc` | each cell | Darcy flux in x, y and z (three files) | m/s |
| `rivr` | each column | flow from the groundwater to the river | m/s |
| `lakr` | each column | flow from the groundwater to the lake | m/s |
| `sufr` | each column | flow from the groundwater to the ground surface | m/s |
| `dunr` | each column | recharge rejected by Dunne rejection, or held back by the relief (geography) | m/s |
| `horr` | each column | recharge rejected by Horton rejection | m/s |
| `seal` | each cell | flow from the sea into the groundwater | m³ |
| `well` | each cell | flow from the wells into the groundwater | m³ |
| `rech` | each column | given recharge minus applied recharge | m³ |
| `mass` | each mass-balance region | water balance terms | m³ |
| `calg` | each calculated cell | the list of calculated cells | − |

Some of these outputs are summed over time:

- `rivr`, `lakr`, `sufr`, `dunr` and `horr` are rates per unit area of the column, averaged
  over the time since the previous record
- `seal`, `well`, `rech` and `mass` are volumes, summed over the time since the previous
  record. In a steady-state run (`sim_type = -1`) they are rates in m³/s instead

`velc` holds the fluxes at the time of the record. At the top face of a column, the flux is
the exchange with the ground surface divided by the area of the ground surface: the area of
the column less the areas of its rivers and lakes. It is the same exchange as in `sufr` and
`mass`, and it is zero where there is no exchange. Recharge and the exchange with rivers and
lakes are not in `velc`. With `geog_flow_type = 1`, the flux at the top face is that of the
top cell only. The water that leaves the deeper cells through the ground is in `sufr` and
`mass`, but not in `velc`.

The water table is the elevation where the pressure head is zero. Msg123 looks for it from
the bottom of each column upward, and interpolates between the tops of two cells. If the
column is saturated up to the top cell, the water table is the head of the top cell.

`wrat` is the part of the ground in a column that is below the groundwater, at the time of the
record. It needs `geog_flow_type = 1`, and was added in v1.9.0. See
[model.md](model.md#surface-water).

`rech` is the given recharge minus the recharge applied to the model. It is zero where all
the given recharge enters the ground.

- A positive value is recharge that did not enter: rejected by Horton or Dunne rejection, or
  held back by the relief (geography); see
  [model.md](model.md#recharge-precipitation-and-evapotranspiration)
- A negative value is negative recharge (evapotranspiration) that was not taken, because it
  was reduced

## File names

Output files are named

```
<name>_<type>_<sim_name>.<extension>
```

- `<name>`: the output name from the table above. `velc` writes three files, named `velx`,
  `vely` and `velz`
- `<type>`: the kind of run, from `sim_type` in `&set_simulation`
  - `stat`: steady state (`sim_type = -1`)
  - `long`: long-term steady (`sim_type = 0`)
  - `tran`: transient (`sim_type = 1`)
- `<sim_name>`: `sim_name` in `&set_simulation`
- `<extension>`: `.txt` for `conv`, `.csv` for `mass` and `calg`, `.bin` for the others

For example, a transient run with `sim_name='column'` writes `conv_tran_column.txt`,
`head_tran_column.bin` and `rest_tran_column.bin`.

The log file is always `msg123_log.txt`.

## Output timing

Each output is written at some of the chances to write. The chances depend on
`outstep_type`, and `<name>_time` chooses among them; see
[namelist.md](namelist.md#set_out_time). Every chance comes after a converged time step.

- The head file starts with one more record: the initial heads, at the start time
- The time of a record is the time at the end of its time step, in `calc_unit`
- The outputs that are summed over time (see [Choosing outputs](#choosing-outputs)) add up
  every converged time step. Each record covers the time since the previous record of the
  same output, or since the start. With `<name>_time = -1`, the one record covers the whole
  run
- The restart file is written at its own chances, and each write replaces the previous one.
  See [restart.md](restart.md)
- `calg` is written once, before the first time step

In a steady-state run (`sim_type = -1`) there is one chance, at the end. `seal`, `well`,
`rech` and `mass` then hold rates in m³/s instead of volumes.

The log file says when the outputs will be written. When time steps are cut to land on
output times, it gives the shortest interval and an estimate of the file size:

```
Time steps are cut to land on output times. The shortest output interval limits the time step.
Shortest output interval: head every 1 DAY, about 3.65E+02 records and 8.8E+05 bytes by the end time.
```

It also names the outputs that are not written at the times you might expect:

```
Written at the input changes and the end, as outstep_type = 0 does not use a positive *_time: head, mass.
Written only at the end (the time step is not cut): srat.
```

## Log file

`msg123_log.txt` records the run. It holds, in this order:

- one line for each file that Msg123 opens, for example
  `Succeed!! Open msg123 log file as file number -10.`
- the start date and time of the run
- notes on the input, with `Caution!!` or `Warning!!` in front
- a warning when the rivers and lakes in a cell have together an area more than 0.2 % larger
  than the top of the cell. The run goes on. The warning can come again later in the run, when
  the number of such cells grows:
  `Warning!! The river and lake area is larger than the cell area in 21 cell(s). The largest ratio is 1.004.`
- a warning when wells from a point file or from 2D files have no calculated cell. These wells
  are not used, and the run goes on. The warning comes again only when the number of such
  wells is larger than before. With 2D files, the last sentence has only `x` and `y`:
  `Warning!! 2 well(s) have no calculated cell. They are not used. The first is well 3 at x = 5, y = 2, layers 1 to 4.`
- a note, once at the start, when calculated cells are cut off from every sea, river and lake
  boundary. The run goes on. In a transient run (`sim_type = 1`), the sentence about the
  initial heads is left out. See
  [model.md](model.md#time-discretization-and-simulation-types):
  `Caution!! 2 calculated cell(s) have no connection to a sea level, river or lake boundary. Their heads can depend on the initial heads. The first is at x = 1, y = 1, layer 1.`
- in a GPU build (`ACC=on`), one line that says whether the Newton iteration runs on the GPU.
  See [parallel.md](parallel.md)
- with `column_type = 1` in a steady-state run, one line that says it is not used. The run
  goes on:
  `The steady state calculation does not use column_type = 1.`
- the notes on output timing (see [Output timing](#output-timing))
- with `precon_type = 1`, one line on the groups of the multigrid; see
  [numerics.md](numerics.md#preconditioners)
- a warning for each step accepted without convergence (`noconv_type = 1`):
  `Warning!! Non-converged step accepted at time <time>`
- with `well_bott_type = 1` or `2`, or with `well_head_type = 1`, two warnings when pumping is
  reduced because the head in a well reached the well bottom. With `well_bott_type = 2` the text
  is the same, but the pumping is reduced only when the screen cells are almost dry; see
  [model.md](model.md#wells). The first warning is written once, at the first step with a
  reduction. The second is written at the end:

  ```
  Warning!! Pumping is reduced from time  1.00000E-03 (YEA) because the head in 999 well(s) reached the well bottom.
  Warning!! The total reduction of pumping over the run is  1.13075E+09 (m3). The maximum number of reduced wells in one time step is 1007.
  ```

  In a steady-state run the second one gives a rate:

  ```
  Warning!! The total reduction of pumping is  2.69193E-06 (m3/s) in 1 well(s).
  ```
- at the end of a successful run:

  ```
  Warning!! Simulation convergence failure occurred <n> time(s).
  Time loop cpu time : <seconds> (sec)
  Total cpu time : <seconds> (sec)
  Run end date and time(yyyy/mm/dd hh:mm:ss) : <date> <time>
  ```

  The first line appears only if some steps were accepted without convergence.

The log and the convergence file are written to disk at every time step, and the
mass-balance file at every output. So they are complete up to that point even if the run is
killed.

When the run stops on an error, the last line of the log starts with `Error!!`, and the
terminal shows `ERROR STOP 1`. See [namelist.md](namelist.md#errors-in-the-main-file).

## Convergence file

The convergence file `conv_<type>_<sim_name>.txt` shows how each time step was solved. Look
at it when a run is slow or does not converge; see [numerics.md](numerics.md).

Each attempt at a time step starts with a block like this:

```
 CURRENT TIME : <time> (DAY)                    TIME STEP : <step> (SEC)
 -----------------------------------------------------------------------------------------------
  OUTER INNER BACK BETA    MAXIMUM           MAXIMUM   DIAGONAL RIGHT HAND    UNKNOWN       MASS
                           CHANGE              CELL     MATRIX     VECTOR      VALUE      ERROR
 -----------------------------------------------------------------------------------------------
```

`CURRENT TIME` is the time at the end of the step, in `calc_unit`. `TIME STEP` is the length
of the step in seconds.

Then there is one line for each nonlinear iteration:

- `OUTER`: the number of the nonlinear iteration
- `INNER`: the number of linear solver iterations
- `BACK`: the number of line-search steps
- `BETA`: the number of failed line-search tests (see `maxbeta_iter` in
  [namelist.md](namelist.md#nonlinear-iteration))
- `MAXIMUM CHANGE`: the largest head change in this iteration (m)
- `MAXIMUM CELL`: the cell of that change, as `(i,j,k)`
- `DIAGONAL MATRIX`: the diagonal of the matrix at that cell (m²/s)
- `RIGHT HAND VECTOR`: the right-hand side at that cell (m³/s)
- `UNKNOWN VALUE`: the head at that cell (m)
- `MASS ERROR`: the sum of the absolute residuals, divided by the sum of the absolute
  external flows (−)

After the iterations comes the absolute residual summed over all cells:

```
 SUM OF |MASS BALANCE RESIDUAL| = <value> (m3/s)
```

If a step fails, one of these lines comes before it. In a run with time steps, the step is
then tried again with a shorter time step. `Stop due to repeated full rollback in
backtracking` comes only in a steady-state run, before `Didn't converge in steady state
calculation`:

```
 Didn't converge due to maximum value or change
 Stop due to maximum value or change in backtracking
 Stop due to maximum number of nonlinear iteration
 Stop due to stagnation of mass balance error
 Stop due to cycling of mass balance error
 Stop due to maximum number of beta condition failures
 Stop due to repeated full rollback in backtracking
```

Other lines:

- `Didn't converge in steady state calculation`: a steady-state run did not converge
- `Accept the non-converged step (noconv_type = 1)`: the step is kept although it did not
  converge
- `Line search passed with the residual-weighted merit.`: the line search accepted the step
  by a weaker test
- `Changed <input> condition at <time> (<unit>)`: a forcing series moved to its next block,
  for example `Changed recharge condition at`

## Binary files

All `.bin` outputs except the restart file have the same layout. The restart file is
described in [restart.md](restart.md#file-format).

- The file is a plain stream of 4-byte real numbers (real32). It has no record markers
- The byte order is that of the machine that ran Msg123. It is little-endian on the usual
  Linux and macOS machines
- The file is a series of records, one for each time it was written
- Each record is one value for the time, in `calc_unit`, followed by the values of the grid:
  - `nx × ny` values for an output for each column
  - `nx × ny × nz` values for an output for each cell
- The values are in the order of the grid: `i` changes fastest, then `j`, then `k`. `k = 1`
  is the top layer
- `-9999` means no value: the cell is not calculated (a sea cell or an inactive cell), or
  the column has no river, lake or recharge

The number of records is the file size divided by `4 × (1 + nx × ny)` or
`4 × (1 + nx × ny × nz)`.

## Mass balance file

The `mass` file `mass_<type>_<sim_name>.csv` gives the water balance of each mass-balance
region. The regions are set by `&set_mass`; see [namelist.md](namelist.md#set_mass).

```
DAY,whole area
,FLOW,STORAGE,RECHARGE,WELL,SURFACE,RIVER,LAKE,SEA,ALL
 0.100000E+01, ...
```

- Line 1: `calc_unit`, then the name of each region. The region names are the class names
  (`mass_type = 1`), the region numbers (`3` to `6`), or `whole area` (`7`). Each name is
  above the first column of its region
- Line 2: the nine column names, once for each region
- Then one line for each record: the time in `calc_unit`, then nine values for each region

The values are volumes in m³ over the time since the previous record. Positive values are
water that enters the groundwater of the region:

- `FLOW`: flow from the cells outside the region
- `STORAGE`: water released from storage. It is positive when the storage decreases
- `RECHARGE`: recharge
- `WELL`: wells
- `SURFACE`: exchange with the ground surface
- `RIVER`: exchange with rivers
- `LAKE`: exchange with lakes
- `SEA`: exchange with the sea
- `ALL`: the sum of the other eight. It is the mass-balance error of the region, and should
  be small compared with them

Each flow is counted in the region of the cell where it occurs. When the regions divide the
layers, the flow between a deeper cell and the ground surface, a river or a lake is in the
region of that cell, not in the region of the top cell of its column. The same holds for
negative recharge taken from the root cells.

In a steady-state run the values are rates in m³/s.

## Calculation cell list

The `calg` file `calg_<type>_<sim_name>.csv` lists the calculated cells. Sea cells and
inactive cells are not in it. It is written once, at the start.

```
Calclation_No,I,J,K
Rank0
Region1
1,1,1,1
2,2,1,1
```

- Line 1 is the header, spelled as Msg123 writes it
- `Rank<n>`: the cells of MPI process `n`. A run without MPI has only `Rank0`
- `Region<n>`: the cells of calculation region `n` (see
  [namelist.md](namelist.md#set_calc_reg))
- Each cell line gives the number of the cell in its process, then `i`, `j` and `k`

Use this file to see how the cells are shared between regions and processes.

## Reading outputs

Python with NumPy, for an output for each cell:

```python
import numpy as np

nx, ny, nz = 20, 1, 30
n = nx * ny * nz
data = np.fromfile("head_tran_column.bin", dtype=np.float32).reshape(-1, 1 + n)
times = data[:, 0]
head = data[:, 1:].reshape(-1, nz, ny, nx)   # head[record, k-1, j-1, i-1]
head = np.where(head == -9999, np.nan, head)
```

For an output for each column, use `n = nx * ny` and `reshape(-1, ny, nx)`.

Python without NumPy:

```python
import array

def read_records(path, n):
    """Return a list of (time, values) from a Msg123 binary output."""
    size = 4 * (1 + n)
    records = []
    with open(path, "rb") as f:
        while True:
            chunk = f.read(size)
            if len(chunk) < size:
                break
            values = array.array("f")
            values.frombytes(chunk)
            records.append((values[0], values[1:]))
    return records

nx, ny, nz = 20, 1, 30
time, head = read_records("head_tran_column.bin", nx * ny * nz)[-1]
i, j, k = 1, 1, 1
print(time, head[(i - 1) + nx * (j - 1) + nx * ny * (k - 1)])
```

Fortran:

```fortran
open(newunit=u, file='head_tran_column.bin', access='stream', form='unformatted', &
     status='old', action='read')
read(u) t, (((h(i,j,k), i = 1, nx), j = 1, ny), k = 1, nz)
```

The `mass` file is a CSV file with two header lines. For example, with pandas:

```python
import pandas as pd

mass = pd.read_csv("mass_tran_column.csv", skiprows=1)
```
