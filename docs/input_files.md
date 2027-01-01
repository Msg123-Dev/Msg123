# Input files

This page describes the files a Msg123 run reads and the layout of each one. The settings
in the main file are listed one by one in [namelist.md](namelist.md).

## Overview

A run reads one main file, which names the other files:

```
msg123.main                     main file (fixed name)
 ├─ classification file         .clas   named in &set_calc_reg
 ├─ calculation region file             named in &set_calc_reg (calc_type 3 to 6)
 ├─ grid file                   .grid   named in &set_grid
 │   └─ x, y, z node files              when grid_type = 0
 ├─ retention file              .retn   named in &set_retn_parm
 ├─ parameter file              .parm   named in &set_retn_parm
 ├─ initial condition file              named in &set_init
 ├─ time-series list            .list   named in &set_time_input
 │   ├─ sea level, recharge, wells, precipitation, evapotranspiration, root fraction
 │   ├─ river file              .comp   rive_type = 0
 │   └─ lake file               .comp   lake_type = 0
 ├─ well screen file                    named in &set_well (optional)
 ├─ geography file              .comp   named in &set_geog (optional)
 └─ mass-balance region file            named in &set_mass (optional)
```

The extensions are only a convention. Paths are relative to the directory you run the model
in, unless you give an absolute path.

Several files are themselves namelist files that point to data files. They have the
extension `.comp` by convention ("compile text", file type 0 below).

Units:

- Lengths and elevations are in metres
- Hydraulic conductivity is in m/s
- Heads are total heads (elevation plus pressure head), in metres
- Recharge, precipitation and evapotranspiration are in mm/h
- Well rates are in m³/day
- Times in the data files are in the unit you set for each item (see
  [Time units and calendar](#time-units-and-calendar))

## The main file

Msg123 reads the file `msg123.main` in the directory where you start it. It takes no
command-line arguments. To run several cases, keep one directory per case, or copy the main
file of a case to `msg123.main` before each run.

The main file is a set of Fortran namelist groups:

```fortran
&set_simulation
sim_type=1          ! transient
sim_name='column'
/
```

- A group starts with `&name` and ends with `/`
- Inside a group, `!` starts a comment. Put `!` at the start of a line to switch a setting
  off; the default value is then used
- Text outside the groups is ignored, so you can write notes between groups
- Group and variable names are not case sensitive
- The groups can be in any order

Before reading any setting, Msg123 checks the group names. It writes every problem to
`msg123_log.txt` and then stops once:

```
&set_grid is required but not found in msg123.main.
&set_gird is an unknown name list group.
Error!! Check name list group in msg123.main. See log file.
```

A group that is present but cannot be read, for example because a variable name is
misspelled, stops the run with a message that names the section:

```
Error!! While reading grid section in main file.
```

Errors are written to `msg123_log.txt`. The terminal shows only `ERROR STOP 1`.

## File type codes

Most input items have a `*_type` setting that says how the data are given. The codes are
the same for every item:

- `0` compile text: a namelist file (`.comp`) that names other files
- `1` classification: one value for each class of the classification file
- `2` point: values for listed cells
- `3` 2D text: one value for each column of the grid (nx × ny)
- `4` 2D binary: the same as 3, in binary
- `5` 3D text: one value for each cell (nx × ny × nz)
- `6` 3D binary: the same as 5, in binary
- `7` extra: the meaning depends on the item. For time series it is a list of files, one per
  time interval

A negative value, or leaving the setting out, means that the item is not used. Each item
accepts only some of the codes; the sections below list them. The layout of each type is in
[Data file layouts](#data-file-layouts).

## Grid

The grid has `gridx × gridy × gridz` cells (`&set_grid`). Cell `(i, j, k)` runs from node
`i` to `i+1`, `j` to `j+1` and `k` to `k+1`.

- `i` runs along x. x must increase with `i`
- `j` runs along y. y must decrease with `j`, so `j = 1` is the row with the largest y
- `k` runs down. z must decrease with `k`, so `k = 1` is the top layer

A grid that breaks these rules stops the run with one of these lines, followed by
`Check the direction in grid file.`:

```
X direction is reversed at <n> point.
Y direction is reversed at <n> point.
Z direction is reversed at <n> point.
Plan of cell is twisted at <n> column.
```

### Uniform grid (`grid_type = 7`)

The grid file has four lines. The first line is a comment and is skipped. The next three
lines give the corner and the cell width for x, y and z:

```
# corner and width for x, y and z
0.0  0.1
0.0  1.0
2.0 -0.05
```

The node coordinates are

```
x(i) = x_corner + x_width * (i - 1)
y(j) = y_corner - y_width * (j - 1)
z(k) = z_corner + z_width * (k - 1)
```

So give a positive x width, a positive y width and a negative z width. `z_corner` is the
elevation of the top of the grid. The example above is a 2 m deep column of 0.05 m layers
under a 0.1 m by 1 m footprint.

### Node files (`grid_type = 0`)

The grid file is a namelist file with two groups, in this order:

```fortran
&ingrid_type
grid_xtype=3, grid_ytype=3, grid_ztype=5
/
&ingrid_path
in_xpath='hill_x.grid', in_ypath='hill_y.grid', in_zpath='hill_z.grid'
/
```

- `grid_xtype` and `grid_ytype`: `3` (2D text) or `4` (2D binary). The arrays have
  `(nx+1) × (ny+1)` node values
- `grid_ztype`: `5` (3D text) or `6` (3D binary). The array has `(nx+1) × (ny+1) × (nz+1)`
  node values

Each column can have its own elevations, so the layers can follow the terrain.

## Classification file

The classification file names groups of cells. Retention and parameter values, forcing
given by class, the calculation region and mass-balance regions all refer to these names.
It is named by `clas_file` in `&set_calc_reg`.

```
2
'all',1
-1,-1,-1
'fine',3
18,1,1
19,1,1
20,1,1
```

- Line 1: the number of classes
- For each class: a line with the name and the number of entries, then one line `i, j, k`
  per entry
- `-1` in place of an index means every value of that index. `-1,-1,-1` is the whole grid,
  `-1,-1,1` is the top layer
- A later class overwrites an earlier one for the cells they share. Cover the whole grid
  with a first class, then list only the exceptions
- Names can be quoted with `'` or `"`

## Retention and parameter files

`&set_retn_parm` names both files and says how each is given: `retn_type` and `parm_type`
are `1` (a table by class) or `0` (a namelist file that points to one data file per
quantity).

The values must be in these ranges in every calculated cell:

- α > 0
- n > 1
- θr ≥ 0
- 0 < porosity ≤ 1
- θr < porosity

A value outside its range stops the run, for example with:

```
Error!! There are 70 cells where the van genuchten parameter n is not greater than 1.
```

### Retention (van Genuchten)

Table by class (`retn_type = 1`):

```
1  # number of classes
# name, alpha (1/m), n (-), residual water content (-)
'all'  3.3  4.1  0.01
```

- Line 1: the number of rows that follow
- Line 2: a header. It is always skipped, whatever it contains
- Then one row per class: name, α (1/m), n (−), residual water content θr (−)

The Mualem exponent is fixed at 0.5. See [model.md](model.md) for the equations.

Data files (`retn_type = 0`):

```fortran
&inretn_type
vana_type=6, vann_type=6, resi_type=6
/
&inretn_path
in_vapath='alpha.bin', in_vnpath='n.bin', in_repath='thetar.bin'
/
```

- `vana`: α (1/m)
- `vann`: n (−)
- `resi`: residual water content θr (−)

Each type is `3`, `4`, `5` or `6`.

### Hydraulic parameters

Table by class (`parm_type = 1`):

```
1  # number of classes
# name, Kx (m/s), Ky (m/s), Kz (m/s), specific storage (1/m), porosity (-)
'all'  1.0E-04  1.0E-04  1.0E-04  1.0E-04  0.30
```

- Line 1: the number of rows that follow
- Line 2: a header, always skipped
- Then one row per class: name, saturated hydraulic conductivity in x, y and z (m/s),
  specific storage Ss (1/m), porosity (−)

Data files (`parm_type = 0`):

```fortran
&inparm_type
pakx_type=6, paky_type=6, pakz_type=6, pass_type=6, pats_type=6
/
&inparm_path
in_kxpath='kx.bin', in_kypath='ky.bin', in_kzpath='kz.bin',
in_sspath='ss.bin', in_tspath='porosity.bin'
/
```

- `pakx`, `paky`, `pakz`: saturated hydraulic conductivity in x, y, z (m/s)
- `pass`: specific storage (1/m)
- `pats`: porosity (−)
- `rfra`: root fraction (−), optional. Only types `5` and `6`. Used with
  `rech_root_type` in `&set_scheme`

Each of the first five is `3`, `4`, `5` or `6`.

Root fraction can be given here (constant in time) or in the time-series list (it can change
in time), but not in both. It cannot be given with `parm_type = 1`.

## Initial condition

`&set_init` sets the initial heads. All values are total heads in metres.

- `init_type = 0`: a restart file written by an earlier run. See [restart.md](restart.md)
- `init_type = 3` or `4`: one head per column (2D text or binary). Every cell of the column
  starts with that head, which puts the water table at that elevation with hydrostatic
  pressure below it
- `init_type = 5` or `6`: one head per cell (3D text or binary)
- `init_type = 7`: no file. Every cell of a column starts with the head
  `surface elevation − init_dept`, so the water table is `init_dept` metres below the
  surface

Binary initial files (types 4 and 6) are real64, not real32 like the other binary inputs.

`init_unit` is the time unit of a time stored in the initial file.

- `init_type = 0`: the restart file stores its time and its next time step in the
  `calc_unit` of the run that wrote it. Set `init_unit` to that unit. It is required when
  `stime_type` in `&set_calc_time` is `1` or `2`. With `stime_type = 0`, an empty
  `init_unit` means `calc_unit`
- `init_type = 3` to `6`: leave `init_unit` empty for a file that holds heads only. If you
  set it, the file must start with a time in that unit, before the heads: one value on the
  first line of a text file, or one real64 value at the start of a binary file. The run
  starts from that time when `stime_type` is `1` or `2`

See [restart.md](restart.md).

## Time-series list

The forcing and the boundary conditions are named in a separate namelist file, the
time-series list. Its path is `time_input_file` in `&set_time_input`.

The list has three groups, and they must be in this order: `&tinp_type`, `&tinp_path`,
`&tinp_unit`. All three must be present, even if empty.

```fortran
&tinp_type
seal_type=2
rech_type=3
rive_type=-1
lake_type=-1
/
&tinp_path
seal_path='column.seal'
rech_path='column.rech'
/
&tinp_unit
seal_unit='HOU'
rech_unit='HOU'
/
```

- `*_type` selects the file type of each item. A negative value or no setting means the
  item is not used
- `*_path` is the data file of each item
- `*_unit` is the unit of the times in that file, not the unit of the values. Leave it empty
  for a value that does not change in time. See [Time series](#time-series)

Items and the file types they accept:

| Item | Key | Types | Values |
|---|---|---|---|
| Sea level (fixed head) | `seal` | 1 to 7 | total head (m) |
| Recharge | `rech` | 1, 3, 4, 7 | mm/h |
| Wells | `well` | 2 to 7 | m³/day |
| Well screen top layer | `weks` | 3, 4 | layer number |
| Well screen bottom layer | `weke` | 3, 4 | layer number |
| Rivers | `rive` | 0 | see [Rivers](#rivers) |
| Lakes | `lake` | 0 | see [Lakes](#lakes) |
| Precipitation | `prec` | 1, 3, 4, 7 | mm/h |
| Evapotranspiration | `evap` | 1, 3, 4, 7 | mm/h |
| Root fraction | `rfra` | 5, 6, 7 | fraction (−) |

`&tinp_unit` has no river or lake entry. Their units are in the river and lake files.

Note: some inputs act only on columns whose top cell (`k = 1`) is calculated. In a column
whose top cell is an inactive cell or a sea cell (see
[namelist.md](namelist.md#set_calc_reg)), these inputs are not used, even if there are
calculated cells below. The log does not say so:

- recharge, also when it is computed from precipitation and evapotranspiration
- wells from 2D files. Wells from a point file or from 3D files are used
- rivers and lakes

### Sea level

Sea cells have a fixed total head, the sea level. The value is the head in metres, not a
depth. Sea cells are not calculated.

Msg123 sets the sea cells at the start of the run:

- the cells with region value `0` (see
  [namelist.md](namelist.md#set_calc_reg))
- the calculated cells that have a value in the first sea-level data

Every cell with region value `0` needs a sea level. Otherwise the run stops with
`Error!! Null value in sea region.` A cell with region value `-1` stays inactive, even if it
is given a sea level.

### Recharge, precipitation and evapotranspiration

- If you give recharge, it is used, and precipitation and evapotranspiration are not used
- If you give no recharge but give both precipitation and evapotranspiration, recharge is
  computed as precipitation minus evapotranspiration, cell by cell. The log says
  `Recharge is calculated from precipitation and evapotranspiration.`
- If you give only one of precipitation and evapotranspiration, the run has no recharge. The
  log says `Caution!! Specified only precipitation in input file.` or
  `Caution!! Specified only evapotranspiration in input file.`

In each period, a cell with no value (not in a class or point file, or −9999) has no
recharge. When recharge is computed from precipitation and evapotranspiration, a cell needs
both values; a cell with only one of them has no recharge.

How recharge is limited at the surface is set in `&set_scheme`; see
[namelist.md](namelist.md).

### Wells

A point file (`well_type = 2`) lists one well per line:

```
2,1.0E+30
1,5,10,3,4,-250.0
2,8,12,5,5,-100.0
```

- First line: the number of wells, and the end time of this block (see
  [Time series](#time-series)). A block can have 0 wells
- Then per well: well number, `i`, `j`, top layer of the screen, bottom layer of the screen,
  rate (m³/day). A negative rate takes water out

With 2D well files (types 3 and 4, or type 7 with 2D files inside), give the screen layers
in two more files, `weks` and `weke` (types 3 or 4). Every column where both layers are
positive has a well, even if its rate is 0. In a binary file (type 4) the layers are int32,
not real32.

The screen layers can change in time. Give the unit of their times in `weks_unit` and
`weke_unit`. If a unit is empty, that layer is the same for the whole run.

The run stops if the top layer of a well is below its bottom layer, or if a layer is not in
the grid. With 2D files, only the columns where both layers are positive are checked. The
error depends on the type of the file:

- Point file, with `i`, `j`, the top layer and the bottom layer:
  `Error!! Point 1 has a wrong position: 2, 1, 6, 1. Check well.txt.`
- 2D files, with the top layer and the bottom layer:
  `Error!! The well at x = 1, y = 1 has wrong layers: 5, 2. Check the well start and end layer files.`

Layers of a well that are not calculated are skipped, and the well is made of the other
layers. A well with no calculated cell is not used, and the run goes on. The log then gives
the number of these wells and the position of the first one:

- Point file:
  `Warning!! 2 well(s) have no calculated cell. They are not used. The first is well 3 at x = 5, y = 2, layers 1 to 4.`
- 2D files:
  `Warning!! 2 well(s) have no calculated cell. They are not used. The first is at x = 5, y = 2.`

A 2D well in a column whose top cell is not calculated is left out without this warning (see
[Time-series list](#time-series-list)).

With 3D well files, the layers are not needed; if you give them, they are ignored and the
log says so.

With point files and 2D files, the wells are made again in each block from the data of that
block:

- The position, the screen layers and the rate are those of the block
- A well that is not in the block does not exist in that block
- A well in the block with the rate 0 stays, and water can flow through it from one layer to
  another

Before v1.6.0, a well kept the position and the screen layers of the block where it first
appeared, and a well that was not in a block stayed with the rate 0.

With 3D well files (types 5 and 6, or type 7 with 3D files inside), the wells are made again
in each block from the cells with a value other than 0, so they can move from block to
block. Every value other than 0, including −9999, makes a well. Use 0 for a cell without a
well.

With a point file, a well screen file can give the elevations of the screens, the radii of
the wells and the skin around them. It is named in `&set_well` (see
[namelist.md](namelist.md#set_well)):

```
2
1,-12.0,-28.5,0.15,0.30,1.0E-05
2,-40.0,-55.0,0.10,0.10,1.0E-04
```

- First line: the number of wells in the file
- Then per well: well number, top of the screen (m), bottom of the screen (m), radius of the
  well (m), outer radius of the skin (m), hydraulic conductivity of the skin (m/s)

The top and the bottom are elevations, not depths. The values hold for the whole run. For a
well without a skin, give the radius of the well as the outer radius of the skin.

The well number links a line to the well with the same number in the point file. Of the
layers given in the point file, only the cells that the screen overlaps are connected to the
well. These wells are open over the whole thickness of their cells, with no head loss, as
without a screen file:

- A well that is not in the screen file
- A well whose screen overlaps none of its cells. The log then says
  `Warning!! The screens of <n> well(s) are outside their cells. The cell thickness is used for them.`

The run stops with an error in these cases:

- a well number is not positive, or appears twice
- the top of the screen is not above the bottom
- the radius of the well is not positive, or the skin radius is smaller than it
- the conductivity of the skin is not positive
- the head loss from the radii and the skin is not positive (see [model.md](model.md#wells)):
  `Error!! The head loss is not positive for well <number>. Check the radii and the skin conductivity in well screen file.`

### Rivers

`rive_type = 0` and `rive_path` names a river file. It is a namelist file with three groups:

```fortran
&inrive_type
riwl_type=2, riwi_type=2, rile_type=2, ribl_type=2
/
&inrive_path
riwl_path='river.riwl', riwi_path='river.riwi', rile_path='river.rile',
ribl_path='river.ribl'
/
&inrive_unit
/
```

Quantities (each has `*_type`, `*_path` and `*_unit`):

- `riwl`: river water level (m)
- `riwd`: river water depth (m)
- `ribl`: river bottom level (m)
- `ride`: river depth below the land surface (m)
- `riwi`: river width (m)
- `rile`: river length in the cell (m)
- `ribk`: river bed hydraulic conductivity (m/s), optional
- `ribt`: river bed thickness (m), optional

Each quantity is type `1`, `2`, `3`, `4` or `7`. Type `0` (the default) or `-1` means that
the quantity is not given. Any other value stops the run, for example:

```
Error!! Input -1, 0, 1, 2, 3, 4 or 7 for riwl_type in river file.
```

A point file for a river quantity has `i, j, value` on each line; rivers act on
whole columns, so there is no `k`.

Give two of the four height quantities. Msg123 derives the rest:

| Given | Derived |
|---|---|
| level and bottom | nothing |
| level and water depth | bottom = level − water depth |
| level and depth below surface | bottom = surface − depth |
| level only | bottom = surface |
| water depth and bottom | level = bottom + water depth |
| water depth and depth below surface | bottom = surface − depth, level = bottom + water depth |

If you give both the bottom and the depth below the surface, the bottom is used, and the
depth below the surface is not read. So the bottom and the depth below the surface alone
stop the run with `Not calculated river water level from only river bottom level.`

If you give the level, the water depth and the depth below the surface, the bottom is the
surface minus the depth below the surface, and the water depth is not used.

Other combinations that are not in the table stop the run, for example the bottom, the
water depth or the depth below the surface alone.

A column has a river only where the level, the bottom and the area (width × length) all have
values. To make a river dry, set the water depth to 0 or the level equal to the bottom. To
remove a river for a period, give no value (−9999, or leave the cell out of the point file).

`ribk` and `ribt` must be given together or not at all. When given, the river exchange uses
the river bed instead of the aquifer; see [model.md](model.md). How cells without bed values
are treated is set by `rbed_type` in `&set_scheme`.

### Lakes

`lake_type = 0` and `lake_path` names a lake file with the groups `&inlake_type`,
`&inlake_path` and `&inlake_unit`. Quantities:

- `lawl`: lake water level (m)
- `lawd`: lake water depth (m)
- `labl`: lake bottom level (m)
- `laar`: lake area in the cell (m²)
- `labk`: lake bed hydraulic conductivity (m/s), optional
- `labt`: lake bed thickness (m), optional

Each quantity is type `1`, `2`, `3`, `4` or `7`, or `0` (the default) or `-1` when it is
not given, as for rivers. Any other value stops the run, for example
`Error!! Input -1, 0, 1, 2, 3, 4 or 7 for lawl_type in lake file.` Lakes are not the same as
rivers: a lake has an area, not a width and a length. Writing
`lawi` or `lale` stops the run with `While reading file type section in lake file.`

Give two of the three height quantities:

| Given | Derived |
|---|---|
| level and bottom | nothing |
| level and water depth | bottom = level − water depth |
| water depth and bottom | level = bottom + water depth |
| bottom only | level = surface |

The level alone stops the run with `Not calculated lake bottom level.`, and the water depth
alone with `Only specified lake water depth.` The values are derived again in each block.

`labk` and `labt` must be given together or not at all. Cells without bed values are
treated as set by `lbed_type` in `&set_scheme`.

### Root fraction

The share of the root water uptake taken from each cell, used with `rech_root_type` in
`&set_scheme`. Types `5` and `6` (3D), or `7` with 3D files inside. See
[Retention and parameter files](#retention-and-parameter-files) for the constant
alternative.

The root cells of a column are the cells from the top down to the deepest cell with a
positive root fraction. In each column with recharge, their root fractions must add up to 1,
within 1e-5. Otherwise the run stops with `Root fraction does not sum to one at ...`. A
negative root fraction stops the run with `Input a non-negative root fraction`.

## Data file layouts

### Classification (type 1)

```
2
'sand',0.65
'clay',0.40
```

The number of rows, then a class name and a value on each row. For a time series the first
line also has the time (see [Time series](#time-series)).

### Point (type 2)

```
2,1.0E+30
31,-1,-1,0.650
-1,-1,1,0.250
```

The number of rows and the time, then one row per entry. `-1` in place of an index means
every value of that index, except for wells, where it is an error. The columns depend on the
item:

- Sea level: `i, j, k, value`
- River and lake quantities: `i, j, value`
- Wells: `number, i, j, top layer, bottom layer, rate`

An index outside the grid stops the run, for example with
`Error!! Point 1 has a wrong position: 1, 9. Check lake.lawl.` The number after `Point` is
the place of the row in its block, counted from 1. For a well it is not the well number.

Blank lines before the count line are skipped. A row with three or more numbers where the
count line should be stops the run with `The total number line is missing in <name> file.`

### 2D text (type 3)

`ny` rows of `nx` values. Row `j = 1` comes first. Each row starts on a new line. Values are
separated by commas or blanks.

### 2D binary (type 4)

`nx × ny` real32 values with no header and no record markers (stream access). `i` runs
fastest, then `j`. The well screen layers (`weks` and `weke`) are int32 instead of real32.

### 3D text (type 5)

`nz` blocks of `ny` rows of `nx` values. The top layer `k = 1` comes first.

### 3D binary (type 6)

`nx × ny × nz` real32 values with no header and no record markers. `i` runs fastest, then
`j`, then `k`.

Binary initial-condition files are real64 instead of real32.

### Time series

When the item's `*_unit` is set, the file holds a sequence of blocks. Each block starts with
a time, and its values apply up to that time:

- Types 1 and 2: the time is the second number on the count line
- Types 3 and 5: a line with the time, then the values
- Types 4 and 6: one real32 word with the time, then the values

The time is measured from the start of the run, in `*_unit`. A block whose time is
`1.0E+30` lasts to the end of the run. After the last block the last values are kept, and
the log says so.

When `*_unit` is empty, the values are constant. Types 1 and 2 still have the count line;
types 3 to 6 have no time.

In a long-term steady run (`sim_type = 0`) only the first block is used. The log then says
`Time series in <name> file is left unused after the first block because the simulation type
is long-term-steady.`

### Interval list (type 7)

For a time series, type 7 makes the file a list of data files, one per interval:

```
4 1.0 1.0E+30
sea_level_1.bin
```

- First line: the type of the files in the list, the length of an interval, and the end of
  the first interval, both in `*_unit`
- Then one file path per line. Interval `n` (counting from 0) ends at
  `first end + n × length`
- The listed files hold one set of values each, with no time

`1.0E+30` as the end of the first interval means the first file is used for the whole run.

### Missing values and NaN

- `−9999` means "no value" for a cell, with this exception:
  - 3D well files (types 5 and 6, or type 7 with 3D files inside): every cell with a value
    other than 0 is a well, so −9999 is a rate of −9999 m³/day. Use 0 for a cell without a
    well. The wells are made again in each block from these cells, so they can move from
    block to block; see [Wells](#wells)
- A NaN in any input stops the run with `Error!! NaN in the <name> input.` Do not use NaN
  for missing values

## Geography and mass-balance region files

### Geography

`&set_geog` with `geog_type = 0` turns on a sub-grid description of the land surface. The
file is a namelist file:

```fortran
&ingeog_type
geoz_type=3, geor_type=3, geoa_type=3
/
&ingeog_path
in_gzpath='geog.minz', in_grpath='geog.relief', in_gapath='geog.parm'
/
```

- `geoz`: minimum elevation in the cell (m)
- `geor`: relief (m)
- `geoa`: geography parameter

With `geog_flow_type = 1` in `&set_geog`, the file can have three more inputs (added in
v1.9.0). Leave out those you do not need:

- `geob_type`, `in_gbpath`: second geography parameter. Without it, 1 everywhere
- `geop_type`, `in_gppath`: the part of the ground that lies at the minimum elevation, such
  as a valley floor. Without it, 0 everywhere
- `geoe_type`, `in_gepath`: mean elevation of the ground (m). Only the ILS build uses it, for
  the depth of the water given to the land surface model MATSIRO

With `geog_flow_type = 0`, giving one of these three types stops the run.

Each type is `3` or `4`. With geography, `rech_dunn_type` must be `0` and `surfw_type` must
not be `2`. With `geog_flow_type = 1`, `surfw_type` must be `3`. See
[model.md](model.md#surface-water).

With `geog_flow_type = 1`, the values are checked in every column whose top cell is
calculated. The run stops if one of these does not hold:

- `geoz` is given
- `geor`, `geoa` and `geob` are positive
- `geop` is from 0 to 1
- `geoe` is given and is not below `geoz`

### Mass-balance regions

`&set_mass` chooses the regions for the mass-balance output (`mass` in `out_list`, see
[outputs.md](outputs.md)):

- `mass_type = 7`: the whole calculation region. No file
- `mass_type = 1`: a file with the number of regions, then one class name per line. Each
  class of the classification file is one region
- `mass_type = 3` to `6`: a region number for each column (2D) or cell (3D). The number of
  regions is the largest number. Only cells with a positive number belong to a region.
  Cells with 0 or a negative number (for example −9999) belong to no region: they are
  calculated, but not counted in the mass-balance output. When there are cells with a
  negative number, the log file says
  `Warning!! <n> cells with a negative massbalance number are not in any massbalance region.`

## Time units and calendar

Units for times in the main file and in the data files:

- `SEC`: second
- `MIN`: minute
- `HOU`: hour
- `DAY`: day
- `MON`: month
- `YEA`: year

In a transient run (`sim_type = 1`), `MON` and `YEA` follow the calendar from `sdate`.
`calen_type` chooses the calendar:

- `0` (default): with leap years
- `1`: every year has 365 days

In steady and long-term steady runs, `MON` is 2,628,000 s (365 days / 12) and `YEA` is
365 days.

`MON` cannot be used for `calc_unit` or `init_unit`; the run stops if you try.
