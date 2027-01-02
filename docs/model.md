# Model description

Msg123 is a multi-scale groundwater model: one phase, two resolutions, three dimensions. It
solves variably saturated flow on a coarse grid, and represents some processes smaller than
a cell inside each cell. This page gives the equations. The settings that change them are in
`&set_scheme`; see [namelist.md](namelist.md#set_scheme). How the equations are solved is in
[numerics.md](numerics.md).

## Assumptions

- Water is the only phase that moves. The air in the unsaturated zone stays at atmospheric
  pressure
- The density and the viscosity of water are constant. Temperature and solutes are not
  modelled. The sea is a fixed head, without a density difference between sea water and
  fresh water
- Flow follows Darcy's law. Each cell has three saturated hydraulic conductivities, $K_x$,
  $K_y$ and $K_z$, along the $i$, $j$ and $k$ directions of the grid
- Retention and relative permeability follow van Genuchten and Mualem. The saturated water
  content is the porosity
- The heads are solved on a coarse grid, one head per cell. Some features smaller than a
  cell are represented inside the cell, without more unknowns:
  - the relief of the land surface in a cell (geography; see [Surface water](#surface-water))
  - the spread of the depth of the water table in a cell (`rech_dunn_hwid`)
  - rivers and lakes that cover part of a cell
  - the change of pressure head over the thickness of a cell, for the storage
    (`stor_avg_type = 1`)
- There is no surface water flow, and no volume of surface water is kept. Rivers and lakes
  have given water levels. The water level on the ground surface is set from the heads
- Wells have given rates. A pumping well can take less when the head in it falls to the
  bottom of the well

## Governing equation

Msg123 solves the Richards equation for the total head $h$ (m):

$$
\frac{\partial S}{\partial t} = \nabla \cdot \left( k_r \, \mathbf{K} \, \nabla h \right) + q
$$

- $h = \psi + z$, with the pressure head $\psi$ (m) and the elevation $z$ (m)
- $S$: the water storage per unit volume of ground (−), a function of $\psi$
- $\mathbf{K}$: the saturated hydraulic conductivity, $\mathrm{diag}(K_x, K_y, K_z)$ (m/s)
- $k_r$: the relative permeability (−), a function of $\psi$
- $q$: sources and sinks per unit volume (1/s)

The storage $S$ is set by `stor_type`. With the porosity $\phi$, the water content
$\theta(\psi)$ and the specific storage $S_s$ (1/m):

- saturated ($\psi \ge 0$): $S = \phi + S_s \psi$
- unsaturated ($\psi < 0$), `stor_type = 1`: $S = \theta(\psi) + S_s \psi \, \theta(\psi)/\phi$
- unsaturated ($\psi < 0$), `stor_type = 0`: $S = \theta(\psi)$

Both forms are continuous at $\psi = 0$, where $\theta = \phi$.

In a steady-state run (`sim_type = -1`), the storage term is left out.

## Retention and relative permeability

For $\psi < 0$, the water content follows van Genuchten:

$$
\theta = \theta_r + (\phi - \theta_r)\, S_e, \qquad
S_e = \left[ 1 + |\alpha \psi|^{n} \right]^{-m}, \qquad m = 1 - \frac{1}{n}
$$

and the relative permeability follows Mualem, with the exponent 0.5:

$$
k_r = S_e^{1/2} \left[ 1 - \left( 1 - S_e^{1/m} \right)^{m} \right]^{2}
$$

For $\psi \ge 0$, $\theta = \phi$ and $k_r = 1$.

Just below saturation, $k_r$ is bridged linearly to 1. With the width $\psi_l$ =
`krlin_head` (m), for $-\psi_l < \psi < 0$:

$$
k_r(\psi) = k_r(-\psi_l) + \left( \psi + \psi_l \right) \frac{1 - k_r(-\psi_l)}{\psi_l}
$$

`krlin_head = 0` switches the bridge off.

The parameters are $\alpha$ (1/m), $n$ (−) and $\theta_r$ (−) from the retention file, and
$\phi$, $S_s$, $K_x$, $K_y$ and $K_z$ from the hydraulic parameter file; see
[input_files.md](input_files.md#retention-and-parameter-files).

A cell has one head, so the pressure head of a cell depends on where in the cell it is
taken:

- Storage, `stor_avg_type = 0`: at the top of the cell, $\psi = h - z_{top}$
- Storage, `stor_avg_type = 1`: $S$ is averaged over the thickness of the cell. The pressure
  head grows hydrostatically from $h - z_{top}$ at the top to $h - z_{bot}$ at the bottom.
  The saturated part and the $\theta_r$ part are integrated exactly. The $S_e$ part is
  integrated with 16-point Gauss–Legendre quadrature in the variable $\ln(1 - \alpha\psi)$
- Relative permeability, `krpos_type = 0`: at the top of the cell
- Relative permeability, `krpos_type = 1`: at the centre of the cell

Give `stor_avg_type` and `krpos_type` the same value, so that the storage and the relative
permeability fit together; see [namelist.md](namelist.md#set_scheme).

## Spatial discretization

The grid has $n_x \times n_y \times n_z$ cells. Layer $k = 1$ is at the top. The corner
points of the cells have $x$ and $y$ for each column, the same in all layers, and $z$ for
each layer, so the layers can follow the terrain. Each cell is a hexahedron with vertical
edges. From its corners Msg123 computes:

- the volume $V_i$
- the area of each face, from two triangles
- the centre of the cell and of each face
- the distance $d_i$ from the centre of the cell to the centre of each face

The equations are written for each cell by finite volumes. The flow from cell $j$ into the
neighbouring cell $i$, through their common face, is

$$
Q_{ij} = K_{ij} \, k_{r,ij} \, \frac{A_{ij}}{d_i + d_j} \left( h_j - h_i \right)
$$

- $A_{ij}$: the area of the face
- $K_{ij}$: the distance-weighted harmonic mean of the conductivities of the two cells in
  the direction of the face ($K_x$ for faces between $i$ neighbours, $K_y$ for $j$, $K_z$
  for $k$):
  $K_{ij} = \dfrac{(d_i + d_j) K_i K_j}{d_i K_j + d_j K_i}$
- $k_{r,ij}$: the relative permeability of the upstream cell, the one with the higher head.
  When the heads are equal, the mean of the two

Cells in different regions are connected only when `calcreg_neib = 1`. Inactive cells are
not connected. Sea cells are boundaries; see [Sea boundary](#sea-boundary).

## Time discretization and simulation types

Time is discretized with the backward Euler method. For each calculated cell $i$, the
equation of a time step from $t^n$ to $t^{n+1} = t^n + \Delta t$ is

$$
-\,V_i \frac{S_i^{n+1} - S_i^{n}}{\Delta t}
+ \sum_j Q_{ij} + Q_i^{rech} + Q_i^{surf} + Q_i^{riv} + Q_i^{lake} + Q_i^{well}
+ Q_i^{sea} = 0
$$

All terms are taken at $t^{n+1}$, except where this page says otherwise. Each flow $Q$
(m³/s) is positive into the cell. The left-hand side is the residual of the cell; see
[numerics.md](numerics.md).

`sim_type` chooses the kind of run:

- `-1`: steady state. The storage term is left out, and the equation is solved once. Each
  forcing has the values of its first block
- `0`: long-term steady. Time steps from 0 to `end_time`, with storage, and with each
  forcing held at the values of its first block
- `1`: transient. Time steps from `sdate` to `edate`, with forcing that changes in time

In a run with time steps, a forcing is constant over each block of its time series, and the
time steps end at the ends of the blocks. Some values are fixed for a whole step, from the
heads at the start of the step: the water level on the ground surface, the split of each
well rate between its cells with `well_head_type = 1`, and the recharge rejection with
`rech_hort_type = 1` or `rech_dunn_type = 1`. In a steady-state run, all of these come from
the current heads. Before v1.5.0, all but the water level came from the initial heads there,
so the answer could depend on the initial heads.

In a steady-state run, each group of connected cells needs a sea, river or lake boundary.
Without one, nothing sets the level of its heads, except where water leaves through the ground
surface. Cells that are not calculated can cut a region into parts, and then each part is such
a group. A part without a boundary of its own can also be connected by a well to a part that
has one.

Msg123 checks this at the start, for each region with `calcreg_neib = 0` and for the whole
calculation domain with `calcreg_neib = 1`. If there is no sea, river or lake boundary at all,
a steady-state run writes a `Caution!!` to the log, or stops when there is no ground surface
either.

If there is a boundary, Msg123 follows the connections between cells, and the wells, from the
boundary cells. When it cannot reach some calculated cells, the log says so, in every kind of
run:

```
Caution!! 2 calculated cell(s) have no connection to a sea level, river or lake boundary. Their heads can depend on the initial heads. The first is at x = 1, y = 1, layer 1.
```

The run goes on. A steady-state run can then stop with
`Nan detected in the steady state calculation.`, or end with heads in those cells that depend
on the initial heads. The check uses the rivers, lakes and wells at the start of the run, not
those of later blocks.

## Surface water

The top calculated cell of each column exchanges water with the ground surface. With
`geog_flow_type = 1`, the deeper cells do so too; see the end of this section. The flow into
the top cell is:

$$
Q^{surf} = K_z \, \frac{A_s}{d_{top}} \, k_r \, r \, \Delta h_s
$$

- $K_z$, $k_r$: of the top cell
- $A_s$: the area of the top face of the cell, less the areas of the rivers and lakes in
  the column
- $d_{top}$: the distance from the centre of the cell to its top face
- $r$: the fraction of the cell where the ground is below a level: the head, or $H_s$
  (below)
- $\Delta h_s$: the head difference (below)

The water level on the ground surface, $H_s$, is set by `surfw_type`:

- `0`: the head $h$ of the top cell
- `1`: $\min(h, z_s)$
- `2`: $z_s$
- `3`: $z_b$, the lowest ground elevation in the cell (`geoz` of the geography). Without
  geography this is $z_s$

$z_s$ is the elevation of the top face of the top cell. In a steady-state run, $H_s$ comes
from the current heads, so with `surfw_type = 0` there is no exchange in any iteration. In
a run with time steps, $H_s$ comes from the heads at the start of the step. It is updated
when a step converges, and goes back to its value at the start of the step when a step is
tried again. In the first step of a run that does not start from a restart file, $H_s$ is the
initial head itself, whatever `surfw_type` is.

Without geography, the ground is flat in the cell. Then $r = 1$, and

- $h \ge z_s$: $\Delta h_s = \max(H_s, z_s) - h$
- $h < z_s$: $\Delta h_s = \max(H_s - z_s, 0)$

With `surfw_type = 2`, this is a seepage face: water leaves where the head is above the
ground, and nothing enters.

With geography (`&set_geog`), the ground in a cell spans from $z_b$ (`geoz`) to
$z_t = z_b + R$, where $R$ is the relief (`geor`). The part of the cell where the ground is
below a level $y$ is

$$
r(y) = \min\left( \left( \frac{y - z_b}{R} \right)^{a}, 1 \right)
$$

with the parameter $a$ (`geoa`). The top cell exchanges water through all the ground:

- $h \ge z_b$: $\Delta h_s = \max(H_s, z_b) - h$. When water leaves ($\Delta h_s < 0$),
  $r = W$, the wet part of the ground (below). When water enters, $r = r(h)$
- $h < z_b$ and $H_s > z_b$: $r = r(H_s)$ and $\Delta h_s = H_s - z_b$
- otherwise: no exchange

$r = 1$ when the relief is 0. With geography, `surfw_type` must not be `2`.

$W$ comes from the pressure head $\psi(y)$ beside the top cell $c$ at each level $y$. It is
taken from the heads of cell $c$ and of the cell $n$ connected directly below it:

- At $z_1$, the top face of cell $c$ (with `krpos_type = 1`, its centre):
  $\psi_1 = h_c - z_1$
- At $z_0$, the bottom face of cell $c$: $\psi_0 = h_c - \lambda (h_c - h_n) - z_0$
- Between $z_0$ and $z_1$: the straight line from $\psi_0$ to $\psi_1$
- Above $z_1$: $\psi(y) = h_c - y$
- Below $z_0$: $\psi(y) = h_n - y$. With `krpos_type = 1`, this starts at the centre of cell
  $n$, and a straight line joins it to $\psi_0$

$$
\lambda = \min\left( f \, \frac{l_c / K_{z,c}}{l_c / K_{z,c} + l_n / K_{z,n}}, \ 1 \right)
$$

- $l_c$: the distance from the centre of cell $c$ to its bottom face
- $l_n$: the distance from the top face of cell $n$ to its centre
- $f$: 1 with `krpos_type = 1`. With `krpos_type = 0`, it is the thickness of cell $c$ divided
  by $l_c$

The ground is wet where $\psi(y) > 0$. $S$ is the sum of the positive pressure heads over the
ground, each with the part of the ground $dr$ that lies at its level (in m):

$$
S(h_c, h_n) = \int \max\left( \psi(y), 0 \right) dr(y)
$$

$W$ is the wet part of the ground, averaged over heads from 0.05 m below to 0.05 m above the
current ones (lengths in m):

$$
W = \frac{S(h_c + 0.05, \ h_n + 0.05) - S(h_c - 0.05, \ h_n - 0.05)}{0.10}
$$

When no cell is connected directly below the top cell, $W$ is $r(h)$. Before v1.11.0, it was
$r(h)$ in every column. So all the ground below $h$ counted as wet, even where the top cell
was unsaturated. The cell could then lose too much water and hold back too much recharge.

All this is `geog_flow_type = 0` of `&set_geog`. With `geog_flow_type = 1` (added in v1.9.0),
water leaves through the ground at every height of the column, from the deeper cells too, and
nothing enters. The part of the ground below a level $y$ has a form with more parameters. It
is 0 when $y < z_b$, and otherwise

$$
r(y) = 1 - (1 - p) \left( 1 - u^a \right)^b, \qquad
u = \min\left( \frac{y - z_b}{R}, 1 \right)
$$

- $a$: `geoa`
- $b$: `geob`
- $p$: `geop`, the part of the ground that lies at $z_b$

With $b = 1$ and $p = 0$, this is the $r(y)$ above.

The ground is divided between the cells of the column. Beside each cell $c$ is the ground
from its bottom face up to the bottom face of the next calculated cell above it. The top cell
also has all the ground above, and the lowest cell all the ground below. Write $y_0$ for the
level where the ground beside cell $c$ starts. With water up to a level $y$ above $y_0$, this
ground drains

$$
F_c(y) = K_z \, \frac{A_s}{d_{top}}
\left[ \int_{y_0}^{m} \left( r(s) - r(y_0) \right) ds +
(y - m) \left( r(m) - r(y_0) \right) \right]
$$

times the relative permeability $k_r$ of the cell that loses the water. $F_c(y) = 0$ when
$y \le y_0$.

- $K_z$, $A_s$, $d_{top}$: of the top cell, as above
- $m$: the top of the water in this ground. It is $y$, or the upper end of the ground beside
  cell $c$ when $y$ is above that
- $r(y_0)$: 0 for the lowest cell, and when $y_0 \le z_b$

The water comes from these cells:

- For the top cell, with a cell connected directly below it, the water comes from cell $c$
  itself. It loses $(K_z A_s / d_{top}) \, S(h_c, h_n)$, with $S$ as above, but only over the
  ground beside cell $c$. There is no $k_r$, because this ground is saturated
- For a cell with no cell connected directly below it (the lowest cell, or a cell above an
  inactive cell), the water also comes from cell $c$ itself. It loses $k_{r,c} \, F_c(h_c)$
- For any other cell, the water comes up from the cell $n$ directly below. Cell $n$ loses
  $k_{r,n} \, F_c(h_n)$
- Water can also stand in such a cell $c$, above a less permeable cell $n$. Its level is
  $h' = h_c - (K_{z,n} / K_{z,c}) \, l_c$, where $l_c$ is the distance from the centre of
  cell $c$ to its bottom face. When $h' > h_n$, cell $c$ loses
  $k_{r,c} \left[ F_c(h') - F_c(h_n) \right]$

$Q^{surf}$ of a cell is minus the sum of what it loses.

Before v1.10.0, the water always came from cell $c$ itself, with its own head. So a deeper
cell could lose water through the ground while it was unsaturated, with the water table far
below. Before v1.11.0, the top cell still could. Now only a cell with no cell connected
directly below it can.

The wet part of the ground in the column, $r_w$, is the sum of these parts. It is the `wrat`
output:

- For the top cell, with a cell connected directly below it: the part of the ground beside it
  where $\psi(y) > 0$
- For the other cells: $r(m) - r(y_0)$, when the water level $y$ is above $y_0$. Here $y$ is
  $h_c$ for a cell with no cell connected directly below it, and $\max(h_n, h')$ for the rest

## Recharge, precipitation and evapotranspiration

Recharge is a rate $R$ (m/s) for each column. It is given, or computed as precipitation
minus evapotranspiration; see [input_files.md](input_files.md#recharge-precipitation-and-evapotranspiration).
The flow is $R \, A_r$, where $A_r$ is the plan area of the column less the areas of its
rivers and lakes.

Positive recharge enters the top cell. It can be reduced:

$$
Q^{rech} = g_D \, g_G \cdot \mathrm{smin}\left( R \, A_r,\ F \right)
$$

- Geography (`&set_geog`): $g_G$ is the part of the ground that is not wet, from the current
  heads; see [Surface water](#surface-water). Recharge does not enter the wet part. $g_G = 1$
  when the relief is 0, and without geography
  - `geog_flow_type = 0`: $g_G = 1 - W$. Before v1.11.0, it was $1 - r(h)$, and in a run with
    time steps $h$ was the head at the start of the step
  - `geog_flow_type = 1`: $g_G = 1 - r_w$, with two changes to $r_w$ that make it smooth. The
    part of the top cell, with a cell connected directly below it, is $W$ for the ground
    beside it. For any other cell, when $z_b$ lies in the ground beside it, $r(m)$ is
    multiplied by $x^2 (3 - 2x)$. Here $x = \min((y - z_b) / \min(0.1, z_u - z_b), 1)$ (lengths
    in m), and $z_u$ is the upper end of the ground beside the cell
- Horton (`rech_hort_type`): $F$ is the infiltration capacity. With `rech_hort_form = 0`,
  $F = K_z A_r \max\left( 1, (z_s - h)/d_{top} \right)$, where the maximum is smoothed over
  ±10 % of $d_{top}$. With `rech_hort_form = 1`, $F = K_z A_r$. Without Horton,
  $\mathrm{smin}$ returns $R \, A_r$. With geography, $g_G$ acts on $F$ too: only the ground
  that is not wet takes water in. Before v1.10.0, $F$ was that of the whole cell:
  $g_D \cdot \mathrm{smin}( g_G \, R \, A_r,\ F )$
- $\mathrm{smin}(a, F)$ is a smoothed minimum. It is $F$ when $F/a \le 1 - w$, $a$ when
  $F/a \ge 1 + w$, and a quadratic blend between, with $w$ = `rech_hort_rwid`
- Dunne (`rech_dunn_type`): $g_D = 1 - (1 - x^2)^2$, with
  $x = \min(\max((z_{top} - h)/w_D, 0), 1)$ and $w_D$ = `rech_dunn_hwid`. No recharge is
  rejected when the water table is $w_D$ or more below the top of the cell, and all of it
  is rejected when it reaches the top. Without Dunne, $g_D = 1$

With `rech_hort_type = 1` or `rech_dunn_type = 1`, $F$ or $g_D$ comes from the heads at the
start of the step. With `2`, it comes from the current heads. In a steady-state run, `1` is
the same as `2`.

Negative recharge (evapotranspiration) is taken out:

- `rech_root_type = 0`: from the top cell
- `1`: from the root cells, each in proportion to its root fraction
- `2`: from the top cell; what it cannot take passes to the next root cell down
- `3`: from the root cells in proportion to the root fraction; what a cell cannot take
  passes to the next root cell down

The root cells are the cells of the column from the top down to the deepest cell with a
positive root fraction. Their root fractions add up to 1; see
[input_files.md](input_files.md#root-fraction).

With `rech_dreg_type = 1`, each cell takes only a part $f$ of its share:

$$
f = 1 - (1 - x^2)^2, \qquad
x = \min\left( \max\left( \frac{\psi_{top} - \psi_{min}}{\psi_w}, 0 \right), 1 \right)
$$

where $\psi_{top}$ is the pressure head at the top of the cell, $\psi_{min}$ =
`rech_dreg_hmin` and $\psi_w$ = `rech_dreg_hwid`. Nothing is taken at or below
$\psi_{min}$, and the full share at or above $\psi_{min} + \psi_w$. With
`rech_root_type` `0` and `1`, the part a cell does not take is not taken from any other
cell.

The `rech` output is the given recharge minus the recharge applied; see
[outputs.md](outputs.md).

## Rivers

A river in a column has a water level $H$, a bottom level $z_b$ and an area
$A = w \, l$ (width × length in the cell); see [input_files.md](input_files.md#rivers). Its
area is taken out of the surface and recharge areas of the column. The river exchanges
water with one cell $c$:

$$
Q^{riv} = C \left[ \max(H, z_b) - \max(h_c, z_c) \right]
$$

- $z_c$: the level below which the exchange no longer depends on $h_c$. It is $z_b - b$
  when the river has water ($H > z_b$), and $z_b$ when it is dry ($H \le z_b$)
- $b$: the river bed thickness `ribt`, or 0 when it is not given

With river bed values (`ribk` = $K_b$, `ribt` = $b$):

- $C = K_b A / b$, and the flow is not multiplied by $k_r$
- $c$ is the cell that holds the bottom of the bed, $z_b - b$

Without river bed values:

- $C = K_z A / L$, and the flow is multiplied by the $k_r$ of the cell. $K_z$ is that of
  the top cell. $L$ is set by `abyd_type`: from the river bottom to the centre of the top
  cell, by default
- $c$ is the top cell of the column

So a river with water feeds the groundwater when $h_c < H$, and drains it when $h_c > H$.
Below $z_c$ the head difference no longer changes. A dry river acts as a drain at $z_b$.

With river bed values and water in the river, this is the form of the river package of
MODFLOW 6 (Langevin et al., 2017), with the bottom of the bed as its bottom elevation.

## Lakes

A lake in a column has a water level $H$, a bottom level $z_b$ and an area $A$ (`laar`).
The equations are those of [Rivers](#rivers), with the lake bed values `labk` and `labt` in
place of `ribk` and `ribt`, and `lbed_type` in place of `rbed_type`. The lake area is taken
out of the surface and recharge areas of the column.

## Wells

A well has a rate $Q_w$ (positive into the ground) and a screen from a top layer to a
bottom layer. Each screen cell $j$ has the conductance

$$
T_j = \sqrt{K_{x,j} K_{y,j}} \; \Delta z_j
$$

where $\Delta z_j$ is the thickness of the cell. The flow of each cell follows from a common
head $H_w$ in the well. The bottom of the well, $z_w$, is the bottom of the lowest screen
cell.

With `well_head_type = 2` (the default), the flows come from the current heads and are set
again in every iteration. Each conductance is reduced to the wet part of the cell:

$$
w_j = \min\left( \max\left( \frac{h_j - z_j}{\Delta z_j}, 0 \right), 1 \right), \qquad
c_j = w_j T_j
$$

where $z_j$ is the bottom of cell $j$. In the lowest screen cell only, $w_j$ is never less
than $10^{-6}$, except in a pumping well with `well_bott_type = 2`. Then

$$
H_w = \frac{\sum_j c_j h'_j + Q_w}{\sum_j c_j}, \qquad
Q_j^{well} = c_j \left( H_w - h'_j \right)
$$

- `well_bott_type = 1` (the default): $h'_j = \max(h_j, z_w)$. When a pumping well
  ($Q_w < 0$) would have $H_w$ below $z_w$, $H_w$ is set to $z_w$. The well then takes less
  than its rate
- `well_bott_type = 0`: $h'_j = h_j$, and $H_w$ has no lower limit. The flows always add up
  to $Q_w$
- `well_bott_type = 2`: as `0`, until a pumping well cannot get its rate with $H_w$ at the
  bottom. Then the equations below are used

With `well_bott_type = 2`, a pumping well first gets what the cells give when the water level
in the well is as low as it can be. The part of the rate that is still missing is

$$
Q^{lack} = -Q_w - \sum_j c_j \left( h_j - e_j \right)
$$

where $e_j$ is the lowest water level in the well for cell $j$: $z_j$ for a well with a screen
from the well screen file (see below), and $z_w$ for the other wells. When
$Q^{lack} \le 0$, the flows are those of `well_bott_type = 0`. When $Q^{lack} > 0$, the missing
part is split between the cells by their $c_j$, so a dry cell gives nothing:

$$
Q_j^{well} = -c_j \left( h_j - e_j \right) - F \, Q^{lack} \, \frac{c_j}{\sum_j c_j}
$$

$$
F = x^2 \left( 3 - 2x \right), \qquad
x = \min\left( \frac{\sum_j c_j}{0.05 \, \sum_j T_j}, 1 \right)
$$

While $\sum_j c_j$ is at least 5 % of its value in full cells, $F = 1$ and the well takes its
full rate. Below that, $F$ falls to 0 as the cells run dry, and the pumping is reduced by
$(1 - F) \, Q^{lack}$. When all the cells are dry, the well takes nothing.

With `well_head_type = 1`, the heads and the relative permeabilities at the start of the step
are used, and the flows are fixed for the whole step:

$$
H_w = \frac{\sum_j k_{r,j} T_j h_j + Q_w}{\sum_j k_{r,j} T_j}, \qquad
Q_j^{well} = k_{r,j} T_j \left( H_w - h_j \right)
$$

- With `well_bott_type = 1`, $H_w$ is set to $z_w$ when a pumping well would have it below
  $z_w$
- In a pumping well, a cell has no flow when both $H_w$ and $h_j$ are at or below $z_w$. So a
  well can take less than its rate with `well_bott_type = 0` too
- When the well puts water in ($Q_w > 0$), the whole rate enters

When a pumping well takes less than its rate, the log file says so; see
[outputs.md](outputs.md#log-file).

In a steady-state run, `well_head_type = 1` is the same as `2`. A well with the rate 0 still
lets water flow between its screen cells.

With a well screen file (`screen_type = 1`; see [input_files.md](input_files.md#wells)), the
head loss between the cell and the well is included. It needs `well_head_type = 2`. Only the
cells that the screen overlaps are screen cells. Their conductance $T_j$ is replaced by

$$
C_j = \frac{2 \pi K_j b_j}
{\ln \dfrac{r_0}{r_w} + \left( \dfrac{K_j}{K_s} - 1 \right) \ln \dfrac{r_s}{r_w}},
\qquad K_j = \sqrt{K_{x,j} K_{y,j}}
$$

where $b_j$ is the length of the screen inside the cell, $r_w$ the radius of the well, $r_s$
the outer radius of the skin and $K_s$ the conductivity of the skin. $r_0$ is the distance
from the well where the head equals the head of the cell (Peaceman, 1983):

$$
r_0 = 0.28 \, \frac{\sqrt{ \left( K_y / K_x \right)^{1/2} \Delta x^2
+ \left( K_x / K_y \right)^{1/2} \Delta y^2 }}
{\left( K_y / K_x \right)^{1/4} + \left( K_x / K_y \right)^{1/4}}
$$

where $\Delta x$ and $\Delta y$ are the lengths of the cell along $i$ and $j$. The run stops
if the denominator of $C_j$ is not positive.

The equations for `well_head_type = 2` then hold with these changes:

- $c_j = w_j C_j$, and $w_j$ is the wet part of the screen inside the cell, not of the whole
  cell. $C_j$ also replaces $T_j$ in $x$
- When $H_w$ is below the bottom $z_j$ of a cell, that cell flows only down to its own
  bottom: $Q_j^{well} = c_j ( z_j - h'_j )$. The rest of the rate is split between the
  cells below, and $H_w$ is computed again from them
- With `well_bott_type = 0`, the lowest screen cell has no such limit, so the flows still add
  up to $Q_w$
- With `well_bott_type = 2` and $Q^{lack} > 0$, the equation with $F$ is used for all the cells

## Sea boundary

Sea cells have a fixed head, the sea level $H_{sea}$; see
[input_files.md](input_files.md#sea-level). A calculated cell next to a sea cell, on any of
its six faces, exchanges

$$
Q^{sea} = K_i \, k_r \, \frac{A}{d_i} \left( H_{sea} - h_i \right)
$$

- $K_i$: the conductivity of the cell in the direction of the face
- $A$: the area of the face, and $d_i$ the distance from the centre of the cell to the face
- $k_r$: the relative permeability of the cell when water flows out to the sea. When it
  flows in, $k_r$ is taken at the sea level: at the top of the cell for a sea cell above,
  at the bottom for one below, and at the position of `krpos_type` for one at the side

## Mass balance

The terms of the equation of each cell are summed over the cells of each mass-balance
region and over time. Flows between cells of the same region cancel, so the `FLOW` column
keeps only the flow across the border of the region. The sum of all columns, `ALL`, is the
sum of the residuals; it is small when the steps converge. See
[outputs.md](outputs.md#mass-balance-file).

The `MASS ERROR` column of the convergence file is the sum of the absolute residuals over
all cells, divided by the sum of the absolute external flows. See
[numerics.md](numerics.md#convergence-tests).

## References

- Dunne, T., and Black, R. D. (1970). Partial area contributions to storm runoff in a small
  New England watershed. *Water Resources Research*, 6(5), 1296–1311.
- Horton, R. E. (1933). The rôle of infiltration in the hydrologic cycle. *Eos,
  Transactions American Geophysical Union*, 14(1), 446–460.
- Langevin, C. D., Hughes, J. D., Banta, E. R., Niswonger, R. G., Panday, S., and Provost,
  A. M. (2017). Documentation for the MODFLOW 6 Groundwater Flow Model. *U.S. Geological
  Survey Techniques and Methods*, book 6, chap. A55.
- Mualem, Y. (1976). A new model for predicting the hydraulic conductivity of unsaturated
  porous media. *Water Resources Research*, 12(3), 513–522.
- Peaceman, D. W. (1983). Interpretation of well-block pressures in numerical reservoir
  simulation with nonsquare grid blocks and anisotropic permeability. *SPE Journal*, 23(3),
  531–543.
- Richards, L. A. (1931). Capillary conduction of liquids through porous mediums.
  *Physics*, 1(5), 318–333.
- van Genuchten, M. Th. (1980). A closed-form equation for predicting the hydraulic
  conductivity of unsaturated soils. *Soil Science Society of America Journal*, 44(5),
  892–898.
