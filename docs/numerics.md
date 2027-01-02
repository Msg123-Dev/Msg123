# Numerical methods

This page explains how Msg123 solves its equations, and how the settings of `&set_solution`
and `&set_amg` act. The equations are in [model.md](model.md). Each setting, with its
default, is in [namelist.md](namelist.md#set_solution).

## One time step

In each time step, Msg123 finds the heads at the end of the step. The equations are
nonlinear, because storage and relative permeability depend on the head. They are solved by
outer (nonlinear) iterations, at most `maxout_iter` of them. Each outer iteration does
these things:

1. Builds a linear system from the current heads: a matrix, and the residual of the
   equation of each calculated cell
2. Solves the linear system for the change of head, with inner (linear) iterations. See
   [Linear solvers](#linear-solvers)
3. Limits the change, and adds it to the heads. See
   [Line search and step limits](#line-search-and-step-limits)
4. Tests for convergence. See [Convergence tests](#convergence-tests)

When the step converges, it is accepted, the outputs due at its end are written, and the
next step begins. When it does not, the heads go back to their values at the start of the
step, and the step is tried again with a shorter time step. See
[Time step control](#time-step-control).

With `column_type = 1`, Msg123 also solves columns of cells on their own. See
[Column solution](#column-solution).

A steady-state run (`sim_type = -1`) has no time steps. It does the outer iterations once,
from the initial heads. If they do not converge within `maxout_iter` iterations, the run
stops with `Steady state calculation didn't converge.`, or goes on if `noconv_type = 1`.

The convergence file has one line for each outer iteration and shows why a step failed.
See [outputs.md](outputs.md#convergence-file).

## Time step control

These rules apply to runs with time steps (`sim_type = 0` and `1`).

The first time step is `init_step`. A run that starts from a restart file can take the time
step from the file instead; see [restart.md](restart.md#starting-from-a-restart-file).

After a step converges, the next time step is chosen by `tstep_type`, from `incr_multi`,
`decr_multi`, `incr_iter` and `decr_iter`. It is never longer than `max_tstep`.

When `dstor_max` is positive, the next time step $\Delta t_{n+1}$ is also kept at or below

$$
\frac{\Delta t_n}{2}\left(1 + \frac{\texttt{dstor\_max}}{\Delta S_{max} + 10^{-5}}\right)
$$

where $\Delta S_{max}$ is the largest change of water storage in one cell over the last
step, as a volume fraction. A step that changed the storage by `dstor_max` keeps its length.

A step is shortened so that it ends exactly at these times:

- the end of the run
- the end of a block of a forcing series, in a transient run
- an output time, when `sim_type = 0` or `outstep_type = 1`

An output time does not change the answer, so the step after it grows from the length the
step had before it was shortened. The end of a forcing block changes the inputs, so the
step after it grows from the shortened length. When the last step is shortened to end at
the end of the run, the next time step in the restart file grows from the length before the
cut, unless a forcing block also ends exactly there.

When a step fails, the time step is multiplied by `decr_multi`, and the step is tried again.
If the time step would then become shorter than `min_tstep`:

- with `noconv_type = 0`, the run stops with `Time Step is too small.`
- with `noconv_type = 1`, the last iteration is accepted, unless its heads are not numbers
  or are past the limits in [Line search and step limits](#line-search-and-step-limits).
  The log file gets `Warning!! Non-converged step accepted at time <time>`

With `min_tstep = 0`, the time step goes on shrinking until it is too short to move the time
forward. Then the run stops with `Time Step is too small.`, or, with `noconv_type = 1`, the
step is accepted.

## Picard and Newton iterations

An outer iteration is either a Picard iteration or a Newton iteration.

- Picard: the relative permeability, in the flows between cells and at the boundaries, is
  taken from the heads of the last iteration. The matrix is symmetric
- Newton: the matrix also has the derivatives of the relative permeability with respect to
  head. It is the Jacobian of the equations, computed analytically. The matrix is not
  symmetric

In both, the change of storage over the step enters with its derivative with respect to
head.

With geography, the wet part of the ground depends on the heads of several cells of a column;
see [model.md](model.md#surface-water). Its derivatives enter like this:

- Flow out through the ground, `geog_flow_type = 0`: Newton has the derivatives of $W$ with
  respect to the heads of the top cell and of the cell directly below it. Picard takes $W$ from
  the heads of the last iteration
- Flow out through the ground, `geog_flow_type = 1`: both have the derivative with respect to
  the head of the cell that loses the water. Newton also has the one with respect to the head
  of the cell directly below. For the top cell, Picard adds that one to the diagonal of the
  matrix, so that the matrix stays symmetric
- Recharge: both have the derivative with respect to the head of the top cell. Newton also has
  the one with respect to the head of the cell directly below
- Recharge, `geog_flow_type = 1`: Newton also counts the heads of the cells further down. The
  matrix has no term between them and the top cell. So each of these cells is taken to follow
  the cell above it, by a ratio from the matrix of the column, and the sum is added to the term
  between the top cell and the cell directly below it. This is left out in the iterations right
  after a full rollback

`picard_iter` chooses between them: `-1` for Picard only, `0` for Newton only, and a
positive `N` for `N` Picard iterations, then Newton. Picard iterations are often more robust
from heads far from the answer. Newton iterations converge faster near it.

A Picard step can be shortened when it makes the residual grow; see `picard_btr`,
`picard_btol`, `picard_bfact` and `picard_blim` in
[namelist.md](namelist.md#nonlinear-iteration). The shortening stops when the largest head
change of the shortened step would be below `criteria`.

In a steady-state run, when the line search rolls back two Newton steps in full in a row,
the next iteration is a Picard iteration. If the Newton iterations after it are again rolled
back twice in a row, the run stops with `Stop due to repeated full rollback in
backtracking` in the convergence file.

## Line search and step limits

Before the change of head is added, it is limited in three ways:

- The change is cut where it would make a head lower than −10 000 m. This is not done in
  the iteration right after a full rollback
- The whole change is scaled down when it is longer than the largest step length: 1000
  times the length of the vector of heads at the start of the try, and at least 1 m. The
  lengths are taken on the scaled heads; see [Scaling and datum](#scaling-and-datum)
- When `dsat_max` is positive, the whole change is scaled down so that the estimated change
  of saturation in each cell is at most 0.9 × `dsat_max`. This has no effect in a
  steady-state run

A Newton step then goes through a line search. The step is multiplied by a length
$\lambda$, starting from 1. The merit of the heads is half the sum of the squared residuals,
$f = \tfrac{1}{2}\lVert F \rVert^2$. With the slope $g$ of the merit along the step, a length
is accepted when

$$
f(\lambda) \le f(0) + 10^{-4}\,\lambda\, g
$$

If not, $\lambda$ is made shorter, from a quadratic or cubic fit of the merit, to between 0.1
and 0.5 times its last value. If the residual is not a finite number, $\lambda$ is halved.

The line search gives up when $\lambda$ is so short that no head would change by more than
about 1e-7 of its value. It does not give up while $\lambda$ is above 0.1. Then:

- In a run with time steps and `conv_type = 1`, the line search starts again from
  $\lambda = 1$ with a weighted merit, in which the residual of each cell is divided by what
  the residual test allows in that cell. If this passes, the convergence file shows
  `Line search passed with the residual-weighted merit.` The weighted merit is not used
  again until the mass error reaches a new low
- Otherwise the step is rolled back in full: the heads stay as they were. In a run with
  time steps, the try ends with `Stop due to maximum value or change in backtracking`, and
  the step is tried again with a shorter time step

An accepted length can also give $f(\lambda) < f(0) + 0.9\,\lambda\, g$: the merit went down
so much that the step could have been longer.

- If $\lambda = 1$ and `expd_type = 1`, the line search doubles $\lambda$, up to the largest
  step length, while the first test still holds
- If $\lambda$ was shortened before, or the doubling went past the first test, the line
  search looks between the last two lengths for one that meets both tests. If it finds
  none, it takes the shorter length, and counts one failed test in the `BETA` column of the
  convergence file
- If $\lambda = 1$ and `expd_type = 0`, the full step is kept

When the failed tests in one try of a time step are more than `maxbeta_iter`, the try ends
with `Stop due to maximum number of beta condition failures`.

When the step is at the largest step length in 5 iterations in a row, the try ends in a run
with time steps, as after a full rollback.

In a run with time steps, a try also ends when the largest head change of an iteration is
1000 m or more, or when the head at that cell is 10 000 m or more in absolute value. The
convergence file shows `Didn't converge due to maximum value or change`, or the backtracking
message above.

## Column solution

With `column_type = 1`, Msg123 also solves columns of cells on their own, to bring down the
residual where the linear system does not describe the equations well. A column is all the
calculated cells at the same position in plan, from top to bottom. While a column is solved,
the heads of the other columns are held. The equations of its cells are complete: they
include recharge, evapotranspiration, wells, surface water, rivers, lakes and the sea.

A column is solved with Newton iterations, at most 10, until the largest change of head in
the column is at most `criteria`. They end earlier when they cannot lower the residual of the
column any more.

Columns are solved at three points:

- At the start of each try of a time step, all the columns are solved
- In the line search, when $\lambda = 1$ does not pass, Msg123 takes the part of the residual
  that the linear system did not predict, and estimates from it the change of head in each
  column. The columns where this change is larger than `criteria` are solved. This is
  repeated, at most 10 times, as long as the sum of the squared residuals goes down by more
  than 5 % each time. If the heads then pass the test for $\lambda = 1$, the iteration goes on
  with them, and the step is not made longer, even with `expd_type = 1`. If they do not pass,
  $\lambda$ is made shorter in the usual way
- At the end of a Newton iteration that does not end the try, the columns chosen in the same
  way are solved once more. This is left out when the line search passed with solved columns.
  If the sum of the squared residuals goes up, the heads go back to what they were

This is used only in runs with time steps, and not with `picard_iter = -1`. With a positive
`picard_iter`, the second and third points apply only to the Newton iterations.

## Convergence tests

An outer iteration passes the head test when the largest change of head over all cells is at
most `criteria`, in metres.

With `conv_type = 1`, the step must also pass the residual test: the residual of each cell
must be small enough. The tolerances `res_rel_tol` and `res_abs_tol`, and the floors that also
let a cell pass, are in [namelist.md](namelist.md#convergence).

- In a run with time steps, the residual test is done after the head test passes
- In a steady-state run, the residual test is done at the start of each outer iteration,
  before the linear solve. In the first iteration the tolerances are 100 times smaller.
  After the first iteration the head test of the last iteration must also have passed

With `conv_type = 0`, the head test alone decides.

In a run with time steps, a try also ends early in these cases:

- The mass error is above 1e-4 and has not gone down for 10 iterations in a row:
  `Stop due to stagnation of mass balance error`
- In Newton iterations, the mass error has not gone 0.1 % below its lowest value for 100
  iterations in a row: `Stop due to cycling of mass balance error`

The mass error is the `MASS ERROR` column of the convergence file: the sum of the absolute
residuals, divided by the sum of the absolute external flows.

## Linear solvers

The linear system of a Picard iteration is solved by the preconditioned conjugate gradient
method. The system of a Newton iteration is solved by BiCGSTAB.

The inner iterations stop when the residual of the linear system, divided by the residual at
the start, is at most a tolerance $\eta$, or after `maxinn_iter` iterations.

- In a steady-state run, $\eta = 10^{-12}$
- In a run with time steps, $\eta$ starts at 0.5 in each try of a step. After each Newton
  iteration it is chosen by the Eisenstat–Walker rule, from how well the linear model
  predicted the new residual, between 1e-4 and 0.9. Picard iterations use the value it has
  at that time
- In a run with time steps and `conv_type = 1`, $\eta$ has a further lower limit once the head
  test has passed in a try. In the Newton iterations after that, $\eta$ is not smaller than
  $0.1 / R$, or than 0.9 if $0.1 / R$ is larger. $R$ is the largest value, over the cells, of
  the residual divided by what the residual test allows in that cell. Cells that pass the
  test because their terms are small are left out. So the linear system is solved only as far
  as the residual test needs

The inner iterations also stop when the residual is not a number (NaN). When they end without
reaching $\eta$, and the residual at the end is NaN or more than 1000 times the smallest
residual seen, the solution with the smallest residual is used.

The `INNER` column of the convergence file shows the number of inner iterations. If it often
reaches `maxinn_iter`, raise `maxinn_iter`, or try another preconditioner.

## Preconditioners

`precon_type = 0` uses DILU: an incomplete LU factorization without fill-in, in which only
the diagonal is changed. When `dilu_shift` is positive, each changed diagonal is kept at
least `dilu_shift` times the original diagonal in absolute value, with the sign of the
original.

`dilu_type` sets the order of the cells in DILU:

- `0`: the natural order of the cells
- `1`: multicolour order. Each column of cells gets one colour. The columns are numbered by
  their distance from a start column, and the colours repeat in that order. There are
  `color_num` colours, or fewer when there are fewer distances. The cells of one colour are
  worked on together, in parallel. The GPU build needs this order; see
  [parallel.md](parallel.md#gpu-with-openacc)

`precon_type = 1` uses algebraic multigrid by smoothed aggregation:

- The coarse levels are built again for each new matrix. Two cells are strongly connected when
  the off-diagonal entry between them is larger than `amg_theta` times the geometric mean
  of their diagonals, in absolute value. Groups of strongly connected cells become the
  unknowns of the next coarser level. When the levels are built for the first time, the log
  file says how many unknowns, summed over the levels, are in no group:
  `AMG: <n> points are in no aggregate at the first setup.`
- The operator that carries a correction from a coarse level to the finer one is smoothed by
  one Jacobi step with the weight `jac_omega`
- There are at most `amg_nlevel` levels. The levels stop early when a level has 9 unknowns
  or fewer
- One application of the preconditioner is `maxvcy_iter` V-cycles. On each level, the
  smoother makes `max_sweep` sweeps before going down and after coming back up. A sweep is
  a forward and a backward substitution. On the finest level it uses the diagonal of DILU.
  On the coarser levels it uses the diagonal of the matrix, which makes it a symmetric
  Gauss–Seidel sweep
- On the coarsest level the same substitution is done once. That level is not solved
  exactly

The GPU build needs `precon_type = 0`.

## Scaling and datum

Inside the solver, the heads are scaled:

$$
h_s = \frac{h - z_0}{L}
$$

`datum_type` chooses $z_0$ and $L$:

- `0`: $z_0 = 0$, and $L$ is the smallest power of two at or above the largest absolute
  elevation of the grid
- `1`: $z_0$ is the lowest elevation of the grid, and $L$ is the smallest power of two at or
  above the elevation range of the grid

Volumes and flows are scaled by $L^3$ in the same way. Because $L$ is a power of two,
dividing by it adds no rounding. The settings, the convergence file and the outputs use the
values without scaling.

`datum_type = 1` can help when the grid lies far above or below elevation 0. The scaled
heads then keep more of their digits for the part that changes. The answer changes only at
the level of rounding.

If the elevation range used for $L$ is zero, the run stops with `Input a valid grid
elevation range.`

## When a run does not converge

Start from the convergence file. The message before the failed try tells what ended it.

- `Stop due to maximum number of nonlinear iteration`: raise `maxout_iter`, or use Picard
  iterations first (`picard_iter` positive). Shorter time steps also help: lower
  `init_step`, `incr_multi` or `max_tstep`
- `Didn't converge due to maximum value or change`: the heads run away. Check the inputs
  near the cell in `MAXIMUM CELL`, then try shorter time steps or `dsat_max`
- `Stop due to maximum value or change in backtracking`: one of three things happened. The
  heads ran away; the line search could not lower the residual and rolled the step back in
  full; or the step was cut to the largest step length 5 times in a row. If `MAXIMUM
  CHANGE` is already below `criteria` when this message comes, the residual test of
  `conv_type = 1` asks for a value the iterations cannot reach. Give a positive
  `res_abs_tol`, or use `conv_type = 0`
- `Stop due to maximum number of beta condition failures`: raise `maxbeta_iter`, or set it
  to `0` to switch the limit off
- `Stop due to stagnation of mass balance error`: the iterations are stuck, not at the limit
  of the arithmetic. Use shorter time steps, or Picard iterations first (`picard_iter`)
- `Stop due to cycling of mass balance error`: this comes only when `maxout_iter` is 100 or
  more. It can mean that the residual test asks for more than the arithmetic can give.
  Give a positive `res_abs_tol`
- `INNER` often at `maxinn_iter`: raise `maxinn_iter`, or try `precon_type = 1`

A steady-state run that does not converge ends its iterations with `Didn't converge in
steady state calculation` in the convergence file. When the line search rolled back two
steps in full in a row, and the Picard iteration after them did not help, `Stop due to
repeated full rollback in backtracking` comes before it. The run then stops with `Steady
state calculation didn't converge.` With `noconv_type = 1` it goes on with the last heads
instead, and the log file gets a warning. To help a steady-state run converge:

- Start from better initial heads, for example from a restart file; see
  [restart.md](restart.md#when-to-use-a-restart)
- `Nan detected in the steady state calculation.` with a list of regions: water in those
  regions can leave only through the ground surface. Check their boundaries. The message
  can instead say that the only outlet of the whole calculation domain is the ground
  surface
- `Nan detected in the steady state calculation.` with nothing after it: look in the log for
  `Caution!! <n> calculated cell(s) have no connection to a sea level, river or lake
  boundary.` These cells are cut off by cells that are not calculated. See
  [model.md](model.md#time-discretization-and-simulation-types)

If the time step keeps shrinking, the run stops with `Time Step is too small.` `noconv_type =
1` lets the run go on instead. Use it only to find where the trouble is: each accepted step
is a warning in the log file, and the log file gives their number at the end.
