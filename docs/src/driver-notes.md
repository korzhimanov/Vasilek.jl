# Notes on the 1D1V driver

```@meta
CurrentModule = Vasilek.VlasovPoisson1D1V
```

The reasoning behind `Vasilek.VlasovPoisson1D1V`, moved here from its
docstrings so that those can say what the functions do. The numbers below are
as they were measured when each choice was made; the test suite asserts the
ones that matter.

## Grids

A grid is a type, a [`UniformGrid`](@ref Vasilek.Grids.UniformGrid) or a
[`NonUniformGrid`](@ref Vasilek.Grids.NonUniformGrid), and whether it is uniform
is decided where it is built. The driver takes `x` and `v` as grids, ranges or
vectors of nodes and makes grids of them first, with
[`grid`](@ref Vasilek.Grids.grid): a range is uniform as it stands, its `step`
the spacing to the bit, and a vector is classified once, by the rule below.
Everything after dispatches on the answer: the field solve takes a
`UniformGrid` `x`, [`OnGrid`](@ref Vasilek.Advection.OnGrid) puts a scheme that
takes a Courant number on a `UniformGrid` alone, and a sub-step is bounded by
the grid's spacing or by a `PFCNonUniform`'s own narrowest width.

Until then each place that needed a spacing derived it again, from a vector of
its own. The field solve held the node spacings of `x` to rounding. `OnGrid`
held cell widths to 1e-12 of the first, and refused Float32 coordinates, Float64
ones near 1e6 and a uniform `x` of 17000 cells, all of which the field solve
took, so that only `PFCNonUniform` ran on them; then it took the widths to the
field solve's rounding with a `scale`, the largest coordinate, which the driver
passed beside them, since widths widened to the data's type no longer show
their coordinates' rounding. One spacing was the first node difference in the
field solve, the first cell width in `OnGrid`, and `L/N` in an `OnGrid` a caller
built, which differ in the last bit, and such an `OnGrid` was refused on the
very grid it was given with until it was compared to rounding.

**Uniform is to rounding**: every spacing the first to 1e-10 of it, or to 8
ulps of the largest node in the nodes' own type, whichever is more, and never
past 0.5% of a cell. The points are rounded on the scale of the largest of
them, so the spacings of a uniform grid scatter by an ulp or two of it whatever
built it -- at most 2 for a collected range, `LinRange`, `(1:N)*Δx` or `cumsum`,
measured to N = 10⁶ in Float64 and in Float32. Against the spacing that is
N·eps: far below 1e-10 for a Float64 grid of ordinary size, but a few parts in
10⁶ for a 64-point Float32 one, and past 1e-10 for Float64 ones of N ≈ 5×10⁵ or
far from the origin. The ulps admit those; a grid stretched by a millionth of a
cell is refused either way.

**The cap.** Without it the 8 ulps were 16% of a cell on a Float16 grid over
[−4, 4], and a Float16 `v` whose cells differ by 12% was uniform: `Upwind` ran
on it at the Courant number of its first spacing, quietly wrong by up to the
ratio between its cells. Past 0.5% of a cell a grid is not uniform, whatever its
rounding, since a Courant number taken from one spacing is off by as much at
another. Measured on Julia 1.13, max|Δ| the largest departure of a spacing from
the first, over collected `range(h; step, length)` and `range(a, b; length)`,
`LinRange`, `(1:N)*h` and `cumsum` on L = 4π:

| nodes | N | max\|Δ\|/h | 8 ulps / h | `grid` |
|---|---|---|---|---|
| Float64, every builder | 32 to 10⁶ | ≤ 1.8e-10 | ≤ 1.1e-9 | uniform |
| Float32, every builder | 2000 | ≤ 2.1e-4 | ≤ 1.2e-3 | uniform |
| Float32, every builder | 20000 | ≤ 1.3e-3 | ≤ 1.2e-2 | uniform |
| Float32, `range(a, b; length)` | 10⁵ | 3.8e-3 | 3.0e-2 | uniform |
| Float32, the other four | 10⁵ | 5.8e-3 to 9.4e-3 | 6.1e-2 | non-uniform |
| Float32, every builder | 10⁶ | ≥ 3.9e-2 | ≥ 0.31 | non-uniform |
| `Float16.(-4:0.25:4)`, exact | 33 | 0 | 0.13 | uniform |
| Float16 range over [−4, 4] | 41 | 9.8e-3 | 0.16 | non-uniform |
| `Float16.(-4:0.2:4)` | 41 | 9.8e-3 | 0.16 | non-uniform |
| `Float16.(-6:0.1:6)` | 121 | 3.9e-2 | 0.31 | non-uniform |
| Float16, cells 12% apart | 41 | 0.11 | 0.15 | non-uniform |
| `1e6 .+ (0:63)*0.1` | 64 | 1.2e-9 | 9.3e-9 | uniform |
| stretched by 1e-6 of a cell | 32 | 3.9e-7 | 3.6e-14 | non-uniform |

`test/test_grids.jl` pins the rows 1.9 times or more inside or outside the
bound. The non-uniform Float32 and Float16 rows were uniform without the cap:
`PFCNonUniform`, the default, runs on them as it did, a scheme that takes a
Courant number is refused on them, and so is an `x` of them by the field solve.
At 10⁵ cells the verdict depends on the length from the origin as well as on
the builder: on L = 1, `collect(range(Float32(1e-5); step = Float32(1e-5),
length = 10^5))` is uniform.

**The same grid** ([`samecells`](@ref Vasilek.Grids.samecells)) is as many cells
and the same spacing, or the same widths, to 4 ulps of the coarser type or to
the rounding of the nodes either grid was built from, by the rule above. An
`OnGrid` built on `L/N` is kept on cell centres `(j − 1/2)L/N`, whose first
difference is an ulp off; one built on a Float32 spacing is kept on the Float64
grid; one built on `0.1` is kept on nodes near 1e6, whose first difference is
2.3e-10 of a cell off. A `PFCNonUniform` is held closer, to 4 ulps of the
coarser type or 1e-12, whichever is more, alone, as it was: the widths it advects on have to be the widths
the run sums with, and allowed the nodes' rounding, one on a Float32 grid's
first difference in every cell ran with its mass drifting by 1e-8 rather than
1e-16. `PFCNonUniform(grid(x); …)` is built on the widths the run sums with.

**A uniform grid's widths are its spacing.** On a `UniformGrid` every cell is
`h`: the driver sums on `fill(h, n)`, a `PFCNonUniform` built on the grid takes
those widths, its limiter coefficient 2 to the bit, and `cell_widths` of a range
is its step in every cell. They were the nodes' cell widths, which take up to 9
distinct values in their last bits on the uniform grids the suite uses, and one
on those whose nodes are exact, as `range(-8, 8; length = 65)`. Every number the
driver returns moved at round-off for it. Against the nodes' widths, on the
32 × 41 Landau grid of `test/test_driver.jl` at 1% and 5% over 100 and 400
steps, with the defaults, `Upwind`, `BGK` or `Landau1P`, and on the README's
grid: in Float64 near the origin up to 1.9e-15 of the peak in `f` and 1.8e-14
of the largest `ε_e`, the larger at 1%, whose `ε_e` is small; at 1e6, 6.7e-12
and 7.5e-11, the bias the mean spacing lost, below; and by the Float32 nodes'
rounding, 1.2e-8 and 2.5e-7 on a Float32 `x` under Float64 data, 9.6e-7 and
5.1e-6 all in Float32.

**The collision operators sum on them too.** The driver hands an operator the
grid's nodes as [`GridNodes`](@ref Vasilek.Collisions.GridNodes), which carry
its widths, through `Collide(op, grid, Δt)`, and a range is wrapped lazily by
`GridNodes` with its grid's widths, as `cell_widths(r)` gives, without
collecting its nodes; on a vector of nodes an operator still takes the nodes'
own cell widths. Summed on those while the run summed on
the spacing, a two-stream run on a Float32 `v` to `t = 5` lost 1.2e-9 of its
mass under `BGK` and 2.6e-10 under `Landau1P`; it keeps it to 3e-16 now.

**A vector's spacing is its mean**, `(z[end] − z[1])/(n − 1)`, not its first
difference, which carries the rounding of the largest node: `n` cells of the
first difference were 2.3e-10 off the box of `1e6 .+ (0:63)*0.1`, `n` cells of
the mean 7.4e-12. On the 32 cells of the Landau run in `test/test_driver.jl`
moved to 1e6 they are 3.9e-11 and 4.4e-13 off, and the run there under `Upwind`
is 1.2e-14 of the peak from the run at the origin, where it was 1.1e-12. The collected nodes of
`-4.0:0.2:4.0` have the mean 0.2, the step written, where their first
difference is 0.20000000000000018.

**A range keeps its step.** The driver takes a range's nodes collected, and its
spacing is its `step`. Its nodes are checked as a vector's are, against the cap
too: a Float16 range over [−4, 4] is not uniform. On the grids of
`test/test_driver.jl` the step is the collected nodes' mean spacing, and a run
on ranges is the run on the collected nodes to the bit, with the defaults and
under `Upwind`; before the grid types it was 8.3e-16 of the peak from it,
through range arithmetic in its widths. A Rational `v` runs on its nodes in
Float64, its spacing the exact mean rounded once: to the bit of `Float64.(v)`
where the two means round alike, as on `-4//1:1//5:4//1`, and an ulp of the
spacing apart where they do not, 1.1e-15 of the peak on `-3//2 .+ (0:20) .// 3`.

**A `PFCNonUniform` beside a uniform grid belongs on the grid**,
`PFCNonUniform(grid(x); …)`, on the widths the run sums with. One built on the
nodes' `cell_widths` is held to those to 4 ulps of the coarser type or 1e-12,
whichever is more. The nodes' widths are about an ulp of the largest node off
the spacing: in Float64 1.1e-15 to 1.4e-14 of a cell on the suite's common
grids, and on [0, 4π) 1.8e-13 at 4096 cells, and it is taken; 1.6e-12 at 16384 cells, 8.3e-7
on a Float32 `x` and 9.2e-10 near 1e6, and it is refused, with how far and what
to build instead. Taken to the nodes' rounding, the Float32 one ran with its
mass drifting by 6.1e-10 over 20 steps, where one built on the grid keeps it
to 1e-12, as `test/test_driver.jl` asserts.

## `make_poisson`

Spectral Poisson solve on a uniform periodic x grid, returning `e` with
`∂e/∂x = ρ`: the package's `PoissonFFT1D` with its centred derivative and a
workspace of its own.

The grid must be uniform, a [`UniformGrid`](@ref Vasilek.Grids.UniformGrid) as
[`grid`](@ref Vasilek.Grids.grid) makes one: the solve takes the grid's
spacing, and a stretched x grid gave a wrong field with no error while it took
the first two points' (16% in the field energy for spacings within ±8% of the
mean). The advection would take one; the field solve would need a different
method. A non-uniform `x` is the field solve's refusal whatever `scheme_x`
is; under one that takes a Courant number it was `OnGrid`'s, which came first.

This used to be a second implementation, which took its wavenumbers from a
float range whose length rounds: on the 8π box 61 of the even `Nx` in 8:512
came out one short and the solve threw on its first call. The verification
runs now exercise the solver the package ships.

## `nlogn`

    nlogn(u)

`-u·log u`, and zero at `u ≤ 0`, for the entropy integrand.

A scalar function rather than an `ifelse` inside the broadcast, because
`ifelse` is an ordinary call and evaluates **both** arguments: written that way
the guard does not guard, and `log` is handed the negative value anyway. That is
not hypothetical here -- `LaxWendroff` and cubic `SemiLagrangian` drive `f` to
-0.093 and -0.105 against a peak of 0.6 on the large-amplitude case of
[The scheme comparison](@ref), and the entropy diagnostic threw `DomainError` on
both until this was split out. That is no round-off leaking below zero: it is
the size of the undershoot, 16% and 18% of the peak, that makes the guard a
statement about the schemes rather than about floating point.

## `OnGrid`

    OnGrid(scheme, grid)

The driver puts each scheme on its grid -- a default `PFC` on the grid, a
default `PFCNonUniform` on its own widths, `OnGrid(PFCNonUniform(Δv; …))`, a
given one on the grid, `OnGrid(scheme_x, grid(x))` -- and hands it a
**displacement**, a length, whatever the scheme's own fourth argument means.
[`OnGrid`](@ref Vasilek.Advection.OnGrid) is a scheme in
`Vasilek.Advection`; it replaces `line_advector`, a closure the driver built for
itself, which took the same arguments and gave the same bits.

`PFCNonUniform` takes a displacement already. Every other scheme takes a Courant
number, which only exists on a uniform grid, so `OnGrid` divides by the spacing
for those -- divides, rather than multiplying by its inverse, which rounds
differently -- and **refuses** a `NonUniformGrid` rather than picking one of its
spacings and being quietly wrong by the ratio between them. Which a scheme takes
is a trait, [`takes`](@ref Vasilek.Advection.takes), and the refusal a method of
the type. That asymmetry is a documented wart of the advection API (see
[normalization.md](normalization.md)); `OnGrid` is where it is absorbed.

`OnGrid` takes a grid or a range, not a vector. A vector of nodes is
classified by `grid` and passed as `OnGrid(scheme, grid(z))`. Until 0.2
`OnGrid` took cell widths: widths that do not increase, a uniform grid's among
them, are refused by `grid` as nodes, and widths that increase, as a graded
grid's may, are nodes to `grid`, and no check tells them from nodes. Passing a
vector straight to `OnGrid` is an `ArgumentError` that names `grid(z)` and
`NonUniformGrid(; widths)`.
On grids of nodes that
`OnGrid` refused at 1e-12, with `scheme_x = Upwind()` on the Landau run of
`test/test_driver.jl`, against the Float64 run on `x`, as fractions of the peak
on Julia 1.13, and in brackets while the spacing was the first difference and
the widths the nodes' cell widths, with `scale` and with the first grid types:

| `x` | `f` | `ε_e` |
|---|---|---|
| `Float32.(x)`, Float64 `f₀` | 8.4e-10 (9.9e-10) | 2.3e-7 (2.1e-7) |
| all Float32 | 6.5e-7 (5.8e-7) | 5.4e-6 (5.3e-6) |
| `1e6 .+ x` | 1.2e-14 (1.1e-12) | 1.3e-12 (7.6e-11) |

The first is the Float32 spacing's own rounding of the Courant number; the last
fell by the rounding of the first difference, which the mean spacing does not
carry.

**A displacement wider than a cell is split** into the fewest equal sub-steps
that fit ([`substeps`](@ref Vasilek.Advection.substeps)), the narrowest cell
bounding them for `PFCNonUniform` -- its own `Δxmin`
([`substep_bound`](@ref Vasilek.Advection.substep_bound)), not the grid's: a
`PFCNonUniform(cell_widths(x))` on a collected uniform `x` has its narrowest
width an ulp under `x[2] − x[1]`, and a sub-step of the grid's spacing crossed
it. `advect!` refuses it whole, and a translation
by `α` is `m` translations by `α/m`. Every call the suite makes through here is
within the bound, and so one call exactly as before, except in the two-stream
runs, where the field drives the velocity sweep: they keep growing after their
fits, into saturation, and the fastest would ask for 217 cells a step by `tmax`.
That moves no measured number, since no fit contains a split step. The
strong-damping run on the notebook's non-uniform grid comes closest otherwise:
its field peaks at 0.9938 on the first step, with `Δt` equal to the narrow
cells' width. It crossed, at 1.0017, while the driver still rescaled `f` by the
trapezoid, 0.79% up at that amplitude.

The uniform-grid schemes are split as well, which `line_advector` did not do.
Within a cell the count is 1 -- `|α| ≤ h` exactly when `α/h` rounds to at most 1
-- and `α/1` is `α`, so every call that ran before takes the same step to the
bit; a call past `c = 1`, which was a `DomainError`, now runs in sub-steps.
Nothing here asks a uniform scheme for more than `c = 0.50`. `SemiLagrangian`,
which has no Courant limit, takes any step whole.

**A step of exactly a cell is a one-cell shift only to within an ulp.** At `|c|
= 1` every flux is its upwind cell's whole value, and a cell takes `f[i] +
(f[i−1] − f[i])`, which rounds unless the two are within a factor of two of each
other, to within an ulp of the larger, and from data that touches a `PFC`'s
bounds it left a cell outside them. `OnGrid(PFCNonUniform(fill(0.1, 6); fmin =
0, fmax = 1))` took `α = 0.2` in two steps of exactly 0.1, and the second
refused the −1.7e-18 the first left in a cell that had held 0. On random lines
of 8 cells of a random uniform width, bounded at their own extrema, a
`PFCNonUniform` step of exactly the width took 1351 of 20000 above them and 974
below; `PFC` at `c = 1` took none out, but `[0.195, 0.694, 0.566, 0.987]` under
`fmax = 0.987` went to `0.9870000000000001`, a rounding tie, which random data
rarely holds and decimal data often does. A few ulps short of a cell it did too,
more rarely: `PFCNonUniform` in 255, 176, 166, 77, 9 and 1 of the 20000 above at
1, 2, 4, 16, 256 and 4096 ulps short, 190 below at one, and none at 2²⁰; `PFC`
in 38, 30, 4 and 1 above at 4, 16, 256 and 4096 ulps short of `c = 1`, and none
at 1, 2 or 2²⁰.

**A checked `PFC` or `PFCNonUniform` clamps what it returns into its bounds**,
and none of those steps leaves them. The clamp is about 1 μs of a 30.6 μs
checked `PFC` step at N = 10000, against 21.9 μs unchecked, the minimum/maximum
pass the rest; `PFCNonUniform` clamps as it copies its accumulator out. For a
while `OnGrid` split those two schemes' steps of exactly a cell in two instead,
which a step a few ulps short still beat, and which smeared the step it caught:
a unit spike under `OnGrid(PFC(fmin = 0, fmax = 1))` at `α = h` came out as
0.219, 0.562, 0.219 rather than shifted. Before that it split every scheme's,
which took `Upwind`, `Godunov` and `LaxWendroff` off their own step at `c = ±1`:
a unit spike under `OnGrid(Upwind())` came out as 0.25, 0.5, 0.25, a Gaussian
0.053 off its shift. Every scheme takes its own step at `c = ±1` here.

**The line is worked in Float64**, its buffer and the scheme's scratch alike,
and rounded into `f` once per step: the driver asks `strang_step!`'s workspace
for `promote_type(Float64, eltype(f))`. The scratch used to take the scheme's
element type, and a Float32 `PFCNonUniform` rounded a Float64 line to Float32 on
every sub-step: on Float32 grids under Float64 `f`, every value of `f` was a
Float32 one after the first step, and the mass drifted 3.3e-8 over 100 steps of
a Landau run where the Float64 one holds 4e-16.

## The step

`vlasov_poisson` takes each step with
[`strang_step!`](@ref Vasilek.StrangSplitting.strang_step!) on `f[x, v]`, whose
columns are the x lines; the kick runs over the transposed copy that the step's
workspace keeps, so every line either sweep reads is contiguous. The driver used
to step `g = f'`, an adjoint, through `make_time_step_2d!`, and the x sweep read
strided views of `f`'s rows. On a line of 64 cells, measured on Julia 1.13 when
that changed, a strided line cost `Upwind` 57 ns against 15 contiguous, and
`PFC` and `PFCNonUniform`, whose limiters take most of the step, 620 ns against
550 and 700 against 650. The arithmetic is the same, so the numbers are too, to
the bit. (The two kernels' own costs are measured again under "The default
schemes" below.)

The field is solved from the transposed state, `f[v, x]` after the first half
step, which is the layout the density was always summed over. The collisions
are a [`Collide`](@ref Vasilek.StrangSplitting.Collide) hook on either side of
the kick. After the step `f` is transposed back to `f[v, x]`, a third transpose
per step, so that the energies and the invariants are summed in the order they
always were: summed over `f[x, v]` the same terms round differently, and the
bits of `ε`, `mass` and `l2` move. Folding the last half step into that
transpose is left for later.

**A step allocates nothing.** `vlasov_poisson` is `setup`, which checks the
arguments and allocates every buffer the run uses, then `step!` and `record!`
for each step, and the time loop sits behind a function barrier, since what
`setup` returns has types that depend on the keywords' values. The state is
`f` twice, as `f[v, x]` for the sums and `f[x, v]` for the step, with the x
displacements, one scratch matrix the size of `f` that the density and the
diagnostics take in turn, the quadrature weights `Δv .* Δx'` and the
splitting's workspace. The field solve is a value, the `cv` that `strang_step!`
calls, owning the density, the charge, the field and the kick's displacements;
only its `Δt` changes, once a step. The step used to allocate 84 KiB at
64 × 161, more than `f`'s 80.5 KiB: the density was `sum(ft .* Δv, dims = 1)`, a
temporary the size of `f`, and `v .* Δt`, `nₖ - nᵢ` and `e .* Δt` a line each.

The density is summed by `sum!` into `nₖ` seen as a `1 × Nx` matrix, after
`tmp .= ft .* Δv` into the scratch. `sum!` sums each column in the order
`sum(…, dims = 1)` does, pairwise, and gives the same bits on every shape
tried, on Julia 1.10 and 1.13. A loop down the column, or `Δv` against `ft` as
a matrix-vector product, adds the same terms in another order and moves the
last bits of the field, and through it every history; so does summing over
`f[x, v]`, which is why the sums stay on `f[v, x]`. Every Float64 result is
the same to the bit as before, and `test/test_allocations.jl` measures a step at
the 80 bytes the histories grow by. The kinetic energy is summed over
`f*(v*v)*wt` rather than `f*v^2*wt`, the same bits: on Julia 1.10 under
`--check-bounds=yes` the literal power boxed a value every step.

## `vlasov_poisson`

    vlasov_poisson(x, v, f₀, t; scheme_x, scheme_v, invariants = false, modes = (),
                   nᵢ = nothing, renormalize = nᵢ === nothing, collisions = nothing)

Strang-split Vlasov–Poisson on a static grid, and Vlasov--Poisson--BGK when
`collisions` is a collision operator.

Returns a NamedTuple with `ε_e` (electric energy) and `ε` (total energy)
histories. With `invariants = true` it also returns the `mass`, `momentum`,
`l2` and `entropy` histories -- the conserved quantities that are *not* the
energy, and that nothing asserted until now. `modes = (k₁, k₂, …)` adds
`E_modes`, an `Nt × length(modes)` matrix of complex field amplitudes from
[`mode_amplitude`](@ref), which is what separates a mode from its harmonics
where `ε_e` cannot.

**Row `k` of `E_modes`, `ε_e` and `ε` is sampled at `t[k] + Δt/2`, not `t[k]`;
row `k` of `mass`, `momentum`, `l2`, `entropy`, `fmin` and `fmax` at the end of
step `k`, `t[k+1]`.** None is sampled at `t[1]`, and the last row of each is
a copy of the one before.
The field is solved inside the step, after Strang's first `x` half-step, and
recorded from there. A rate or a frequency cannot see a constant time offset;
a *phase* can, and does: removing a Doppler factor `exp(-ikut)` at `t[k]` leaves
`k·u·Δt/2` behind on every sample, which the Galilean test in
`test_verification.jl` once reported as the grid's own non-invariance.

**The invariants and the energies use the cell-width sums `Σ f ΔvΔx` and
`Σ e² Δx`, not `integrate`.** That is the quadrature the schemes actually
conserve: `PFC` is a flux form, so what leaves one cell enters its neighbour and
the full-weight sum is preserved exactly. The trapezoid halves the two endpoint
weights, which no flux conservation law protects, and measuring with it reports a
drift that belongs to the quadrature rather than to the scheme: on the Landau
run, eleven orders of magnitude of it (see [Invariants](@ref) on the
verification page).

The energies kept the trapezoid longer, on the grounds that the tolerances they
meet are half a percent. For a standing wave that does little harm: the field
`∝ sin kx` has a node on the seam, `x = L ≡ 0`, where the trapezoid's two
half-weighted end points sit. A travelling wave crosses the seam, and the
trapezoid books its passage as energy, first order in Δx: on the bump-on-tail
instability the x half-steps alone, which cannot change the kinetic energy,
moved the trapezoid's by up to 3.9e-4 of it per half-step. The Galilean test's
boosted mode travels too. Both are measured on the verification page, under
[Invariants](@ref) and [The Doppler shift](@ref).

**The kinetic energy in `ε` is centred on the kick.** It is summed after the
step, the field was solved before the kick, and the x half-steps in between
leave `Σ f v² ΔvΔx` alone -- by 2.4e-16 of it per half-step at worst, over the
bump-on-tail run -- so the kick is the only change, and the kinetic energy at
`t[k] + Δt/2` is the mean of its two sides. Summed after the kick, as it was, `ε`
counted half the kick's work early: an error first order in Δt that oscillates
with the power the field exchanges with the particles. On the plasma oscillation
the energy test runs, that alone swung `ε` within each plasma period by eighteen
times what it swings centred (see [Plasma oscillation frequency and
energy](@ref) on the verification page).

**The ions are a fixed background**, a Maxwellian's density on the grid unless
`nᵢ` gives a profile over `x`. Without `nᵢ`, `f` is rescaled on entry so that the
two integrate to the same charge; with it, `f` is taken as it comes; and
`renormalize` overrides either. A caller that passes `nᵢ` is handing over the
ions it means, matched to `f` or deliberately not, and the driver keeps them.

**The charges are the cell-width sums too**, `Σ f ΔvΔx` and `Σ nᵢ Δx`, and the
default `nᵢ` is the Maxwellian's `Σ M Δv`, the same sum over `v` the field is
solved from. They were the trapezoid, which on the periodic grid weights the two
end points by half. That is exact for proportional profiles only, and
`M(v)(1 + α cos kx)` is not one: for it the trapezoid's rescaling was
`≈ 1 + α/(Nx − 1)`, 7.9e-3 at α = 0.5 on 64 cells, and `ωₚ²` with it, where the
sums give 1 to round-off. It also rescaled again on every restart, where the
flux form has kept `Σ f ΔvΔx` and the sums find nothing to do. On the matched
pair of the verification harness's `bgk_equilibrium` it was 1 − 1.9e-3 and
doubled the equilibrium's drift; it is now 1 to 3.8e-15 there as well.

## The default schemes

`scheme_x` and `scheme_v` default to `PFC` on a uniform grid and to
`PFCNonUniform` on a non-uniform one. They are arguments so that the same driver
can measure what the physics costs under a *different* scheme, which is what
`verification/scheme-comparison.jl` does, and so that a refinement study can
hold the scheme fixed while moving the grid.

Before the grid types, both defaulted to `PFCNonUniform`, which the verification
notebooks had used. On a uniform grid it is `PFC` -- its widths equal, its limiter
coefficient 2 to the bit -- carrying the widths through every flux: the same
step to one or two ulps, and slower. Measured on the cloud host of this change,
Julia 1.13, the minimum over batches of the median time of one `advect!` of a
contiguous line, and of a step of `vlasov_poisson` with the defaults on a
Landau run over `[−6, 6]`:

| | `PFC` | `PFCNonUniform` | |
|---|---|---|---|
| line of 64 cells | 241 ns | 737 ns | 3.1× |
| line of 1000 | 2.2 μs | 10.3 μs | 4.6× |
| line of 10⁴ | 22.7 μs | 102 μs | 4.5× |
| step at 64 × 81 | 202 μs | 241 μs | 1.19× |
| step at 128 × 161 | 805 μs | 1107 μs | 1.37× |
| step at 512 × 161 | 4.26 ms | 8.65 ms | 2.03× |

`benchmark/results.json`, taken on the development machine, has the kernels
2.1 times apart at 100 to 10⁴ cells. Every run with a default on a uniform grid
moved at round-off for it: in Float64 at most 8.3e-16 of the peak in `f` and
1.1e-14 of the largest `ε_e` over 20 steps on the 32 × 41 Landau grid of
`test/test_driver.jl`, with the defaults alone and beside given schemes. The
difference grows with the run: over 400 steps of Landau runs at 5% and 50% on
64 × 81 and 64 × 129 it reached 3.2e-15 of the peak with the defaults and
1.6e-14 beside a given linear `SemiLagrangian`. A default given by hand as
`f -> PFC(fmin = 0, fmax = maximum(f))`, with `fmax = Inf` under `collisions`,
is the default to the bit on a Float64 grid. On a Float32 grid the default
promotes the spacing to Float64, and the hand-built equivalent is
`f -> OnGrid(PFC(fmin = 0, fmax = maximum(f)),
Float64(spacing(grid(z))), length(z))` for each grid `z`: a bare `PFC` on the
original Float32 grid keeps its spacing, and in the Float32 example of
`test/test_driver.jl` it takes three substeps where the default takes four.

**Either may also be a function of the initial `f` that returns a scheme**, as
in `f -> PFC(fmin = 0.0, fmax = maximum(f))`, and is called with the `f` the run
actually starts from. That is the only way for a caller to bound a scheme by
that distribution: the driver rescales what it is handed before it runs, to the
ions' charge, so a bound taken from `f₀` beforehand sits below the maximum of
any `f` it scales up and trips `PFC`'s own check on the first call.

**The defaults' bounds are those of `f` on entry: 0 and its maximum.** By
Liouville's theorem the exact solution keeps both, and PFC's limiter exists to
keep a run between the bounds it is given, so they belong to the run rather than
to the driver. They were the constant 1, which nothing chose and `PFCNonUniform`
did not then check. Above it the limiter's `2(fmax − f)` goes negative and the
scheme corrupted the run without a word: an equilibrium whose trapped population
peaks above 1 was taken far from itself with the bound at 1, a run the scheme
now refuses on its first call (see [The BGK equilibrium](@ref) on the
verification page). Below it, where every run until then sat, the bound never
engaged at all.

Tight, it does engage, at the maximum, and that has a measured price: the limiter
clips the reconstruction in the peak cell, and the α = 0.05 round trip in
`test_verification.jl` converges at second order where it converged at third
(see [Reversibility](@ref) on the verification page). Elsewhere the numbers
moved little and are updated where they are quoted. No run leaves its bound: the
`fmax` history of a Landau, a strong Landau, a two-stream and an equilibrium run
tops out exactly at it, or below, to the last bit. `PFCNonUniform` now checks
every call it takes, sub-steps included, and none of them is out of bounds -- the
two-stream runs
carried past their velocity Courant limits into saturation among them, since
[`OnGrid`](@ref Vasilek.Advection.OnGrid) splits every step that would cross a cell.

**`collisions` puts a collision operator in the step**, applied to every velocity
line for half a step on either side of the kick:

    X(Δt/2) · C(Δt/2) K(Δt) C(Δt/2) · X(Δt/2)

The v-sweep is where a column of `f` is a velocity line at fixed `x`, which is
all a collision operator acts on, and the composition stays symmetric, so the
step stays second order. `BGK` conserves each line's density, momentum and
energy, so the field solved before the kick is still the field after the first
half-collision, and the kinetic energy is still moved by the kick alone -- the
centring above holds as it stands.

**A scheme given for one direction while the other is left to its default has to
keep `f` inside those bounds, or the call is refused**, with an `ArgumentError`,
before the first step. Without that check the default refused such a call later,
mid-run: it stops the run at the first line handed to it outside its bounds by
more than round-off, and a scheme that does not keep them hands it one soon
enough. At 50% amplitude on one wavelength of `k = 0.5`, 64 × 121 cells over ±6
(the case in `test_driver.jl`), `LaxWendroff` in `v` took `f` to −1.9e-9 on the
16th step and the cubic `SemiLagrangian` to −7.0e-10 on the 21st.
[`keeps_bounds`](@ref) decides. It passes the schemes that keep their data
between its own extrema -- `Upwind`, `Godunov` with a constant reconstruction or
a limiter, the linear `SemiLagrangian` -- and a `PFC` or `PFCNonUniform` bounded
inside `[0, maximum(f)]`, as `f -> PFC(fmin = 0.0, fmax = maximum(f))` is. It
refuses `LaxWendroff`, `Godunov(PiecewiseLinear())` without a limiter, the
quadratic and cubic `SemiLagrangian`, a `PFC` bounded wider, and a scheme of any
other type. Given both schemes, the driver checks neither: the same scheme for
both, as `verification/scheme-comparison.jl` passes them, or for the other
direction a `PFCNonUniform` with bounds both sweeps keep -- `fmin = -Inf, fmax =
Inf` for none, which is PFC's reconstruction with nothing to limit it.

*Superseded for the upper bound:* with `collisions` the defaults no longer carry
`maximum(f)` as an upper bound, so the `DomainError`s described next no longer
occur from the defaults; they are kept as the reason for dropping it.

The check was about the advection alone. `collisions` can take `f` past
`maximum(f)` by themselves, since BGK relaxes a line towards a Maxwellian whose
peak may sit above the line's own, and the default's upper bound then stops the
run mid-way whatever scheme was given, or none. With `Godunov(PiecewiseLinear(),
Superbee())` in `v`, which passes the check, and `BGK(1.0)` on the 50% case
above, the default stops the run on the 2nd step, `f` at 5.4e-8 of `maximum(f)`
above it (a run that nothing stopped would climb to 3.3e-7). With both defaults
and `BGK(0.1)`, a line flat over |v| < 2 is stopped on the 1st step at 0.4165
against a bound of 0.3846, 8.3% above. Both are a `DomainError` from inside the
step, as before this check.

Lifting the bound moved the collisional numbers slightly, though it had ended
none of those runs: tight, it clipped the reconstruction in the peak cell. At
ν = 0.1, 0.3 and 1, γ against the root on the grid's field went from +0.37%,
+0.48%, +0.75% to +0.37%, +0.49%, +0.76% (γ by 3e-5 at most); the heat mode
from 0.43383 to 0.43377 against the root's 0.43369; `PartialBGK{(:n, :u)}`'s ω
from +0.04% to −0.10% of its own root. The energy holds better: at ν = 1 it
drifts 8.0e-9 on ±8, where it drifted 1.4e-7, and 8.0e-8 on ±4, where it
drifted 2.1e-7. The sampled Maxwellian on ±4, which the bound stopped on the
first step and `verification/collisional-damping.jl` ran with 50% of headroom,
now runs under the defaults and cools by the same −5.3%.

That refuses calls that ran. At 1% on ±4, where `f` comes no nearer 0 than
1.3e-4, `LaxWendroff` and the cubic spline stay inside the bounds in either
direction, to the end of a run. That was the problem's doing rather than the
call's -- at 50% the same calls in `v` stop on steps 16 and 21 -- and a check
made before the run sees only the call. The two ways of letting them all run
were measured and are worse. A default that does not check its bounds keeps a
limiter that data outside them turns inside out: with `LaxWendroff` in `v`, `f`
ends 16% of the peak away from where the same run ends with no bounds at all,
at a minimum of −0.041 against −0.104 -- corrupted, and looking the better for
it. A default that drops its bounds runs, but it is not the scheme documented
here, and it changes what a call that ran measures: `scheme_x = LaxWendroff()`
at 1% reads γ 0.156% above the root with the default `v` bounded, and 0.289%
with its bounds dropped.

**The widths follow the data, and the defaults work in Float64 at least.** The
cell widths take `promote_type` of `f₀`'s float type and the two grids', so a
Float32 or Rational grid under Float64 `f` sums in Float64, and the defaults
are built in at least Float64 whatever the widths. Both were once the grid's
own, and each stopped runs. A Float32 x grid under Float64 `f` built a Float32
default whose `fmax = maximum(f)` rounded below the peak half the time, a
`DomainError` on the first step; the other half its Float32 accumulator
rounded the peak up past the v default's exact bound. 45 of 54 realistic
profiles stopped. With everything in Float32, a two-stream's flux sum at a
moving peak landed an ulp above the default's `fmax` in 208 of 540 runs,
mostly on the first step: `(hi + in) - out` with `in = out` is not `hi` in
Float32. A Rational v grid gave Rational widths, which no `PFCNonUniform`
takes. A Float32 problem still has Float32 widths and Float32 `f`; its defaults
compute in Float64 and round into the line once, as they did before the widths
kept the grid's type.

**The run is in the data's type, `T = float(eltype(f₀))`, but for its lines.**
The field and every history are `T`, and `E_modes` is `Complex{T}`; the
density, the ions and the charge are in the cell widths' type, `T` or a grid's
wider one. They followed the grids and the times: under Float32 `f` the
default ions, and the charge with them, were Float64, the field was Float64 on
a Float64 grid, `E_modes` was always `ComplexF64`, and the histories were
`similar(t)`, Float64 for Float32 data stepped through Float64 times. The
lines are the exception, still worked in Float64 under Float32 data and
rounded into `f` once a step. The rounding that once stopped
Float32 runs is gone from a constant line, now that `PFCNonUniform` takes the
difference of its fluxes, but not from the edge of a plateau: worked in
Float32, a plateau with smooth sides over |v| < 2 and an edge down to 0
stopped with a `DomainError` in 13 of 24 runs of 40 steps, each on a cell
rounded to −1.0e-45, one subnormal below the defaults' `fmin = 0`. Worked in
Float64, none of 240 runs over five profiles, with and without `BGK`,
stopped. A checked call now takes such a subnormal for round-off and clamps it;
the lines stay in Float64 for their precision, and for the mass, of which a
clamp cuts an ulp of the line's type where it acts. The all-Float32 Landau run of
`test_driver.jl` matches the Float64 one to 7.0e-7 of the peak in `f` and
1.1e-5 in `ε_e` on Julia 1.13, 9.1e-7 and 4.2e-6 on 1.10; 7.7e-7 and
6.9e-6, and 1.2e-6 and 3.3e-6, while the widths were the nodes' cell widths.

The density is the exception the other way. Float32 data on Float64 grids
sums `Σ f Δv` in Float64 and cancels it against Float64 ions, as
`sum(ft .* Δv, dims = 1)` always did: the charge of a Landau run is a
difference of two numbers near 1, and rounding the sum and the ions to Float32
first loses as many digits as the perturbation is small. Summed and cancelled
in Float32, a Float32 Landau run (`Nx = 64`, `Nv = 128`, a 1% perturbation, to
`t = 20`) put `ε_e` 1.2e-5 of its peak from the Float64 run's and the mode
amplitude 3.0e-5, where they had been 8.6e-7 and 1.8e-6; summed in Float64,
they are 9.0e-7 and 2.0e-6. The cost is a Float64 matrix the size of `f` for
the products `f Δv`, held by the field solve beside the Float32 scratch.

### `keeps_bounds`

A `PFC` or `PFCNonUniform` is compared in its own element type, `[lo, hi]`
rounded outward as its constructor rounds the bounds it is given: a partner
built on a Float32 grid with `fmax = maximum(f)` of Float64 data has its `fmax`
one Float32 rounding above the default's, and was refused as unbounded.

Measured over 10080 runs of 20 steps on rough data in `[0, 1]` -- uniform
random, a quarter of it zeroed, a step down to 1e-9, spikes on a floor of
1e-300, a Maxwellian -- at twelve Courant numbers across `[-1, 1]`, every scheme
on the same data. Those it accepts never took the data below 0, and its maximum
moved by round-off alone: 7.3e-16 of it at worst for `Godunov`, in 7.5% of the
runs, and 6.7e-16 for `PFC` bounded at the data's own maximum, which is the
default's case. Those it refuses took the data below 0 in 62% to 64% of the
runs, by up to 0.33 of its maximum, and above the maximum in 29% to 45%, by up
to 0.24; a `PFC` bounded at 1.5 times the maximum took it above in 27%, by up
to 0.115.

**The default takes the round-off a scheme given beside it leaves past its
bounds**, `[0, maximum(f)]`, and refuses a line further out
([`_check_bounds`](@ref Vasilek.Advection._check_bounds)). It refused the line
such a scheme left an ulp above, and the run stopped, which the measurement
above did not show. `Godunov` added a cell's inflow and subtracted its outflow
in turn, the source of its 7.3e-16: from a constant line of 16 cells at 1/√(2π)
it left the line an ulp up at 492 of 2001 Courant numbers across `[-1, 1]`, 346
at 0.2631… and 214 at 0.7, and a waterbag uniform in x stopped on its first step
under any `Godunov` in x. It now takes the difference of its two fluxes, as
`PFC` does, and keeps a constant line to the bit; the constant reconstruction
takes it factored, `|c|(f[i−1] − f[i])`, and is `Upwind` to the bit. On the five
kinds of data above, scaled to a maximum that is not a power of two (a maximum
of 1 no rounding passes), `Godunov` took the maximum up in 577 of 10080 runs, by
up to 10 ulps and in 134 by more than two; now in 14, by one ulp, all at `|c| =
1` and the same 14 as `Upwind` and `PFC`. The linear `SemiLagrangian` is left as
it is, Interpolations' linear spline to the bit: it lifts a constant line at
1/√(2π) an ulp at 425 of the 2001 Courant numbers, and a waterbag with its own
ions stopped on that ulp too; the default takes it.

And the round-off builds up, past any fixed margin, where a plateau at a line's
maximum meets values just below it. On lines of 8 to 32 cells, half at the
maximum and the rest up to 1e-12, 1e-9 or 1e-6 of it below, after 20 steps at a
random Courant number, `Godunov` with `VanLeer` had passed it by more than two
ulps in 13, 14 and 13 of 3000 runs, by up to 8, and with `Superbee` in 25, 21
and 10, by up to 11; before the change 168, 70 and 44, and 197, 101 and 57, by
up to 15. Over 200 steps, the peak of each run passed two ulps in 44 of 6000
runs with `VanLeer`, by up to 50, and in 66 with `Superbee`, by up to 90. The
constant reconstruction, `Upwind` and the linear `SemiLagrangian` never did. In
a run it builds no further than a call or two: every sweep of the default
returns its lines inside its bounds, clamped as `PFC` clamps what it returns, so
what the default is handed is what the given scheme's last sweep or two left.
Within a call it builds over the sub-steps `OnGrid` takes: on such lines,
clamped after each of 10 calls, the most a call left above the maximum was an
ulp per sub-step, with `VanLeer` 2, 4, 8, 9, 24 and 107 ulps in 2, 4, 8, 16, 64
and 256 sub-steps and with `Superbee` 2, 4, 7, 13, 35 and 111. `Upwind`, the
constant reconstruction and the linear `SemiLagrangian` left an ulp at most,
whatever the count, above the maximum or below 0.

The default takes round-off and no more
([`_roundoff`](@ref Vasilek.Advection._roundoff)): 1024 ulps of the line's type,
2.3e-13 for Float64, about four for each of 256 sub-steps, at the scale of the
cell past the bound, its two neighbours either side and the bound, the values a
stencil rounded to get there. Over more sub-steps the excess grew more slowly,
to 197 ulps at 1024, and over 4096 or more none was left: the line has smoothed
below the bound. The scale is local: while the far bound counted, a loose
`fmax = 1e300` took `-5` past `fmin = 0`, and while the line's own peak did, a
real undershoot of a cell beside zeros passed for round-off. None of the schemes
`keeps_bounds` takes went below 0 from data that was not: in 20000 lines each,
zeros with a rough block, stepped once at Courant numbers drawn uniformly
and within ulps of ±1 and through `OnGrid` calls of up to 64 sub-steps, none
did, so a partner leaves no negative ulp in a line of zeros for the other
direction to refuse. A line of a type coarser than Float64 is taken only inside
its bounds, as before: limited `Godunov` left a Float32 line 9 ulps over its
maximum and a Float16 one 18 within 64 sub-steps, so no count of ulps told
round-off from data outside, and four took a Float16 line 0.3% below 0. The
driver's lines are Float64 at least. A line further out is
a `DomainError`, as it was: `LaxWendroff`'s 10% over a pulse is, and so is NaN.
`f₀` itself is checked exactly, before the first step: within round-off a
negative `f₀` would be taken and clamped to 0 unreported. A line inside its
bounds pays nothing more than the comparisons it always made, and one taken is
cut back into them by the clamp on the way out. The clamp cuts mass where it
acts, but acts only while a plateau at the bound meets data just below it: on
the rows below, over 10000 steps of five runs each with no scheme given and with
`Superbee` in x, it cut six cells at most, all in the first 12 steps, 3.3e-16
of `f` in all. The mass moved by 4.3e-15 at most with no scheme given, either
way, and by 4.5e-15 with `checked = false`: the schemes' own round-off. With no
scheme given `f` stays inside them;
beside one, the step can end on the given scheme's sweep, and `f` is then as it
left it, a linear `SemiLagrangian` x sweep of a waterbag with its own ions an
ulp above. A `PFC` given is a checked one too, and takes its own previous
sub-step's ulp: one taking a step of exactly two cells stopped on its second
sub-step. One whose bounds do not hold `f₀` is refused before the first step,
where it stopped on the first. It is held to `f₀` renormalized to round-off at
the scale of each bound itself, not at the local scale its own call takes: with
both schemes given such PFCs took -1e-14 in `f₀` beside 0.4 for round-off and
returned 0, and a bound at 0 now holds `f₀` exactly; held to it exactly
everywhere, one bounded at `maximum(f₀)` was refused in 2 of 40 Landau runs for
the ulp the renormalization added. Its own bounds bound the default too:
`keeps_bounds` takes them rounded outward in the scheme's precision, and a
Float32 one at `maximum(f)` rounded up let a line out to it, 4e7 Float64 ulps
past `maximum(f)` on rows dipping 1e-3 below their plateau, which the default
refused while it kept `maximum(f)`. A Float32 one bounded at 1/√(2π) rounded up,
which `keeps_bounds` takes in its own precision, stopped all of 40 runs to `t =
20` on the rows that differ from each other, below, on the ulps the default
refused; none stops now.

For a while the driver clamped the given scheme's lines into the default's
bounds instead, a wrapper around the scheme with a hook in the Strang sweep: the
refusal stayed in the checked `PFC`, which a given `PFC` still met between its
own sub-steps, and the default's own ulp, below, still stopped runs with no
scheme given. The default keeps `maximum(f)` itself beside a scheme without
bounds of its own, its limiter as with no scheme given: for a while it was
bounded two ulps above beside a given scheme instead, which let its limiter take
a line up there, in 2406 of 20000 single steps on random lines peaking at their
bound against 1 bounded at the peak, and the two ulps had to be taken in the
lines' type, not the widths', BigFloat on a BigFloat grid; its round-off is
taken in the lines' type. Beside a given `PFC` bounded above `maximum(f)` it
takes that bound, the partner's limiter's own, a trade: the partner takes a line
up there itself, and a default limiter held below it would be handed data past
its bound, which the limiter does not clip but corrupts. On the rows dipping
1e-3 beside a Float32 `PFC` bounded 2.0e8 ulps above `maximum(f)`, the run to
`t = 20` went 3.9e7 ulps above it, 5.4e-9 of it, as far as the partner's own
sweep took it while the default stopped at `maximum(f)`.

On the README's grid to `t = 20`, waterbags flat or perturbed in x by 1e-12 to
5%, Landau at 1% and 50%, a two-stream case and Maxwellians capped at 0.2 to
0.38, each partnered by `Upwind`, the three `Godunov` `keeps_bounds` takes or
the linear `SemiLagrangian` (most of the capped ones by the last three alone),
in x or in v, with the default ions and with their own: 40 of 380 runs stopped
with a `DomainError`, and none does now. None of the first 200 stops to `t = 60`
either.

No driver run reached the excess a limiter builds, though. The runs that stopped
on such data stopped on the default's own rounding, then a `PFCNonUniform`, bounded at
the plateau left a cell an ulp above it, and its next call refused the line.
Rows of 32 cells, half at 1/√(2π) and the rest up to 1e-12 or 1e-9 below it, the
same at every |v| ≤ 3, with their own ions, to `t = 40` at steps of 0.1 and
0.25: with no scheme given, 101 of 400 runs stopped, and with `Godunov`
(`VanLeer`, `Superbee`) or `Upwind` given in x, none. Rows that differ from each
other, the rest up to 1e-12 below, to `t = 30` at steps of 0.37: with no scheme
given all 150 stopped, and with `Superbee` or `Upwind` given in v the default in
x stopped 142 of them, the same for either. Now that a checked one clamps what
it returns and takes the round-off it is handed, none of the 400 stops and none
of the 150, with no scheme given or with any of these, and none with `PFC` the
default on these grids, taken again when it became one.
