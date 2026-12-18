# Normalization conventions

Every quantity in this package is dimensionless. The conventions were once
recorded only in the prose of the verification notebooks, since replaced by the
studies in `verification/` — and the `PoissonFourier1D` bug that returned a
field too large by `1/Δx²` came directly from that gap: the module and the
notebooks disagreed about what a wavenumber meant, and nothing said which was
right.

## Base units

For the 1D1V electrostatic problem, with `Nₑ` the equilibrium electron density,
`m` and `e` the electron mass and elementary charge:

| quantity | normalized to | symbol |
|---|---|---|
| time | inverse plasma frequency | `ωₚ⁻¹`, where `ωₚ² = 4πe²Nₑ/m` |
| velocity | thermal velocity | `v_th` |
| length | `v_th/ωₚ` | the Debye length |
| density | `Nₑ` | |
| electric field | `m ωₚ v_th / e` | |
| distribution function | `Nₑ/v_th` | |

With those, the Vlasov–Poisson system is

```
∂f/∂t + v ∂f/∂x + E ∂f/∂v = 0
∂E/∂x = nₑ - nᵢ,       nₑ = ∫ f dv
```

`E` here is the force on an electron per unit mass — minus the physical field,
whose Gauss's law is `∂E/∂x = nᵢ - nₑ` — and it is what every Poisson call in
the package and the verification runs computes, from `nₑ - nᵢ`. The transverse
section below uses the same field: `∂p/∂t = +E`. The second line read
`nᵢ - nₑ` until the equilibrium test in `test_verification.jl` built its ions
from it: under the code's sign those ions hold a field exactly opposite to the
equilibrium's, and the run leaves the state it was meant to keep (see
[The BGK equilibrium](@ref) on the verification page). Taken literally, with the
`+E` above, that sign makes electrons attract one another.

The total energy is `∬ f v²/2 dv dx + ∫ E²/2 dx`. What the driver and the
verification runs report, as `ε` and `ε_e`, is **twice** that, the cell-width
sums

```
ε = Σ f v² Δv Δx + Σ E² Δx,     ε_e = Σ E² Δx
```

which changes no ratio, drift or rate quoted anywhere, but does double every
absolute energy on a plot.

For the electromagnetic case (`wakefield.jl`) time and length are normalized to
the laser frequency and `c/ω₀` instead, and the field to `m c ω₀ / e`, so that
the dimensionless laser amplitude is `a₀`.

## Wavenumbers

**`PoissonFourier1D` takes a physical wavenumber**, `k = 2πm/L` with `L = NΔx`,
not a per-sample one. This is the distinction that produced the bug:
`rfftfreq(n)` returns cycles per *sample*, so `Δx` has to be supplied as the
sampling rate — `rfftfreq(n, 1/Δx)` — or it never enters the spectrum at all
while the φ→E difference divides by it once.

The scheme satisfies an exact discrete identity on a grid mode, which the test
asserts to machine precision rather than to a tolerance:

```
E_num[i] == (sin(kΔx)/(kΔx)) · E_exact[x_i]
```

The `sinc` factor is the centred difference; the DFT contributes nothing
further, being exact on grid modes.

## The advection argument

`advect!(dest, src, scheme, c, ws)` takes, as its fourth argument:

* the **Courant number** `vΔt/Δx` for the uniform-grid schemes;
* the **displacement** `vΔt`, a length, for `PFCNonUniform`.

A non-uniform grid has no single Courant number to quote, so there is no
common dimensionless form. This is a wart; it is documented rather than hidden.

Both are bounded, and `advect!` refuses a step past the bound with a
`DomainError`: `|c| ≤ 1` for every uniform-grid scheme but `SemiLagrangian`,
which has no Courant limit, and `|vΔt| ≤ minimum(Δx)` for `PFCNonUniform` -- the
narrowest cell, because every cell gives up its outgoing flux alone.

[`OnGrid`](@ref Vasilek.Advection.OnGrid) removes the wart for a caller who has a
grid: `OnGrid(scheme, grid)` is the scheme on a grid -- a `UniformGrid` or a
`NonUniformGrid` of [`Vasilek.Grids`](@ref Vasilek.Grids), or a range -- and its
fourth argument is the displacement `vΔt` whatever the
scheme takes. A vector of nodes is classified first and passed as
`OnGrid(scheme, grid(z))`. It divides by the spacing for a scheme that takes a Courant
number, refuses one on a non-uniform grid, and splits a step past the bound
into the fewest equal sub-steps that fit; `OnGrid(scheme, h, n)` is the uniform
grid of `n` cells of `h`. `vlasov_poisson` puts both its schemes on their grids
this way, and the verification harness its echo kick. A bare scheme keeps its
own argument.

```julia
using Vasilek.Grids: grid
x  = collect(Δx .* (1:64))
og = OnGrid(Upwind(), grid(x))                              # or OnGrid(Upwind(), Δx, 64)
line = exp.(-(x .- 3.2).^2)
advect!(similar(line), line, og, 0.25Δx, workspace(og, 64)) ==
    advect!(similar(line), line, Upwind(), 0.25)            # true
advect!(similar(line), line, og, 2.5Δx, workspace(og, 64))  # three steps of c = 0.8333…
```

## Currents in the FDTD solver

`FDTD1D.advance!` adds its current argument **straight into the field**:

```
e[i] += j[i]        # an excerpt of FDTD1D._update_e!, not an example
```

so the caller owes it the time step. The argument is `-J Δt`, not `J`. Getting
this wrong is not subtle in its consequences — the wakefield example reached a
peak field of `1.0e22` against a source amplitude of `1.0` before it was
corrected.

Sign convention, taken from the longitudinal direction that the
plasma-oscillation study verifies against Bohm–Gross:

```
∂p/∂t = +E        ∂E/∂t = -n·p
```

Together these give an oscillation. Flipping either gives exponential growth —
measured, in `test/test_em_plasma.jl`: the same transverse mode that stays at
its initial amplitude with the sign above reaches `4.8e134` in four thousand
steps with the current reversed.

## The transverse wave on the grid

Coupling that current to the Yee update — which is what `transverse_step!` in
the verification harness does, and what `wakefield` calls — gives a plane wave
whose frequency is **not** `ω² = ωₚ² + k²` but

```
(2/Δt)²·sin²(ωΔt/2) = (2/Δx)²·sin²(kΔx/2) + n
```

exactly. `em_omega` in the harness is that relation and
`test/test_em_plasma.jl` asserts it to 3.2e-4 across two densities, three
Courant numbers and four wavenumbers.

The plasma enters only through `nΔt²/4`, so at a small Courant number the error
is the spatial term, and it is not decorative: at ten cells per vacuum
wavelength the group velocity this relation gives the carrier is several
percent below `√(1-n)`, and a pulse travels at the discrete group velocity
averaged over its spectrum. The pulse therefore arrives late and drives a wake
whose phase velocity is wrong by about as much as the pulse's speed, and whose
`γ_φ = 1/√(1 − v_φ²)` is wrong by far more (see [The laser wakefield](@ref) on
the verification page). Twenty cells per wavelength brings the pulse within a
few percent of `√(1-n)`, which still leaves `γ_φ` well off; where `γ_φ` matters,
resolve further, or read the speed the run has off `vg_pulse` in the harness,
which averages `vg_discrete` over the pulse's spectrum, rather than off the
continuum formula.

The frequency of the longitudinal oscillation is asserted rather than
asserted-about: `test/test_verification.jl` holds it to the Bohm–Gross
`√(1 + 3k²)` closely enough to tell it from the cold `ωₚ = 1`, so the thermal
correction is resolved rather than merely tolerated (see
[Plasma oscillation frequency and energy](@ref) on the verification page).

## The relativistic Vlasov–Maxwell solver

[`VlasovMaxwell`](@ref Vasilek.VlasovMaxwell1D1P.VlasovMaxwell) keeps the
laser's units: time `1/ω₀`, length `c/ω₀`, every field `mₑcω₀/e` (so that the
vector potential `a = eA_y/(mₑc)` is the laser's dimensionless amplitude),
densities `n_c = mₑω₀²/(4πe²)`. A species of charge `q` (in `e`, −1 for
electrons) and mass `m` (in `mₑ`) has its momentum in its own `mc`, its
distribution in `n_c` per that unit, and its transverse momentum fixed by the
canonical one, zero ahead of the pulse:

```
p⊥ = −(q/m) a,     γ = √(1 + p² + (q/m)²a²),     dp/dt = (q/m) Eₓ − ∂γ/∂x
```

Unlike the electrostatic driver's, `Eₓ` here is the physical field, with
`∂Eₓ/∂x = Σ q n` and `∂Eₓ/∂t = −Σ q ∫ f v dp`, and the energy is not doubled:
the field's is `(E² + B²)/2` per unit length, a species' kinetic `m Σ f (γ − 1)`,
both in `n_c mₑc² (c/ω₀)`, so that the energy a plane wave carries is `∫F²dx`
with `F = (E_y + B_z)/2`.

`Yee1D`'s one-way source launches **minus** the function it is given: a source
`s(t)` puts `E_y = −s(t − (x − x_s))` on the grid, to 1.2 cells of timing and
1.1e-4 of amplitude at 400 cells per wavelength. A run that wants the pulse
`E(t)` at the entry plane hands it `−E`, as `laser_foil` in `test/vm_harness.jl`
does.

## Boundaries in the FDTD solver

Both ends of the grid are **perfect electric conductors**. The solver imposes
that by never writing to either end node: the interior loop runs
`pml.N+2 : Nx-pml.N` and the two absorbing-layer loops stop short of both ends,
so `ey[1]`, `ez[1]`, `ey[end]` and `ez[end]` hold the zero `YeeMesh1D` gives
them, for all time.

They are not dead storage. The `hz` update (`_update_h!`) reads `ey[end]`,
which is how the condition enters the solution, and a pulse reaching either
wall comes back with its sign inverted — measured reflection coefficient
−0.9998. It is also what makes the staggered energy exactly conserved: the
discrete curls are adjoint only because the boundary terms vanish.

Two consequences for callers:

* **Seed the interior.** Writing a nonzero value into an end node does not
  launch a wave, it silently changes the boundary condition to `E = const`.
* **The current arrays span all `N+1` nodes, but only `2:N` are driven.** A
  current cannot be injected into a perfect conductor. The first and last
  entries of `j.y` and `j.z` are ignored; they exist so the arrays index
  alongside `f.ey`.

The second of those was once wrong: the current was added over `1:Nx`, so node
1 was driven while node `Nx+1` was not. It broke the symmetry the energy
identity rests on, and injected a source into a conductor at one end only.

## Bounds for the PFC schemes

`PFC` and `PFCNonUniform` require `fmin` and `fmax`. By Liouville's theorem `f`
stays within the extrema of the **initial** condition along characteristics, so
these are global initial bounds, supplied by the caller. They cannot be derived
per line inside a multidimensional sweep, which is why there is no default —
one silently wrong default already cost a factor of 740 between two overloads
that were supposed to agree.

Both schemes check the data against the bounds on every call, and throw a
`DomainError` naming the bound and the extremum that broke it. The limiter
builds the bounds into the flux, so data outside them is not clipped but
corrupted, and nothing else would say so. Data past a bound by round-off, as
another scheme's step leaves it, is taken, and what a checked call returns is
clamped into the bounds. `checked = false` compiles the check and the clamp
away where the bounds are known good.
