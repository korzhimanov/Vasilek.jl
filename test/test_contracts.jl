using Vasilek

@isdefined(march!) || include(joinpath(@__DIR__, "scheme_cases.jl"))

# API contract tests: the promises the types make outside the numerics.
#
# `PFC`'s bounds carry a whole paragraph of docstring and the memory of a bug
# that made two overloads disagree by a factor of 740, and `checked` exists
# solely to police them -- yet nothing exercised either the check or the type
# parameter that compiles it away.
@testset "PFC bounds check" begin
    N = 64
    f = [1.0 + 0.5*sin(2π*(i-1)/N) for i = 1:N]      # ranges over [0.5, 1.5]

    @testset "the check fires, in both branches" begin
        # Both signs, because the assertion sits above the branch and a future
        # edit could easily move it inside one of them.
        over = copy(f);  over[10] = 5.0
        under = copy(f); under[10] = -1.0
        for c in (0.4, -0.4)
            @test_throws DomainError march!(over, PFC(fmin = 0.0, fmax = 2.0), c, 1)
            @test_throws DomainError march!(under, PFC(fmin = 0.0, fmax = 2.0), c, 1)
        end

        # Touching the bounds exactly is legal: the assertions are `≤`.
        exact = copy(f); exact[1] = 0.0; exact[2] = 2.0
        @test march!(exact, PFC(fmin = 0.0, fmax = 2.0), 0.4, 1) isa Vector{Float64}
    end

    @testset "checked = false compiles it away without changing the answer" begin
        # The point of the type parameter: identical numerics on valid data,
        # no minimum/maximum pass. Bit-for-bit, not approximately.
        for c in (0.4, -0.4)
            on  = march!(f, PFC(fmin = 0.0, fmax = 2.0, checked = true), c, 4)
            off = march!(f, PFC(fmin = 0.0, fmax = 2.0, checked = false), c, 4)
            @test on == off
        end

        # And on data outside the bounds it does not throw -- it produces a
        # wrong answer quietly, which is precisely the trade the flag makes.
        over = copy(f); over[10] = 5.0
        @test march!(over, PFC(fmin = 0.0, fmax = 2.0, checked = false), 0.4, 1) isa Vector{Float64}
    end

    @testset "the flag and the element type are type parameters" begin
        # `checked` has to be a type parameter for the branch to be elided, and
        # the element type has to survive `promote`, or a Float32 run silently
        # widens.
        @test PFC(fmin = 0.0, fmax = 2.0)                    isa PFC{Float64, true}
        @test PFC(fmin = 0.0, fmax = 2.0, checked = false)   isa PFC{Float64, false}
        @test PFC(fmin = 0, fmax = 2)                        isa PFC{Float64, true}
        @test PFC(fmin = 0.0f0, fmax = 2.0f0)                isa PFC{Float32, true}
        # `float(::Int)` is Float64, so integer bounds *widen* a Float32
        # pairing rather than narrowing to it. Pinned because it is the
        # surprising way round.
        @test PFC(fmin = 0, fmax = 2.0f0)                    isa PFC{Float64, true}
        # and the flag is a Bool: `PFC{Float64, 3}` used to construct, and
        # then stop its first step with a TypeError from `if Checked`
        @test_throws ArgumentError PFC{Float64, 3}(0.0, 2.0)
        @test PFC{Float64, true}(0.0, 2.0) === PFC(fmin = 0.0, fmax = 2.0)
        # `checked` is a value, and it has to reach the type, as for
        # `PFCNonUniform` below: without `@constprop :aggressive` the call
        # inferred as `PFC{Float64}` on Julia 1.10.
        @test (@inferred PFC(fmin = 0.0, fmax = 2.0)) isa PFC{Float64, true}
    end

    @testset "a constant line at fmax stays constant, to the bit" begin
        # Every face of a constant line carries the same flux, c*f, and each
        # cell takes the difference of its two, which is zero. It used to add
        # the inflow and subtract the outflow in turn, and the two roundings
        # left a cell an ulp above fmax, which the check above then refuses:
        # at 42 of the 401 Courant numbers below from 0.7, and at 108 from
        # 1/√(2π).
        for v in (0.7, 1/sqrt(2π))
            line = fill(v, N)
            scheme = PFC(fmin = 0.0, fmax = v)
            ws = workspace(scheme, N)
            @test all(c -> advect!(similar(line), line, scheme, c, ws) == line,
                      range(-1, 1; length = 401))
        end
    end
end

# A checked PFC refuses data outside its bounds, and the limiter keeps the data
# inside them in exact arithmetic. Rounding took a cell an ulp out -- at c = 1,
# a few ulps short of it, and where a plateau at a bound met rough data -- and
# the next checked call refused the line it had itself returned. A checked call
# now clamps what it returns into its bounds; an unchecked one does not.
@testset "a checked PFC returns a line inside its bounds" begin
    p = PFC(fmin = 0, fmax = 0.987)
    line = [0.195, 0.694, 0.566, 0.987]
    raw = advect!(similar(line), line, PFC(fmin = 0, fmax = 0.987, checked = false), 1.0)
    @test maximum(raw) > 0.987                      # 0.9870000000000001
    out = advect!(similar(line), line, p, 1.0)
    @test maximum(out) == 0.987
    @test advect!(similar(out), out, p, 1.0) isa Vector{Float64}    # was a DomainError

    # Random lines of 8 cells bounded at their own extrema, at Courant numbers
    # 0 to 4096 ulps short of 1, and PFCNonUniform at displacements as short of
    # its width: unchecked, 2 of these 600 PFC steps and 17 of the 600
    # PFCNonUniform ones left the bounds, and checked, none does.
    state = Ref(UInt64(7))
    uniform() = (state[] = state[]*0x5851f42d4c957f2d + 0x14057b7ef767814f; (state[] >> 11)*2.0^-53)
    outside = Dict(false => [0, 0], true => [0, 0])
    for _ in 1:100, short in (0, 1, 4, 16, 256, 4096)
        M = 0.5 + 0.5uniform()
        g = [M*uniform() for _ in 1:8]
        g[1 + floor(Int, 8uniform())] = M
        g[1 + floor(Int, 8uniform())] = 0.0
        h = 0.5 + uniform()
        for checked in (false, true)
            q = PFC(fmin = 0.0, fmax = M; checked)
            o = advect!(similar(g), g, q, prevfloat(1.0, short))
            outside[checked][1] += maximum(o) > M || minimum(o) < 0
            qn = PFCNonUniform(fill(h, 8); fmin = 0.0, fmax = M, checked)
            o = advect!(similar(g), g, qn, prevfloat(h, short), workspace(qn, 8))
            outside[checked][2] += maximum(o) > M || minimum(o) < 0
        end
    end
    @test all(>(0), outside[false])
    @test outside[true] == [0, 0]
end

# A checked PFC refused a line an ulp past its bounds, which another scheme's
# step leaves where it meets one at the line's extremum: beside the driver's
# default, `Godunov` with a limiter and the linear `SemiLagrangian`, and a PFC's
# own previous sub-step. It takes round-off, `_roundoff` past each bound, and
# refuses anything further out.
@testset "a checked PFC takes a line within round-off of its bounds" begin
    # Godunov with Superbee over 42 sub-steps of a cell took a plateau at M,
    # meeting values just below it, 42 ulps above M, an ulp a sub-step.
    state = Ref(UInt64(423))
    uniform() = (state[] = state[]*0x5851f42d4c957f2d + 0x14057b7ef767814f; (state[] >> 11)*2.0^-53)
    M = 1/sqrt(2π)
    u = [uniform() for _ in 1:33]
    line = [u[2i-1] < 0.5 ? M : M*(1 - 1e-12*u[2i]) for i in 1:16]
    og = OnGrid(Godunov(PiecewiseLinear(), Superbee()), 0.5, 16)
    above = advect!(similar(line), line, og, 32*(2u[end] - 1))
    @test maximum(above) == M + 42eps(M)
    for p in (PFC(fmin = 0.0, fmax = M), PFCNonUniform(fill(0.5, 16); fmin = 0.0, fmax = M))
        out = advect!(similar(above), above, p, p isa PFC ? 0.3 : 0.15, workspace(p, 16))
        @test 0 ≤ minimum(out) && maximum(out) ≤ M
    end
    # To 1024 ulps of a Float64 line's scale, here 1, and no further, at
    # either bound. The scale is the cell's and its two neighbours' either side,
    # with the bound: -1e-15 beside zeros is not round-off, beside 0.4 it is,
    # where the line's own peak counted for every cell.
    p = PFC(fmin = 0.0, fmax = 1.0)
    g = fill(0.5, 8)
    accepts(q, line) = try advect!(similar(line), line, q, 0.3); true catch e; e isa DomainError || rethrow(); false end
    for (k, ok) in ((1024, true), (1025, false))
        g[3] = 1 + k*eps(); g[6] = 0.5
        @test accepts(p, g) == ok
        g[3] = 0.5; g[5] = 1.0; g[6] = -k*eps()
        @test accepts(p, g) == ok
        g[5] = 0.5
    end
    @test !accepts(p, [0.4, 0.4, 0, 0, 0, -1e-15, 0, 0])
    @test accepts(p, [0.4, 0.4, 0, 0, 0.4, -1e-15, 0, 0])
    # Two cells either side, as far as one step's stencil reads: -2e-7 two cells
    # from 1e6 is 900 of its ulps and taken, and three cells from it is not.
    p∞ = PFC(fmin = 0.0, fmax = Inf)
    @test accepts(p∞, [1e6, 1e-10, -2e-7, 1e-10, 0, 0, 0, 0])
    @test !accepts(p∞, [1e6, 1e-10, 1e-10, -2e-7, 1e-10, 0, 0, 0])
    # An infinite neighbour, which fmax = Inf holds, is no scale: it zeroed the
    # reach, and -1e-18 beside it was refused where beside 0.5 alone it is taken.
    @test accepts(p∞, [0.5, Inf, -1e-18, 0.5, 0, 0, 0, 0])
    # The refusal names the cell that failed, not the line's minimum, which
    # can be one the check took beside a larger neighbour.
    e = try advect!(zeros(10), [-2e-7, 1e6, 0, 0, 0, 0, -1e-15, 0, 0, 0], p∞, 0.3) catch e; e end
    @test e isa DomainError && e.val == -1e-15 && occursin("src[7] = -1.0e-15", e.msg)
    # In ulps of the line's type: 1024 of BigFloat for a BigFloat line, where
    # 2.3e-13 of the scale took -1e-13 for round-off.
    pb = PFC(fmin = big(0.0), fmax = big(1.0))
    @test !accepts(pb, big.([0.5, -1e-13, 0.5, 1.0]))
    @test accepts(pb, [0.5, -eps(big(1.0)), 0.5, 1.0])
    g[6] = 0.5
    # LaxWendroff took a pulse 10% past [0, 1], and NaN is never round-off.
    pulse = [16 < i ≤ 40 ? 1.0 : 0.0 for i in 1:64]
    @test_throws DomainError advect!(similar(pulse), advect!(similar(pulse), pulse, LaxWendroff(), 0.3), p, 0.3)
    g[3] = NaN
    @test_throws DomainError advect!(similar(g), g, p, 0.3)
    # Each bound by its own scale: a loose fmax = 1e300 took -5 past fmin = 0
    # for round-off while the far bound counted.
    q = PFC(fmin = 0.0, fmax = 1e300)
    @test_throws DomainError advect!(zeros(4), [1.0, 0.5, 0.2, -5.0], q, 0.3)
    # A line of a type coarser than Float64 is taken only inside its bounds:
    # limited Godunov left Float32 9 ulps over and Float16 18 within 64
    # sub-steps, and four ulps took Float16 data 0.3% below 0. An integer line
    # is judged in Float64, where its bound threw an InexactError.
    @test_throws DomainError advect!(zeros(Float32, 4), Float32[0.5, nextfloat(1f0), 0.2, 0.1], p, 0.3)
    @test_throws DomainError advect!(zeros(Float16, 4), Float16[-0.003, 1.0, 0.5, 0.2], p, 0.3)
    @test advect!(zeros(Float32, 4), Float32[0.5, 1, 0.2, 0], p, 0.3) isa Vector{Float32}
    @test_throws DomainError advect!(zeros(4), [0, 1, 0, 0], PFC(fmin = 0.0, fmax = 0.5), 0.3)
    @test_throws DomainError advect!(zeros(4), [0.0, Inf, 0.0, 0.0], p, 0.3)
    # What it takes comes back clamped, even at c = 0, so that another
    # scheme's round-off does not build up through it; Float32(0.1), above
    # fmax = 0.1, is not round-off in Float32, and is refused.
    s = [nextfloat(0.1, 3), 0.1, 0.05, 0, 0, 0]
    @test advect!(similar(s), s, PFC(fmin = 0.0, fmax = 0.1), 0.0) == [0.1, 0.1, 0.05, 0, 0, 0]
    s32 = Float32[0.1, 0.1, 0.1, 0.05, 0, 0]
    @test_throws DomainError advect!(similar(s32), s32, PFC(fmin = 0.0, fmax = 0.1), 0.0)
    # Where no value of `dest`'s type lies inside the bounds, there is no line
    # to return: no Float32 lies in [0.1, 0.1], and the clamp put every cell at
    # 0.1 rounded down, below fmin. Refused before `dest` is written.
    d32 = fill(7f0, 6)
    @test_throws ArgumentError advect!(d32, fill(0.1, 6), PFC(fmin = 0.1, fmax = 0.1), 0.3)
    pn = PFCNonUniform(fill(0.1, 6); fmin = 0.1, fmax = 0.1)
    @test_throws ArgumentError advect!(d32, fill(0.1, 6), pn, 0.03, workspace(pn, 6))
    @test all(==(7f0), d32)
    @test advect!(zeros(6), fill(0.1, 6), PFC(fmin = 0.1, fmax = 0.1), 0.3) == fill(0.1, 6)
    # In the line's type: a Float64 line an ulp over BigFloat bounds is
    # round-off, which 1024 ulps of BigFloat were not.
    pb = PFCNonUniform(big.(fill(0.5, 16)); fmin = 0, fmax = big(M))
    out = advect!(similar(line), [nextfloat(M); line[2:end]], pb, 0.15, workspace(pb, 16, Float64))
    @test maximum(out) ≤ M
end

# `Godunov` partners the driver's default, then a `PFCNonUniform`, which refused a
# line an ulp above its bound, and `keeps_bounds` vouches for it with a constant
# reconstruction or a limiter. It added a cell's inflow and subtracted its
# outflow in turn, and on a constant line of 16 cells the two roundings left
# the line an ulp above itself: at 492 of these 2001 Courant numbers from
# 1/√(2π), 346 from 0.2631… and 214 from 0.7, the same for the four
# reconstructions and limiters. A cell now takes the difference of the two
# fluxes, which is zero.
@testset "Godunov keeps a constant line to the bit" begin
    N = 16
    for v in (1/sqrt(2π), 0.26314733827217923, 0.7),
            scheme in (Godunov(PiecewiseConstant()), Godunov(PiecewiseLinear()),
                       Godunov(PiecewiseLinear(), VanLeer()), Godunov(PiecewiseLinear(), Superbee()))
        line = fill(v, N)
        @test all(c -> advect!(similar(line), line, scheme, c) == line,
                  range(-1, 1; length = 2001))
    end
end

# `PFCNonUniform` takes the same bounds and builds them into the same limiter,
# and checked none of them: the verification harness bounded every run at
# `fmax = 1`, an equilibrium peaking at 1.79 went through it, and it ended 43.6%
# of its peak away from itself by t = 50 without an error. The same tests as
# `PFC`'s above, on the same data and at the same Courant number -- the fourth
# argument here is a displacement, and 0.02 over cells of 0.05 is 0.4.
# The limited slopes keep the sign of the difference they limit, or vanish,
# whatever the cell's average: a split sweep of a compressing flow lifts
# averages over `fmax` (VlasovMaxwell1D1P runs unchecked against its initial
# maximum), and `-ξ*(fmax - f)` then turned the slope round, towards the
# neighbour it should have fallen to.
@testset "PFCNonUniform slopes keep their sign out of bounds" begin
    ϵ⁺, ϵ⁻ = Vasilek.Advection._nu_ϵ⁺, Vasilek.Advection._nu_ϵ⁻
    vals = (-0.5, 0.0, 0.3, 1.0, 1.7, 2.0, 3.5)
    for f in vals, g in vals, ξ in (0.5, 2.0)
        @test ϵ⁺(f, g, ξ, 0.0, 2.0)*(g - f) ≥ 0
        @test ϵ⁻(f, g, ξ, 0.0, 2.0)*(f - g) ≥ 0
    end
    # a cell over `fmax` beside lower neighbours sends out its upwind flux
    @test Vasilek.Advection._nuΦ⁺(0.3, 1.4, 5.0, 1.4, 1.0, 1.0, 1.0, 2.0, 0.0, 2.0) == 0.3*5.0
end

@testset "PFCNonUniform bounds check" begin
    N = 64
    f = [1.0 + 0.5*sin(2π*(i-1)/N) for i = 1:N]      # ranges over [0.5, 1.5]
    Δx = fill(0.05, N)
    scheme(; kw...) = PFCNonUniform(Δx; fmin = 0.0, fmax = 2.0, kw...)

    @testset "the check fires, in both branches" begin
        over = copy(f);  over[10] = 5.0
        under = copy(f); under[10] = -1.0
        for α in (0.02, -0.02)
            @test_throws DomainError march!(over, scheme(), α, 1)
            @test_throws DomainError march!(under, scheme(), α, 1)
        end

        # Touching the bounds exactly is legal: the assertions are `≤`.
        exact = copy(f); exact[1] = 0.0; exact[2] = 2.0
        @test march!(exact, scheme(), 0.02, 1) isa Vector{Float64}
    end

    @testset "and says what PFC says" begin
        # One function checks both schemes, so the same data draws the same
        # message from either: the bound, and the cell that broke it.
        over = copy(f);  over[10] = 5.0
        under = copy(f); under[10] = -1.0
        message(s, c, g) = try march!(g, s, c, 1); "" catch e; e.msg end
        @test message(scheme(), 0.02, over) == message(PFC(fmin = 0.0, fmax = 2.0), 0.4, over) ==
              "fmax = 2.0 is below src[10] = 5.0 by more than round-off: the PFC limiter is built on [fmin, fmax]"
        @test message(scheme(), 0.02, under) == message(PFC(fmin = 0.0, fmax = 2.0), 0.4, under) ==
              "fmin = 0.0 exceeds src[10] = -1.0 by more than round-off: the PFC limiter is built on [fmin, fmax]"
    end

    @testset "checked = false compiles it away without changing the answer" begin
        for α in (0.02, -0.02)
            @test march!(f, scheme(checked = true), α, 4) == march!(f, scheme(checked = false), α, 4)
        end

        # On data outside the bounds it does not throw. The limiter gives a cell
        # past `fmax` no room above it, as `fmax` at the cell's own value does,
        # so one step from a peak of 5 against `fmax = 2` lands where the same
        # step bounded at 5 does. Before that guard the slope turned round and
        # it landed 0.048 away (0.37 after four steps), conserving mass all the
        # same.
        over = copy(f); over[10] = 5.0
        unchecked = march!(over, scheme(checked = false), 0.02, 1)
        bounded = march!(over, PFCNonUniform(Δx; fmin = 0.0, fmax = 5.0), 0.02, 1)
        @test unchecked == bounded
        @test sum(unchecked) ≈ sum(over) rtol = 1e-13
    end

    @testset "the flag is a type parameter, and construction still infers" begin
        @test scheme()                  isa PFCNonUniform{Float64, true}
        @test scheme(checked = false)   isa PFCNonUniform{Float64, false}
        # The one-parameter spelling in existing code matches either.
        @test scheme()                  isa PFCNonUniform{Float64}
        @test scheme(checked = false)   isa PFCNonUniform{Float64}
        # The element type is the grid's, as before, and the bounds follow it.
        @test PFCNonUniform(fill(0.05f0, N); fmin = 0, fmax = 2) isa PFCNonUniform{Float32, true}
        # `checked` is a value, and it has to reach the type. Inference did not
        # carry the default through the constructor on its own, so the call
        # below inferred as `PFCNonUniform{Float64}` -- concrete before the flag
        # existed, abstract after -- until `@constprop :aggressive`.
        @test (@inferred PFCNonUniform(Δx; fmin = 0.0, fmax = 2.0)) isa PFCNonUniform{Float64, true}
        # and the flag is a Bool here too
        @test_throws ArgumentError PFCNonUniform{Float64, 3}(Δx, fill(2.0, N), 0.05, 0.0, 2.0)
    end
end

# The argument checks `advect!` runs, and the three ways of calling it wrongly
# that used to produce a plausible answer instead of an error. Each case below
# was measured misbehaving before the check existed; the numbers are in the
# `_validate` docstring.
@testset "advect! argument validation" begin
    N = 64
    f = [1.0 + 0.5*sin(2π*(i-1)/N) for i = 1:N]
    all_schemes = vcat(uniform_schemes(fmin = 0.0, fmax = 2.0),
                       [("PFCNonUniform", PFCNonUniform(fill(0.05, N); fmin = 0.0, fmax = 2.0))])

    @testset "dest === src is rejected" begin
        # Silently wrong before: 0.013 for Upwind, 0.21 for PFC. SemiLagrangian
        # and PFCNonUniform happened to survive it, by holding a scratch copy --
        # an accident, not a contract, so all schemes reject it alike.
        for (name, scheme) in all_schemes
            a = copy(f)
            c = name == "PFCNonUniform" ? 0.02 : 0.4
            @test_throws ArgumentError advect!(a, a, scheme, c, workspace(scheme, N))
        end
    end

    @testset "so is a view sharing src's memory" begin
        # `===` alone let these through: `view(f, :)` as dest was 0.047 off for
        # Upwind with no error. `Base.mightalias` sees the shared memory.
        for (name, scheme) in all_schemes
            a = copy(f)
            c = name == "PFCNonUniform" ? 0.02 : 0.4
            @test_throws ArgumentError advect!(view(a, :), a, scheme, c, workspace(scheme, N))
            @test_throws ArgumentError advect!(a, view(a, :), scheme, c, workspace(scheme, N))
        end
        # disjoint halves of one array are not aliases
        buf = repeat(f, 2)
        @test advect!(view(buf, 1:N), view(buf, N+1:2N), Upwind(), 0.4) == advect!(similar(f), f, Upwind(), 0.4)
    end

    @testset "unequal lengths are rejected" begin
        # Was half-loud: length(dest) < length(src) truncated silently in the
        # finite-difference schemes, wrapping periodically at the shorter
        # length, while the other direction threw BoundsError.
        for (name, scheme) in uniform_schemes(fmin = 0.0, fmax = 2.0)
            @test_throws DimensionMismatch advect!(Vector{Float64}(undef, 32), f,
                                                   scheme, 0.4, workspace(scheme, N))
            @test_throws DimensionMismatch advect!(Vector{Float64}(undef, N), f[1:32],
                                                   scheme, 0.4, workspace(scheme, N))
        end
    end

    @testset "a workspace of the wrong size is rejected" begin
        # Oversized was the dangerous one: the prefilter runs over the whole
        # buffer, so a SemiLagrangian handed a longer workspace returned
        # garbage (max|Δ| ≈ 0.4) without complaint. Undersized already threw
        # BoundsError, which is loud but from the wrong place.
        for spline in (LinearSpline(), QuadraticSpline(), CubicSpline())
            s = SemiLagrangian(spline)
            dst = similar(f)
            @test_throws DimensionMismatch advect!(dst, f, s, 0.4, workspace(s, N + 10))
            @test_throws DimensionMismatch advect!(dst, f, s, 0.4, workspace(s, N - 10))
            @test advect!(dst, f, s, 0.4, workspace(s, N)) === dst    # the right one works
        end

        s = PFCNonUniform(fill(0.05, N); fmin = 0.0, fmax = 2.0)
        dst = similar(f)
        @test_throws DimensionMismatch advect!(dst, f, s, 0.02, workspace(s, N + 10))
        @test_throws DimensionMismatch advect!(dst, f, s, 0.02, workspace(s, N - 10))

        # and a scheme whose grid does not match the data, which says so: it
        # blamed `dest` and `src`, whose lengths agreed, "advect! requires
        # length(dest) == length(src), got 16 and 8"
        wrong = PFCNonUniform(fill(0.05, 32); fmin = 0.0, fmax = 2.0)
        @test_throws DimensionMismatch advect!(dst, f, wrong, 0.02, workspace(wrong, 32))
        message(call) = try
            call()
            ""
        catch err
            sprint(showerror, err)
        end
        @test occursin("PFCNonUniform is on a grid of 32 cells, not 64",
                       message(() -> advect!(dst, f, wrong, 0.02, workspace(wrong, 32))))
        eight = PFCNonUniform(fill(1.0, 8); fmin = 0.0, fmax = 2.0)
        @test occursin("PFCNonUniform is on a grid of 8 cells, not 16",
                       message(() -> advect!(zeros(16), ones(16), eight, 0.5)))
    end

    @testset "so is a workspace for a scheme that takes none" begin
        # Upwind and the rest took any workspace at all and ignored it, so a
        # sweep that handed one scheme another's workspace went unnoticed until
        # a scheme that reads its workspace was handed the wrong one.
        foreign = (workspace(SemiLagrangian(CubicSpline()), N),
                   workspace(PFCNonUniform(fill(0.05, N); fmin = 0.0, fmax = 2.0), N))
        for (name, scheme) in uniform_schemes(fmin = 0.0, fmax = 2.0), ws in foreign
            startswith(name, "SemiLagrangian") && continue
            @test_throws ArgumentError advect!(similar(f), f, scheme, 0.4, ws)
        end
    end

    @testset "and a workspace sharing memory with dest or src" begin
        # Measured before the check: a dest sharing a spline buffer came back
        # 0.013 (linear) and 0.014 (cubic) off; a src sharing the cubic one was
        # overwritten with its coefficients, 8.0e-4 from what was passed; and a
        # src sharing PFCNonUniform's accumulator came back 0.21 off, 0.81 on a
        # 1:2 grid. A dest sharing the accumulator happened to come out right,
        # and is refused with the rest: the workspace is the scheme's own.
        for spline in (LinearSpline(), CubicSpline())
            s = SemiLagrangian(spline)
            ws = workspace(s, N)
            buf = view(ws.coefficients, 1:N)
            copyto!(buf, f)
            @test_throws ArgumentError advect!(buf, f, s, 0.4, ws)
            @test_throws ArgumentError advect!(similar(f), buf, s, 0.4, ws)
        end
        s = PFCNonUniform(fill(0.05, N); fmin = 0.0, fmax = 2.0)
        ws = workspace(s, N)
        copyto!(ws.accumulator, f)
        @test_throws ArgumentError advect!(ws.accumulator, f, s, 0.02, ws)
        @test_throws ArgumentError advect!(similar(f), ws.accumulator, s, 0.02, ws)
        # A workspace type with no method of its own is an error, where it was
        # taken as sharing nothing: a new scheme's workspace cannot skip the check.
        @test_throws MethodError Vasilek.Advection._scratch_aliases((buffer = f,), f, similar(f))
    end

    @testset "the minimum problem size is uniform" begin
        # `Godunov(PiecewiseLinear())` reaches two neighbours either side, so it
        # threw BoundsError at n = 2 while every other scheme quietly produced a
        # degenerate answer. Now all of them agree on where the floor is.
        for (name, scheme) in uniform_schemes(fmin = -1.0, fmax = 2.0)
            @test_throws ArgumentError march!([1.0, 1.5], scheme, 0.4, 1)
        end
        for n = 3:8
            g = [1.0 + 0.3*sin(2π*(i-1)/n) for i = 1:n]
            for (name, scheme) in uniform_schemes(fmin = -1.0, fmax = 2.0), c in (0.4, -0.4)
                out = march!(g, scheme, c, 1)
                @test length(out) == n
                @test abs(sum(out) - sum(g))/abs(sum(g)) < 1e-13
            end
        end
    end
end

# The fourth check `advect!` runs: the Courant bound. Every scheme but
# SemiLagrangian is explicit and unstable past |c| = 1, and one step there
# looks right -- LaxWendroff at c = 1.2 is 5.2e-6 from the exact shift of a
# smooth profile, against 1.7e-6 at 0.9 -- where a hundred steps are 9.1e10
# from it. The measurements are in the `_validate_courant` docstring.
@testset "advect! refuses a Courant number the scheme cannot take" begin
    N = 64
    f = [1.0 + 0.5*sin(2π*(i-1)/N) for i = 1:N]
    bounded = [(name, s) for (name, s) in uniform_schemes(fmin = 0.0, fmax = 2.0)
               if !startswith(name, "SemiLagrangian")]

    @testset "past |c| = 1 is refused, both ways, before anything is written" begin
        # The first float above one, a plain case, and the free-streaming row
        # that found this -- v = 6, Δt = 0.02, Δx = 4π/128 -- which PFC took
        # silently until its own bounds assertion fired 218 steps later.
        free_streaming_row = 6*0.02/(4π/128)
        for (name, scheme) in bounded, c in (nextfloat(1.0), free_streaming_row, 2.0),
                sgn in (1, -1)
            dst = fill(-7.0, N)
            @test_throws DomainError advect!(dst, f, scheme, sgn*c, workspace(scheme, N))
            @test all(==(-7.0), dst)
        end
    end

    @testset "c = ±1 exactly is accepted, and is a one-cell shift" begin
        # The bound is `≤`. Godunov(PiecewiseLinear()) is a shift here because
        # its slope term carries (1 − |c|), which vanishes. Before it did, the
        # scheme was 2.4e-3 off without a limiter and 2.7e-3 with VanLeer, and
        # this test excused it.
        #
        # At c = ±1 every flux is its upwind cell's whole value, and a cell
        # takes f[i] + (f[i∓1] - f[i]), Upwind's rounding too. That is f[i∓1]
        # to the bit where the difference is exact, as here, every neighbour
        # within a factor of two of the next (Sterbenz), and to within an ulp
        # of the larger neighbour on rough data; see `_validate_courant`. Since
        # Godunov and PFC take the difference of their two fluxes, all of them
        # but LaxWendroff are exact here. LaxWendroff is one ulp (2.2e-16) off,
        # and so were the four Godunov while they added the inflow and
        # subtracted the outflow in turn.
        for (name, scheme) in bounded, c in (1.0, -1.0)
            out = march!(f, scheme, c, 1)
            @test maximum(abs, out .- circshift(f, Int(c))) ≤ 2eps()
            name == "LaxWendroff" || @test out == circshift(f, Int(c))
        end
    end

    @testset "NaN is refused" begin
        # No comparison with NaN holds, so the check refuses it without a case
        # of its own. It used to go through and come back NaN everywhere.
        for (name, scheme) in bounded
            @test_throws DomainError advect!(similar(f), f, scheme, NaN, workspace(scheme, N))
        end
    end

    @testset "checked = false does not switch it off" begin
        # `checked` compiles away PFC's minimum/maximum pass. The Courant check
        # is one comparison and stays: a PFC run past the limit is exactly what
        # that pass used to be the only thing catching.
        @test_throws DomainError advect!(similar(f), f,
                                         PFC(fmin = 0.0, fmax = 2.0, checked = false), 1.2)
    end

    @testset "SemiLagrangian refuses only a non-finite c" begin
        # It used to take NaN and Inf too, and return NaN everywhere.
        for spline in (LinearSpline(), CubicSpline()), c in (NaN, Inf, -Inf)
            s = SemiLagrangian(spline)
            @test_throws DomainError advect!(similar(f), f, s, c, workspace(s, N))
        end
    end

    @testset "SemiLagrangian has no Courant limit, and is not checked" begin
        # Its accuracy past |c| = 1 is test_symmetry's business (c = 3.7, and
        # c ± N); here, only that the check does not reach it.
        for spline in (LinearSpline(), QuadraticSpline(), CubicSpline()), c in (1.2, -2.0, 3.7)
            s = SemiLagrangian(spline)
            @test advect!(similar(f), f, s, c, workspace(s, N)) isa Vector{Float64}
        end
    end

    @testset "PFCNonUniform is held to its narrowest cell" begin
        # Its fourth argument is a displacement, and every cell gives up its
        # flux alone, so the bound is the narrowest width however wide the rest
        # are. On a 1:2 grid a step of 1.1 narrow widths -- 0.55 of the wide one
        # -- took data with an exact zero to -7.6e-6.
        s = PFCNonUniform(vcat(fill(0.1, 16), fill(0.05, 32), fill(0.1, 16));
                          fmin = 0.0, fmax = 2.0)
        ws = workspace(s, N)
        for α in (0.05, -0.05)
            @test advect!(similar(f), f, s, α, ws) isa Vector{Float64}
        end
        for α in (nextfloat(0.05), -nextfloat(0.05), 0.055, 0.1)
            @test_throws DomainError advect!(similar(f), f, s, α, ws)
        end
    end

    @testset "the error carries the value and names the scheme" begin
        err = try advect!(similar(f), f, LaxWendroff(), 1.2) catch e; e end
        @test err isa DomainError && err.val == 1.2
        @test occursin("LaxWendroff", sprint(showerror, err))
    end
end

@testset "a workspace carries no state between calls" begin
    # `workspace` hands back `undef` memory, so a scheme that ever read a slot
    # before writing it would give a different answer on a reused workspace
    # than on a fresh one -- and would do so nondeterministically. Nothing
    # checked that.
    N = 64
    f = [1.0 + 0.5*sin(2π*(i-1)/N) for i = 1:N]
    # Unlike `f` in every slot, but still inside the PFC bounds: the point is to
    # leave a different pattern behind in the workspace, not to trip the check.
    junk = [1.9 - 1.8*(i-1)/N for i = 1:N]
    cases = vcat(uniform_schemes(fmin = 0.0, fmax = 2.0),
                 [("PFCNonUniform", PFCNonUniform(fill(0.05, N); fmin = 0.0, fmax = 2.0))])
    for (name, scheme) in cases
        c = name == "PFCNonUniform" ? 0.02 : 0.4
        fresh = similar(f)
        advect!(fresh, f, scheme, c, workspace(scheme, N))

        dirty = workspace(scheme, N)
        soiled = similar(f)
        advect!(soiled, junk, scheme, c, dirty)     # leave whatever it leaves
        advect!(soiled, f, scheme, c, dirty)
        @test soiled == fresh
    end
end

@testset "the kernels are type-stable" begin
    # The allocation gate notes a single boxed value appearing on some hosts and
    # not others. `@code_warntype` was clean when that was written; this keeps it
    # that way, and catches an inference regression before it shows up as
    # allocation on one CI runner only.
    N = 64
    src = [1.0 + 0.5*sin(2π*(i-1)/N) for i = 1:N]
    dst = similar(src)
    cases = vcat(uniform_schemes(fmin = 0.0, fmax = 2.0),
                 [("PFCNonUniform", PFCNonUniform(fill(0.05, N); fmin = 0.0, fmax = 2.0))])
    for (name, scheme) in cases
        c = name == "PFCNonUniform" ? 0.02 : 0.4
        @test (@inferred advect!(dst, src, scheme, c, workspace(scheme, N))) === dst
    end
end

@testset "element types" begin
    # Float32 data runs and keeps its type, and so do the workspaces, built
    # with `workspace(scheme, n, Float32)` or by the four-argument `advect!`
    # from `src`. `PFCNonUniform` used to throw a MethodError on Float32 data
    # (its limiter was annotated `::Float64`), and the spline workspace was
    # Float64 whatever the data.
    N = 64
    g = Float32[1.0 + 0.5*sin(2π*(i-1)/N) for i = 1:N]
    for (name, scheme, c) in [("Upwind", Upwind(), 0.4f0), ("LaxWendroff", LaxWendroff(), 0.4f0),
                              ("Godunov", Godunov(PiecewiseLinear(), VanLeer()), 0.4f0),
                              ("Godunov Superbee", Godunov(PiecewiseLinear(), Superbee()), 0.4f0),
                              ("SemiLagrangian", SemiLagrangian(CubicSpline()), 0.4f0),
                              ("SemiLagrangian linear", SemiLagrangian(LinearSpline()), 0.4f0),
                              ("PFC", PFC(fmin = 0.0f0, fmax = 2.0f0), 0.4f0),
                              ("PFCNonUniform", PFCNonUniform(fill(0.05f0, N); fmin = 0.0f0, fmax = 2.0f0), 0.02f0)]
        dst = similar(g)
        @test (@inferred advect!(dst, g, scheme, c, workspace(scheme, N, Float32))) === dst
        @test all(isfinite, dst)
        # and the answer is the Float64 one to single precision
        ref = advect!(similar(g, Float64), Float64.(g), scheme, Float64(c))
        @test maximum(abs, dst .- ref) < 1e-5
        @test eltype(advect!(similar(g), g, scheme, c)) === Float32
    end

    @test workspace(SemiLagrangian(CubicSpline()), N, Float32).coefficients isa Vector{Float32}
    @test workspace(SemiLagrangian(CubicSpline()), N).coefficients isa Vector{Float64}
    s32 = PFCNonUniform(fill(0.05f0, N); fmin = 0.0f0, fmax = 2.0f0)
    @test workspace(s32, N).accumulator isa Vector{Float32}

    # A workspace narrower than the data is refused, as the spline's was: the
    # step works the line in it. A Float32 grid's `PFCNonUniform` and `OnGrid`
    # build theirs in the grid's type by default, and took Float64 data to
    # Float32 without a word: 5.9e-8 from the Float64 scheme, every value a
    # Float32 one, and 8.9e-8 over three `OnGrid` sub-steps. Built in the data's
    # type, the step is the Float64 one to the bit.
    src = [1.0 + 0.5*sin(2π*(i-1)/N) for i = 1:N]
    # `PFCNonUniform` accumulates in its workspace. Over widths of 0.0625, whose
    # sums are exact in Float32: the scheme sums its own widths in its own type,
    # and over 0.05 that left 1.4e-11 between the two.
    p32 = PFCNonUniform(fill(0.0625f0, N); fmin = 0.0, fmax = 2.0)
    p64 = PFCNonUniform(fill(0.0625, N); fmin = 0.0, fmax = 2.0)
    @test_throws ArgumentError advect!(similar(src), src, p32, 0.02, workspace(p32, N))
    wide = advect!(similar(src), src, p32, 0.02, workspace(p32, N, Float64))
    @test wide == advect!(similar(src), src, p64, 0.02, workspace(p64, N))
    @test wide == advect!(similar(src), src, p32, 0.02)
    # `OnGrid`'s sub-steps read the line back from its buffer, refused on every
    # call alike, three sub-steps or one.
    og32, og64 = OnGrid(Upwind(), 0.05f0, N), OnGrid(Upwind(), Float64(0.05f0), N)
    @test workspace(og32, N).buffer isa Vector{Float32}     # the grid's type, by default
    for α in (0.12, 0.02)
        @test_throws ArgumentError advect!(similar(src), src, og32, α, workspace(og32, N))
        @test advect!(similar(src), src, og32, α, workspace(og32, N, Float64)) ==
              advect!(similar(src), src, og64, α, workspace(og64, N))
    end
    # and Float32 data on a Float32 grid keeps the default
    @test eltype(advect!(similar(g), g, og32, 0.12f0, workspace(og32, N))) === Float32
    # The line holds `dest` between sub-steps, so it is held against `dest` too:
    # Float32 data into a Float64 `dest` through a Float32 line came out 6.1e-8 off
    @test_throws ArgumentError advect!(zeros(N), g, og32, 0.12, workspace(og32, N))
    @test advect!(zeros(N), g, og32, 0.12, workspace(og32, N, Float64)) ==
          advect!(zeros(N), Float64.(g), og64, 0.12, workspace(og64, N))

    # Bounds narrower than they were given round outward, so a Float32 grid
    # keeps the Float64 data they admit: `fmax = maximum(f)` rounded below the
    # peak as often as not, and the first checked step refused the data's own.
    peak = 0.4029317030250849
    @test Float32(peak) < peak
    s = PFCNonUniform(fill(0.05f0, N); fmin = -peak, fmax = peak)
    @test s isa PFCNonUniform{Float32, true}
    @test s.fmin ≤ -peak && s.fmax ≥ peak
    line = [peak*sin(2π*(i-1)/N) for i in 1:N]
    line[N÷4 + 1] = peak
    @test all(isfinite, advect!(similar(line), line, s, 0.02f0))
    # and so do the positional constructors every PFC is built through, which
    # rounded to nearest: `PFC{Float32, true}(-peak, peak)` refused the line's
    # own extrema, 1.5e-8 past its bounds and so past round-off. Bounds already
    # in the scheme's type keep their bits.
    line[3N÷4 + 1] = -peak
    for p in (PFC{Float32, true}(-peak, peak),
              PFCNonUniform{Float32, true}(fill(0.05, N), fill(2.0, N), 0.05, -peak, peak))
        @test p.fmin ≤ -peak && p.fmax ≥ peak
        @test all(isfinite, advect!(similar(line), line, p, p isa PFC ? 0.4 : 0.02))
    end
    @test PFC{Float64, true}(-peak, peak).fmin === -peak && PFC{Float64, true}(-peak, peak).fmax === peak
    @test PFC{Float32, true}(-0.5f0, 2.0f0).fmin === -0.5f0

    # The driver's cell widths keep a Float32 grid's type, where a `0.5` in
    # them used to make Float64 of it.
    widths = Vasilek.VlasovPoisson1D1V.cell_widths(Float32[0, 1, 3, 4])
    @test eltype(widths) === Float32
    @test widths == Float32[1, 1.5, 1.5, 1]
    # and they are the widths `BGK` weighs its moments by, a second copy of the
    # formula; the two had drifted once, `0.5*` in one and `/2` in the other
    σ = range(-1, 1; length = 41)
    for z in (@.(6sinh(2σ)/sinh(2)), Float32.(@.(6sinh(2σ)/sinh(2))), cumsum(1 .+ sin.(1:20).^2))
        w = Vasilek.VlasovPoisson1D1V.cell_widths(z)
        @test w == [Vasilek.Collisions._width(z, i) for i in eachindex(z)]
        @test eltype(w) === eltype(z)
    end
end

@testset "Godunov stays finite where the limiter's ratio overflows" begin
    # The limiter's ratio, the upwind difference over the downwind one,
    # overflows to ±Inf wherever it exceeds floatmax: in Float64, say, where a
    # subnormal downwind difference -- a Maxwellian tail meeting a sharp edge --
    # sits beside an upwind one of order one, and in Float16 where the downwind
    # one is merely 65504 times smaller, which rough lines hit routinely. VanLeer's
    # `(r + |r|)/(1 + |r|)` took Inf/Inf or NaN/Inf there, NaN, and overflowed
    # to Inf from r = floatmax/2: each line below came out with NaN or Inf in it,
    # both ways. Superbee is here because it never did, its `min` and `max`
    # taking the infinities as they come.
    edge = zeros(16); edge[5] = 1e-3; edge[7] = 5e-324; edge[8] = 1e-3         # r = -Inf
    half = Float16[0, 0, 0, 0, 0.4, 0, Float16(1e-7), 0.4, 0, 0, 0, 0, 0, 0, 0, 0]  # and in Float16
    single = Float32.(edge); single[7] = nextfloat(0f0)                         # and in Float32
    # and on signed data r = +Inf, and r between floatmax/2 and floatmax
    up = zeros(16); up[5] = -1e-3; up[7] = 5e-324; up[8] = 1e-3
    past = zeros(16); past[5] = -1e-3; past[7] = 1e-3/1.5e308; past[8] = 1e-3
    @test floatmax()/2 < 1e-3/past[7] < floatmax()
    for line in (edge, half, single, up, past), limiter in (VanLeer(), Superbee()), s in (1, -1)
        # c < 0 meets the reversed line as c > 0 meets the line
        g = s > 0 ? line : reverse(line)
        out = advect!(similar(g), g, Godunov(PiecewiseLinear(), limiter), s*eltype(g)(0.3))
        @test all(isfinite, out)
        @test all(x -> minimum(g) ≤ x ≤ maximum(g), out)
    end

    # The limiter itself: 2 at Inf, 0 at -Inf, and wherever the formula is
    # finite the formula to the bit -- for every Float16, and for a million
    # Float32 and Float64 bit patterns spread over every exponent and both signs.
    formula(r) = (r + abs(r))/(1 + abs(r))
    for (T, U, stride) in ((Float16, UInt16, 1), (Float32, UInt32, 4099),
                           (Float64, UInt64, 18446744073709))
        @test VanLeer()(T(Inf)) === T(2)
        @test VanLeer()(T(-Inf)) === zero(T)
        @test VanLeer()(floatmax(T)) === T(2)
        @test isnan(VanLeer()(T(NaN)))
        rs = reinterpret.(T, zero(U):U(stride):typemax(U))
        rs = filter(!isnan, vcat(rs, floatmax(T)/2, prevfloat(floatmax(T)/2), nextfloat(floatmax(T)/2)))
        @test all(r -> zero(T) ≤ VanLeer()(r) ≤ T(2), rs)
        @test all(r -> !isfinite(formula(r)) || VanLeer()(r) === formula(r), rs)
        @test count(r -> isfinite(formula(r)), rs) > 0.9*length(rs)
    end
    @test VanLeer()(BigFloat(Inf)) == 2 && VanLeer()(-BigFloat(Inf)) == 0
    # and a type without `floatmax` takes the formula, as every type did, with
    # the same guards: a rational can be infinite, and the formula threw there
    @test VanLeer()(1) === 1.0
    @test VanLeer()(1//2) === 2//3
    @test VanLeer()(-3//1) === 0//1
    @test VanLeer()(1//0) === 2//1
    @test VanLeer()(-1//0) === 0//1
end

@testset "constructors refuse what the schemes cannot use" begin
    @test_throws ArgumentError PFC(fmin = 2.0, fmax = 1.0)
    @test_throws ArgumentError PFCNonUniform(fill(0.1, 8); fmin = 2.0, fmax = 1.0)
    @test_throws ArgumentError PFCNonUniform([0.1, 0.0, 0.1, 0.1]; fmin = 0.0, fmax = 1.0)
    @test_throws ArgumentError PFCNonUniform([0.1, -0.1, 0.1, 0.1]; fmin = 0.0, fmax = 1.0)
    @test_throws ArgumentError PFCNonUniform([0.1, NaN, 0.1, 0.1]; fmin = 0.0, fmax = 1.0)
    @test_throws ArgumentError PFCNonUniform([0.1, 0.1]; fmin = 0.0, fmax = 1.0)
    # and so do the positional forms every scheme is built through, which
    # checked the flag alone: `PFC{Float64, false}(2.0, 0.0)` built, and a
    # PFCNonUniform told its narrowest cell was 1.0, over cells of 0.05, took a
    # 20-cell step from data in [0.5, 1.5] to [-1.02, 3.02] without an error
    Δx = fill(0.05, 40)
    @test_throws ArgumentError PFC{Float64, false}(2.0, 0.0)
    @test_throws ArgumentError PFCNonUniform{Float64, true}(Δx, fill(2.0, 40), 1.0, 0.0, 2.0)
    @test_throws ArgumentError PFCNonUniform{Float64, true}(Δx, fill(2.0, 40), 0.05, 2.0, 0.0)
    @test_throws ArgumentError PFCNonUniform{Float64, true}([0.1, 0.1], [2.0, 2.0], 0.1, 0.0, 1.0)
    @test_throws ArgumentError PFCNonUniform{Float64, true}(-Δx, fill(2.0, 40), -0.05, 0.0, 1.0)
    @test_throws DimensionMismatch PFCNonUniform{Float64, true}(Δx, fill(2.0, 39), 0.05, 0.0, 2.0)
    @test PFCNonUniform{Float64, true}(Δx, fill(2.0, 40), 0.05, 0.0, 2.0).Δxmin == 0.05
    # The widths are compared in the scheme's type, which holds them: Float64
    # widths of 0.05 refused a Float32 scheme's own narrowest cell, "Δxmin = 0.05
    # is not minimum(Δx) = 0.05". A width that rounds to zero in that type is
    # refused as one given as zero is.
    p = PFCNonUniform{Float32, true}(fill(0.05, 8), fill(2.0, 8), 0.05, 0.0, 1.0)
    @test p.Δx == fill(0.05f0, 8) && p.ξ isa Vector{Float32} && p.Δxmin === 0.05f0
    @test_throws ArgumentError PFCNonUniform{Float32, true}([1e-50, 0.1, 0.1], fill(2.0, 3), 1e-50, 0.0, 1.0)
    # a piecewise-constant reconstruction has no slope to limit
    @test_throws ArgumentError Godunov(PiecewiseConstant(), VanLeer())
    @test_throws ArgumentError Godunov(PiecewiseConstant(), Superbee())
    @test Godunov(PiecewiseConstant()) isa Godunov{PiecewiseConstant, NoLimiter}
    @test Godunov(PiecewiseConstant(), NoLimiter()) isa Godunov{PiecewiseConstant, NoLimiter}
end
