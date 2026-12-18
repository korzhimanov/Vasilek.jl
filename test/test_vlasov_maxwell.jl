@isdefined(VM_HARNESS) || include(joinpath(@__DIR__, "vm_harness.jl"))

using Vasilek.VlasovMaxwell1D1P: distribution, density, kinetic_energy, longitudinal_energy,
                                 energy_account, gauss_residual, step!
const VMM = Vasilek.VlasovMaxwell1D1P

# The relativistic Vlasov–Maxwell solver: what holds by construction is held to
# round-off here, on a foil small enough to run in seconds; the accuracy claims
# of `docs/src/verification.md` are in the extended block at the end.

# A foil of `l_nm` on a grid of `dx_nm`, a few micrometres either side, on
# reduced momentum grids, for the contracts.
small_foil(; kw...) = laser_foil(; x_um = (-2.0, 2.0), plasma_um = (-0.5, 0.6), pml_um = 0.4,
                                 electron_grid = (pmin = -2.0, pmax = 2.0),
                                 ion_grid = (pmin = -0.004, pmax = 0.004), kw...)

charge_density(vm) = sum(s.q .* density(vm, i) for (i, s) in enumerate(vm.species))

@testset "VlasovMaxwell1D1P" begin
    @testset "momentum grid and Maxwellian" begin
        e = momentum_edges(; pmin = -3.0, pmax = 7.0, Δp = 0.01, core = 0.5, ratio = 1.05, Δpmax = 0.2)
        Δ = diff(e)
        @test e[1] ≤ -3 && e[end] ≥ 7
        @test any(iszero, e)                          # an edge at 0
        @test all(≈(0.01), Δ[abs.(e[1:end-1]) .< 0.5 .- 1e-12])
        @test maximum(Δ) ≤ 0.2 + 1e-12
        @test all(abs.(Δ[2:end] ./ Δ[1:end-1] .- 1) .≤ 0.05 + 1e-9)   # growth at most 5%
        θ = 1000/MEC2_EV
        f = maxwellian(e, θ; n = 3.0)
        @test sum(f .* Δ) ≈ 3.0 rtol = 1e-14
        pc = (e[1:end-1] .+ e[2:end])./2
        # the temperature of the cell averages, `⟨p²⟩ = θ(1 + O(θ))` plus the
        # cell's own Δp²/12
        @test sum(f .* pc.^2 .* Δ)/3 ≈ θ rtol = 0.03
        # a grid too coarse to see the thermal width reports it rather than
        # normalising a row of NaNs or a peak seen by one sample
        @test_throws ArgumentError maxwellian([-2.0, -1.0, 0.0, 1.0, 2.0], 1e-6)
        @test_throws ArgumentError maxwellian([-0.5, 0.5], 1e-6)
    end

    # `step!` allocating nothing is held in `test_allocations.jl`.
    @testset "a field-free foil: charge, Gauss's law" begin
        vm, meta = small_foil(; a0 = 0.0)
        N0 = [sum(density(vm, i))*vm.Δx for i in eachindex(vm.species)]
        for _ in 1:402
            step!(vm)
        end
        for (i, s) in enumerate(vm.species)
            N = sum(density(vm, i))*vm.Δx + s.lost_x + s.lost_p + s.flushed
            @test abs(N - N0[i])/N0[i] < 1e-12
        end
        # Gauss's law between every pair of faces, to round-off while no
        # particle crosses the momentum grid's ends
        gauss = gauss_residual(vm)
        println("  Gauss's law: max residual ", gauss, " against max|Eₓ| ",
                maximum(abs, vm.ex))
        @test gauss < 1e-11*max(1, maximum(abs, vm.ex))
        @test minimum(distribution(vm, 1)) ≥ 0
    end

    @testset "compact supports conserve particles at interior and domain boundaries" begin
        function free_vm(scheme, q, cell, pcell)
            dx, dt = 0.1, 0.08
            pml = FDTD1D.PML(; N = 5, σ_max = 1.0, Δx = dx, Δt = dt)
            f = zeros(4, 51); f[pcell, cell] = 1
            s = Species(:e; charge = q, mass = 1.0, edges = [-2.0, -1.0, 0.0, 1.0, 2.0], f)
            return VlasovMaxwell(; Δx = dx, Δt = dt, N = 100, x_min = 0.0, pml,
                                  source = (y = (t, x) -> 0.0, z = (t, x) -> 0.0),
                                  plasma_cells = 21:71, species = [s], scheme, cut = 0.0,
                                  chunks = 1)
        end
        for scheme in (PFCScheme(), SplineScheme())
            for q in (0.0, 1.0)
                vm = free_vm(scheme, q, 26, 4)
                sp = only(vm.species)
                N0 = sum(density(vm, 1))*vm.Δx
                step!(vm)
                N = sum(density(vm, 1))*vm.Δx
                @test N + sp.lost_x + sp.lost_p + sp.flushed ≈ N0 atol = 1e-13
                if q == 0
                    @test sum(density(vm, 1)) ≈ 1.0 atol = 1e-12
                    @test sp.lost_x == 0 && sp.lost_p == 0 && sp.flushed == 0
                end
            end
            # Vacuum beyond both ends. Incoming characteristics (particles moving
            # away from the nearby domain end) must have zero flux whatever
            # sign the spline returns; outgoing flux may not remove more mass
            # or energy than the domain holds, and the remainder stays
            # nonnegative to round-off.
            for (cell, pcell) in ((1, 4), (2, 4), (50, 1), (51, 1))
                vm = free_vm(scheme, 0.0, cell, pcell)
                sp = only(vm.species)
                N0 = sum(density(vm, 1))*vm.Δx
                for _ in 1:10
                    step!(vm)
                    @test sp.lost_x == 0 && sp.lost_x_energy == 0
                    @test sp.lost_p == 0 && sp.flushed == 0
                    @test sum(density(vm, 1))*vm.Δx ≈ N0 atol = 1e-12*N0
                end
            end
            for (cell, pcell) in ((1, 1), (51, 4))
                vm = free_vm(scheme, 0.0, cell, pcell)
                sp = only(vm.species)
                N0 = sum(density(vm, 1))*vm.Δx
                E0 = kinetic_energy(vm)
                for _ in 1:10
                    step!(vm)
                    N = sum(density(vm, 1))*vm.Δx
                    @test N + sp.lost_x + sp.lost_p + sp.flushed ≈ N0 atol = 1e-12*N0
                    @test 0 ≤ sp.lost_x ≤ N0*(1 + 1e-12)
                    @test 0 ≤ sp.lost_x_energy ≤ E0*(1 + 1e-12)
                    @test N ≥ -1e-12*N0
                    @test kinetic_energy(vm) ≥ -1e-12*E0
                end
            end
        end
    end

    @testset "a distant packet does not fund boundary outflow" begin
        function two_packets(scheme, right, remote)
            dx, dt = 0.1, 0.08
            pml = FDTD1D.PML(; N = 5, σ_max = 1.0, Δx = dx, Δt = dt)
            j, c, near = right ? (4, 51, 40:51) : (1, 1, 1:12)
            f = zeros(4, 51)
            f[j, c] = 1
            f[j, 26] = remote
            s = Species(:e; charge = 0.0, mass = 1.0, edges = [-2.0, -1.0, 0.0, 1.0, 2.0], f)
            vm = VlasovMaxwell(; Δx = dx, Δt = dt, N = 100, x_min = 0.0, pml,
                               source = (y = (t, x) -> 0.0, z = (t, x) -> 0.0),
                               plasma_cells = 21:71, species = [s], scheme, cut = 0.0)
            for _ in 1:10
                step!(vm)
            end
            sp = only(vm.species)
            n = density(vm, 1)
            return (; lost = sp.lost_x/dx, remaining = sum(n), near_count = sum(n[near]),
                    lost_energy = sp.lost_x_energy)
        end
        E_near = 0.1*(sqrt(1 + 1.5^2) - 1)
        for scheme in (PFCScheme(), SplineScheme()), right in (false, true)
            a = two_packets(scheme, right, 0.0)
            b = two_packets(scheme, right, 0.02)
            @test 0 < a.lost ≤ 1 + 1e-12
            @test 0 < a.lost_energy ≤ E_near*(1 + 1e-12)
            @test b.lost ≈ a.lost atol = 1e-12
            @test b.lost_energy ≈ a.lost_energy atol = 1e-14
            @test b.remaining ≈ 0.02 + a.remaining atol = 1e-10
        end
        # A packet that starts two cells inside and reaches the end later
        # still leaves within its own particle and energy totals.
        for scheme in (PFCScheme(), SplineScheme())
            for (cell, pcell) in ((3, 1), (49, 4))
                dx, dt = 0.1, 0.08
                pml = FDTD1D.PML(; N = 5, σ_max = 1.0, Δx = dx, Δt = dt)
                f = zeros(4, 51); f[pcell, cell] = 1
                s = Species(:e; charge = 0.0, mass = 1.0,
                            edges = [-2.0, -1.0, 0.0, 1.0, 2.0], f)
                vm = VlasovMaxwell(; Δx = dx, Δt = dt, N = 100, x_min = 0.0, pml,
                                   source = (y = (t, x) -> 0.0, z = (t, x) -> 0.0),
                                   plasma_cells = 21:71, species = [s], scheme, cut = 0.0)
                sp = only(vm.species)
                N0 = sum(density(vm, 1))*dx
                E0 = kinetic_energy(vm)
                for _ in 1:30
                    step!(vm)
                end
                N = sum(density(vm, 1))*dx
                @test N + sp.lost_x + sp.lost_p + sp.flushed ≈ N0 atol = 1e-12*N0
                @test 0 ≤ sp.lost_x ≤ N0*(1 + 1e-12)
                @test 0 ≤ sp.lost_x_energy ≤ E0*(1 + 1e-12)
                @test N ≥ -1e-12*N0
                @test kinetic_energy(vm) ≥ -1e-12*E0
            end
        end
    end

    @testset "a folded backtrace is split into ordered substeps" begin
        function fold_vm(; chunks = 1)
            dx, dt = 0.1, 0.09
            pe = collect(-12.0:0.05:12.0)
            pml = FDTD1D.PML(; N = 5, σ_max = 1.0, Δx = dx, Δt = dt)
            f = zeros(length(pe) - 1, 1); f[findfirst(==(8.15), pe), 1] = 1
            s = Species(:e; charge = 1.0, mass = 1.0, edges = pe, f)
            vm = VlasovMaxwell(; Δx = dx, Δt = dt, N = 100, x_min = 0.0, pml,
                               source = (y = (t, x) -> 0.0, z = (t, x) -> 0.0),
                               plasma_cells = 21:21, species = [s], cut = 0.0, chunks)
            sp = only(vm.species)
            sp.A2 .= [0.0, 100.0]
            vm.ex .= 0.0
            return vm, sp
        end
        vm, sp = fold_vm()
        iΔx = 10.0
        # The original one-step feet are not ordered: both p = -1.6 and
        # p = 3.7 map into the support near p = 8.15. The bound triggers two
        # substeps, whose feet are ordered on the grid.
        @test VMM._pstep_count(sp, 0.09, iΔx) == 2
        feet = [VMM._foot(sp, e, 0.0, 0.0, 100.0, 0.045, iΔx) for e in eachindex(sp.pe)]
        @test issorted(feet)
        N0 = sum(density(vm, 1))*vm.Δx
        VMM.psweep!(vm, sp, 0.09)
        @test sum(density(vm, 1))*vm.Δx + sp.lost_p ≈ N0 atol = 1e-13
        # It is the two substeps of the same sweep.
        vm2, sp2 = fold_vm()
        VMM.psweep!(vm2, sp2, 0.045)
        VMM.psweep!(vm2, sp2, 0.045)
        @test sp.f == sp2.f
    end

    @testset "momentum-end losses limit Gauss's law" begin
        # Charge removed through the momentum ends changes a column's charge
        # without changing Eₓ: the residual is the charge removed, not round-off.
        dx, dt = 0.1, 0.08
        pml = FDTD1D.PML(; N = 5, σ_max = 1.0, Δx = dx, Δt = dt)
        f = zeros(4, 51); f[4, 26] = 1
        s = Species(:e; charge = 1.0, mass = 1.0, edges = [-2.0, -1.0, 0.0, 1.0, 2.0], f)
        vm = VlasovMaxwell(; Δx = dx, Δt = dt, N = 100, x_min = 0.0, pml,
                           source = (y = (t, x) -> 0.0, z = (t, x) -> 0.0),
                           plasma_cells = 21:71, species = [s], cut = 0.0, chunks = 1)
        step!(vm)
        sp = only(vm.species)
        @test sp.lost_p > 0
        r = gauss_residual(vm)
        @test 0 < r ≤ sp.lost_p + sp.flushed + 1e-14
    end

    @testset "the momentum backtrace is second order" begin
        # The single-edge backtrace against an RK4 reference trajectory for
        # the frozen force dp/dt = F(p), over a fixed interval T.
        gm1(u) = u/(1 + sqrt(1 + u))
        F(p, E, A2l, A2r, iΔx) = E - (gm1(p*p + A2r) - gm1(p*p + A2l))*iΔx
        function reference(p0, T, E, A2l, A2r, iΔx; n = 4000)
            h = -T/n
            q = p0
            for _ in 1:n
                k1 = F(q, E, A2l, A2r, iΔx)
                k2 = F(q + h/2*k1, E, A2l, A2r, iΔx)
                k3 = F(q + h/2*k2, E, A2l, A2r, iΔx)
                k4 = F(q + h*k3, E, A2l, A2r, iΔx)
                q += h*(k1 + 2k2 + 2k3 + k4)/6
            end
            return q
        end
        E, A2l, A2r, iΔx, p0, T = 0.2, 0.1, 1.3, 10.0, 1.0, 0.2
        ref = reference(p0, T, E, A2l, A2r, iΔx)
        err(m) = begin
            q = p0
            for _ in 1:m
                q = VMM._foot_at(q, E, A2l, A2r, T/m, iΔx)
            end
            abs(q - ref)
        end
        e5, e10, e20 = err(5), err(10), err(20)
        println("  backtrace errors: ", e5, ", ", e10, ", ", e20)
        @test e5 > 1e-4
        @test e5/e10 > 3.5
        @test e10/e20 > 3.5
    end

    @testset "full-step refinement on a nonuniform plateau" begin
        # Jointly refine Δx, Δp and Δt on the plateau with nonuniform a. The
        # momentum backtrace is second order, but the full step's error falls
        # only about first order here (measured orders 0.82 and 0.72), because
        # the x flux is explicit from the step's start; the docstring states
        # this qualification rather than claiming second order for the step.
        function plateau_grid(r)
            T, nsteps = 0.1, 8r
            dx, dt = 0.1/r, T/nsteps
            Nc = 61r
            k0 = 20r + 1
            N = k0 + Nc + 20
            pml = FDTD1D.PML(; N = 5, σ_max = 1.0, Δx = dx, Δt = dt)
            dp = 0.005/r
            pe = collect(-4.0:dp:4.0)
            pc = pe[1:end-1] .+ dp/2
            fx = [(2.0 + (c - 1)*dx >= 3.5 - 1e-12 && 2.0 + c*dx <= 6.6 + 1e-12) ? 1.0 : 0.0
                  for c in 1:Nc]
            f = Float64.(abs.(pc) .< 2.5) * fx'
            s = Species(:e; charge = 1.0, mass = 1.0, edges = pe, f)
            vm = VlasovMaxwell(; Δx = dx, Δt = dt, N, x_min = 0.0, pml,
                               source = (y = (t, x) -> 0.0, z = (t, x) -> 0.0),
                               plasma_cells = k0:k0+Nc-1,
                               species = [s, Species(:b; charge = -1.0, mass = 1.0,
                                                     edges = pe, f)],
                               cut = 0.0, chunks = 1)
            faces = [2.0 + (e - 1)*dx for e in 1:Nc+1]
            vm.a .= [1 + tanh((x - 5.05)/0.1) for x in faces]
            cols = [c for c in 1:Nc
                    if 2.0 + (c - 1)*dx >= 5.0 - 1e-12 && 2.0 + c*dx <= 5.1 + 1e-12]
            j = [j for j in 1:length(pe)-1
                 if pe[j] >= -1e-12 && pe[j+1] <= 1 + 1e-12]
            for _ in 1:nsteps
                step!(vm)
            end
            return sum(distribution(vm, 1)[j, cols])/length(cols)*dp
        end
        e1, e2, e4 = abs(plateau_grid(1) - 1), abs(plateau_grid(2) - 1),
                     abs(plateau_grid(4) - 1)
        println("  plateau grid refinement errors: ", e1, ", ", e2, ", ", e4,
                "; orders ", log2(e1/e2), ", ", log2(e2/e4))
        @test e1 > 1e-4
        @test e1/e2 > 1.3
        @test e2/e4 > 1.3
    end

    # Bit for bit, the tallies of what left the grid included: the default
    # number of chunks follows the threads, and so would any difference.
    @testset "chunks do not change the answer, $scheme" for scheme in (PFCScheme(), SplineScheme())
        tallies(vm) = [(s.lost_x, s.lost_x_energy, s.lost_p, s.lost_p_energy, s.flushed)
                       for s in vm.species]
        a = small_foil(; a0 = 2.0, ξ = 0.3, scheme, chunks = 1)[1]
        b = small_foil(; a0 = 2.0, ξ = 0.3, scheme, chunks = 7)[1]
        for _ in 1:300
            step!(a); step!(b)
        end
        @test distribution(a, 1) == distribution(b, 1)
        @test a.ex == b.ex
        @test a.mesh.ey == b.mesh.ey
        @test tallies(a) == tallies(b)
        @test any(t -> t[3] != 0 && t[5] != 0, tallies(a))    # there was something to add
    end

    @testset "the spline's momentum sweep loses nothing it holds" begin
        # A field-free foil far from the momentum grid's ends: only the initial
        # Maxwellian's tails, below `cut` and flushed at the first sweep, cross
        # them (2e-21 of the electrons, 3e-18 of the ions). The spline's ringing
        # outside a column's support was dropped and counted as lost as well:
        # −1.9e-13 of the electrons and −8.6e-16 of the ions by 400 steps.
        vm = small_foil(; a0 = 0.0, scheme = SplineScheme())[1]
        N0 = [sum(density(vm, i))*vm.Δx for i in eachindex(vm.species)]
        for _ in 1:400
            step!(vm)
        end
        for (i, s) in enumerate(vm.species)
            @test 0 ≤ s.lost_p < 1e-16*N0[i]
            @test s.lost_p_energy ≥ 0
        end
    end

    @testset "the plasma and the probes are placed where the budget holds" begin
        vm, meta = small_foil(; a0 = 0.0)
        N, npml = meta.N, meta.npml
        build(; kw...) = VlasovMaxwell(; Δx = vm.Δx, Δt = vm.Δt, N, x_min = vm.x_min,
                                       pml = FDTD1D.PML(; N = npml, σ_max = 1.0, Δx = vm.Δx, Δt = vm.Δt),
                                       source = (y = (t, x) -> 0.0, z = (t, x) -> 0.0),
                                       species = Species[], kw...)
        # every face of the plasma an interior node, `npml + 2 : N − npml`: the
        # last one at `N − npml + 1`, the layer's first node, is refused, and
        # for the reason of the layer, not of the probes
        @test_throws "absorbing layer" build(; plasma_cells = (N - npml - 20):(N - npml))
        @test_throws "probes" build(; plasma_cells = (N - npml - 20):(N - npml - 1))
        @test_throws "absorbing layer" build(; plasma_cells = (npml + 1):(npml + 20))
        # the default left probe, `npml + 4`, inside a plasma that starts at the source
        @test_throws "probes" build(; plasma_cells = (npml + 2):(npml + 20))
        # probes past the source's cell, ahead of the plasma and behind it
        cells = (npml + 30):(N - npml - 30)
        @test build(; plasma_cells = cells) isa VlasovMaxwell
        @test_throws ArgumentError build(; plasma_cells = cells, probes = (npml + 3, N - npml - 2))
        @test_throws ArgumentError build(; plasma_cells = cells, probes = (npml + 40, N - npml - 2))
        @test_throws ArgumentError build(; plasma_cells = cells, probes = (npml + 4, N - npml - 40))
        @test_throws ArgumentError build(; plasma_cells = cells, probes = (npml + 4, N - npml + 1))
    end

    @testset "the step works in the data's type" begin
        function build(::Type{T}) where {T}
            Δx = T(2π/400); Δt = T(0.9)*Δx
            pml = FDTD1D.PML(; N = 50, σ_max = T(20), Δx, Δt)
            src = (y = (t, x) -> -T(0.5)*exp(-((t - 6)/3)^2)*sin(t - 6), z = (t, x) -> zero(T))
            e = momentum_edges(; pmin = -3.0, pmax = 3.0, Δp = 0.01, core = 0.3, ratio = 1.05, Δpmax = 0.1)
            fe = maxwellian(e, 0.002; n = 10.0)
            prof = [abs(c - 50) < 10 ? 1.0 : 0.0 for c in 1:100]
            sp = [Species(:e; charge = -1, mass = 1, edges = T.(e), f = T.(fe*prof'))]
            return VlasovMaxwell(; Δx, Δt, N = 600, x_min = zero(T), pml, source = src,
                                 plasma_cells = 250:349, species = sp, chunks = 1)
        end
        for T in (Float64, Float32)
            vm = build(T)
            N0 = sum(density(vm, 1))*vm.Δx
            peak = zero(T)
            for _ in 1:1500
                step!(vm)
                peak = max(peak, maximum(abs, vm.mesh.ey))
            end
            s = vm.species[1]
            drift = (sum(density(vm, 1))*vm.Δx + s.lost_x + s.lost_p + s.flushed - N0)/N0
            @test eltype(s.f) === T && eltype(vm.mesh.ey) === T && eltype(vm.ex) === T
            @test abs(drift) < 50eps(T)*length(s.pc)          # 2e-6 in Float32, 2e-15 in Float64
            @test peak > 0.3                                  # the pulse came through
        end
    end

    @testset "a Coulomb explosion conserves energy" begin
        # Electrons alone: a field of `n l` at the start, all of it turned into
        # kinetic energy as the foil explodes. No laser, so the budget closes on
        # the plasma's own two terms.
        # A window wide enough that no electron leaves it in the time run.
        vm, meta = laser_foil(; a0 = 0.0, ions = false, ξ = 0.5, chunks = 1, x_um = (-2.0, 2.0),
                              plasma_um = (-1.5, 1.6), pml_um = 0.4,
                              electron_grid = (pmin = -200.0, pmax = 200.0))
        E0 = kinetic_energy(vm) + longitudinal_energy(vm)
        for _ in 1:500
            step!(vm)
        end
        s = vm.species[1]
        E = kinetic_energy(vm) + longitudinal_energy(vm) + s.lost_x_energy + s.lost_p_energy
        println("  Coulomb explosion: field share at the start 1, now ",
                longitudinal_energy(vm)/E0, "; energy drift ", (E - E0)/E0)
        @test s.lost_x == 0 && s.lost_p == 0         # nothing has left the grid
        @test longitudinal_energy(vm) < 0.5*E0       # the explosion has happened
        @test abs(E - E0)/E0 < 1e-3
    end

    # The accuracy claims of `docs/src/verification.md`, "The relativistic laser
    # and foil": step 10's own setup, behind VASILEK_EXTENDED.
    @testset "extended: the laser and the foil" begin
        if get(ENV, "VASILEK_EXTENDED", "0") != "1"
            @info "laser-and-foil verification skipped; set VASILEK_EXTENDED=1 to run it"
            @test_skip "VASILEK_EXTENDED=1" == "set"
        else
            @testset "the pulse in vacuum" begin
                # Δx = 2 nm, 400 cells per wavelength, Courant number 0.937.
                r = vacuum_check()
                τp = r.meta.τp
                println("  vacuum: W_inc/formula − 1 = ", r.W_inc/r.W_formula - 1,
                        ", W(t₂)/W_inc − 1 = ", r.W_t2/r.W_inc - 1, ", G² leak ", r.G2_t2/r.W_inc,
                        ", peak ", r.amplitude, ", FWHM ", r.fwhm_fs, " fs, t_peak ", r.t_peak_fs,
                        " fs, layer ", r.R_layer)
                @test abs(r.W_inc/r.W_formula - 1) < 5e-4          # 1.3e-4
                @test abs(r.W_t2/r.W_inc - 1) < 1e-4               # 2.1e-6; README asks 5e-3
                @test r.G2_t2/r.W_inc < 1e-8                       # 8.5e-10
                # CEP 0 puts a node of the carrier on the envelope's peak: the
                # largest sample is a quarter cycle off it
                @test abs(r.amplitude - exp(-(π/2/τp)^2)) < 1e-4   # 0.99490 both
                @test abs(r.fwhm_fs - 11) < 0.01                   # 10.9991
                tf = 2τp*r.meta.u.T + 20/C_UM_PER_FS
                @test abs(r.t_peak_fs - tf) < 0.02                 # −0.007 fs, the source's 1.2Δx
                @test abs(r.phase_yee) < 1e-3                      # 2.0e-4 rad over 20 µm
                @test r.R_layer < 1e-10                            # 2.3e-13
            end

            @testset "linear reflection and transmission" begin
                # a₀ = 1e-3 on 10, 30 and 90 nm at 40 n_c, ions free, 1 keV. The
                # foil expands for 85 fs before the pulse's peak, the thinnest by
                # more than its thickness, so the reference is Fresnel's layer
                # stack of the run's own electron profile, averaged over the pulse.
                # Measured: R +0.16%, +0.24%, +0.25%; T +0.36%, +0.49%, +1.0%.
                for l in (10.0, 30.0, 90.0)
                    q = fresnel_check(l)
                    println("  Fresnel, $l nm: R = ", q.R, " against ", q.profile[1], ", T = ", q.T,
                            " against ", q.profile[2], ", R + T − 1 = ", q.R + q.T - 1,
                            ", front at ", q.v_front, " c, Gauss residual ", q.gauss_rel)
                    @test abs(q.R/q.profile[1] - 1) < 4e-3
                    @test abs(q.T/q.profile[2] - 1) < 2e-2
                    # a surface coming at the pulse returns more than it got:
                    # R + T − 1 is positive and under the Doppler bound 2|v|
                    @test 0 ≤ q.R + q.T - 1 ≤ 2*abs(q.v_front)
                    @test abs(q.areal - 1) < 2e-3
                end
            end

            @testset "nonlinear budget closes" begin
                # a₀ = 20, ξ = 0.972 at 4 nm with the wide ion grid: balance
                # 1.00011, residual +9.6e-5, ion momentum-end loss 0, Gauss
                # residual 4.1e-10 of max Eₓ.
                n = foil_transmission(; dx_nm = 4.0)
                println("  a₀ = 20, ξ = 0.972, 4 nm: T = ", n.T, " R = ", n.R, ", balance ", n.balance,
                        ", residual ", n.residual, ", Gauss residual ", n.gauss_rel,
                        ", ion lost_p fraction ", n.lost_p_frac[2])
                @test abs(n.balance - 1) < 5e-3
                @test abs(n.residual) < 5e-3
                @test n.vm.species[1].lost_p == 0
                @test n.lost_p_frac[2] < 1e-4              # measured 0
                @test n.gauss_rel < 1e-8                   # measured 4.1e-10
                @test 0.7 < n.T < 0.8                      # 0.7480
            end
        end
    end
end
