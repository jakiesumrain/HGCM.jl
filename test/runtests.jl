using Test
using HGCM

@testset "Joint flash-profile fitting" begin
    profile = [exp(-(x^2 + y^2) / 2) for x in -3:3, y in -3:3]
    fit = FlashFit(profile; min_amplitude=28)
    settings = Settings(threshold=15, min_area=2, overlap_area=10, flash_fit=fit)
    @test settings.overlap_method === :profile
    image = fill(60.0, 35, 27)
    image[10:16, 11:17] .+= 140 .* profile
    image[13:19, 11:17] .+= 105 .* profile
    image[26:27, 20] .= 100 # An isolated component below overlap_area.

    expected = nothing
    for labeling in (:stock, :runs, :tiled)
        workspace = Workspace(; labeling, tiles=3)
        hits = centroid!(Detection[], workspace, image, settings; background=60)
        hit1, hit2 = sort(filter(hit -> hit.method === :profile, hits); by=hit -> hit.x)
        @test hit1.x ≈ 13 atol=0.25
        @test hit2.x ≈ 16 atol=0.25
        @test hit1.y ≈ 14 atol=0.25
        @test hit2.y ≈ 14 atol=0.25
        @test hit1.weight ≈ 140 atol=12
        @test hit2.weight ≈ 105 atol=12
        @test hit1.area == hit2.area >= 10
        @test only(filter(hit -> hit.method === :moment, hits)).area == 2
        expected === nothing && (expected = copy(hits))
        @test hits == expected

        streamed = Detection[]
        foreach_detection!(workspace, image, settings; background=60) do hit
            push!(streamed, hit)
        end
        @test streamed == hits
        @test isempty(centroid!(hits, workspace, fill(60.0, size(image)), settings; background=60))
    end

    @test_throws ArgumentError FlashFit(zeros(3, 3); min_amplitude=10)
    @test_throws ArgumentError FlashFit(ones(4, 3); min_amplitude=10)
    @test_throws ArgumentError FlashFit(profile; min_amplitude=10, subpixels=0)
    @test_throws ArgumentError Settings(threshold=15, overlap_area=10, overlap_method=:invalid)
    @test_throws ArgumentError Settings(threshold=15, overlap_area=10, overlap_method=:gradient, flash_fit=fit)

    ws = Workspace()
    uncalibrated = Settings(threshold=15, min_area=2, overlap_area=length(image))
    @test uncalibrated.overlap_method === :profile
    output = copy(expected)
    @test_throws ArgumentError centroid!(output, ws, image, uncalibrated; background=60)
    @test output == expected
    @test_throws ArgumentError foreach_detection!(_ -> error("Unexpected detection"),
                                                   ws, image, uncalibrated; background=60)
    @test isempty(centroid!(output, ws, zeros(0, 0), uncalibrated))
    gradient = Settings(threshold=15, min_area=2, overlap_area=10, overlap_method=:gradient)
    @test any(hit -> hit.method === :gradient, centroid!(output, ws, image, gradient; background=60))
    @test isempty(centroid!(output, ws, fill(60.0, size(image)), gradient; background=60))
    moments = Settings(threshold=15, min_area=2, overlap_area=length(image) + 1)
    @test [hit.method for hit in centroid!(output, ws, image, moments; background=60)] ==
          [:moment, :moment]

    # Reuse the same fit workspace across regions of different sizes and strides.
    growing = fill(60.0, 40, 45)
    growing[2:39, 3:43] .= 78
    growing[1:35, 1:27] .+= image .- 60
    for input in (image, growing, image)
        fresh = centroid!(Detection[], Workspace(), input, settings; background=60)
        @test isequal(centroid!(output, ws, input, settings; background=60), fresh)
    end
end

@testset "One-versus-two flash fitting" begin
    profile = [exp(-(x^2 + y^2) / (2 * 1.3^2)) for x in -4:4, y in -4:4]
    single = fill(60.0, 34, 29)
    single[12:20, 11:19] .+= 145 .* profile
    pair = copy(single)
    pair[14:22, 11:19] .+= 90 .* profile
    @test count(i -> pair[i] > 75 && HGCM.flash_seed(pair, Tuple(i)...),
                CartesianIndices(pair)) == 1

    settings(gain; overlap_method=:profile) = Settings(; threshold=15, min_area=2, overlap_area=9,
        overlap_method,
        flash_fit=FlashFit(profile; min_amplitude=46, min_separation=1.5,
                           split_min_rms_gain=gain))
    workspace = Workspace()
    hits = Detection[]
    @test length(centroid!(hits, workspace, pair, settings(Inf); background=60)) == 1
    @test length(centroid!(hits, workspace, pair, settings(100); background=60)) == 1
    prototype = settings(4)
    @test length(centroid!(hits, workspace, pair, prototype; background=60)) == 2
    sorted = sort(hits; by=hit -> hit.x)
    @test getproperty.(sorted, :x) == [16.0, 18.0]
    @test getproperty.(sorted, :y) == [15.0, 15.0]
    @test getproperty.(sorted, :weight) ≈ [145.0, 90.0]
    @test all(hit -> hit.method === :profile && hit.area == sorted[1].area, sorted)
    streamed = Detection[]
    foreach_detection!(hit -> push!(streamed, hit), workspace, pair, prototype; background=60)
    @test streamed == hits
    @test length(centroid!(hits, workspace, single, prototype; background=60)) == 1
    @test isempty(centroid!(hits, workspace, fill(60.0, size(pair)), prototype; background=60))
    @test_throws ArgumentError FlashFit(profile; min_amplitude=46, split_min_rms_gain=0)

    joint = settings(Inf; overlap_method=:joint_profile)
    @test length(centroid!(hits, workspace, pair, joint; background=60)) == 1
    joint_split = settings(4; overlap_method=:joint_profile)
    @test length(centroid!(hits, workspace, pair, joint_split; background=60)) == 2
    joint_hits = sort(hits; by=hit -> hit.x)
    @test getproperty.(joint_hits, :x) == [16.0, 18.0]
    @test getproperty.(joint_hits, :weight) ≈ [145.0, 90.0] atol=0.05
    @test workspace.joint_windows === nothing
    optimized = Settings(threshold=15, min_area=2, overlap_area=9,
        overlap_method=:joint_profile, flash_fit=FlashFit(profile; min_amplitude=46,
            split_min_rms_gain=4, joint_solver=:optimized))
    @test isequal(centroid!(Detection[], workspace, pair, optimized; background=60), hits)
    @test length(workspace.joint_windows) == 2
    gram = Settings(threshold=15, min_area=2, overlap_area=9,
        overlap_method=:joint_profile, flash_fit=FlashFit(profile; min_amplitude=46,
            split_min_rms_gain=4, joint_solver=:gram))
    result = centroid!(Detection[], workspace, pair, gram; background=60)
    @test workspace.joint_windows isa HGCM.JointGram
    @test [(h.x,h.y,h.area,h.method) for h in result] == [(h.x,h.y,h.area,h.method) for h in hits]
    @test getproperty.(result, :weight) ≈ getproperty.(hits, :weight) rtol=1e-12
    @test isequal(centroid!(Detection[], workspace, pair, optimized; background=60), hits)
    @test workspace.joint_windows isa Vector{HGCM.JointWindow}
end

@testset "Joint amplitude cache follows positions, masks and calibration" begin
    @test_throws ArgumentError FlashFit(ones(3, 3); min_amplitude=10, joint_solver=:unknown)
    workspace = Workspace()
    for (radius, grid) in ((5, 4), (3, 1), (7, 3))
        profile = [exp(-(x^2+y^2)/4) for x in -radius:radius, y in -4:4]
        fit = FlashFit(profile; min_amplitude=10, subpixels=grid, joint_solver=:optimized)
        residual = [sin(x-y) + x/3 for x in 1:25, y in 1:21]
        for missing in (0, 1, 15)
            residual[1:missing, :] .= NaN
            total, n = HGCM.joint_residual_stats(residual)
            for x in (1, 9, 13, 24), y in (1, 11, 20), dx in 0:grid-1
                peak = HGCM.FittedFlash(x*grid + dx, y*grid, 17.25)
                window = HGCM.joint_window(residual, fit, peak, n, 1)
                expected = HGCM.joint_score(residual, fit, peak.qx, peak.qy, total, n, peak.amplitude)
                @test HGCM.cached_joint_score(residual, fit, window, total, n, peak.amplitude) === expected
                a, b = copy(residual), copy(residual)
                HGCM.update_residual!(a, fit, peak, -1)
                HGCM.update_joint_residual!(b, fit, window, peak.amplitude)
                @test isequal(a, b)
            end
        end
        image = [60 + 130exp(-((x-2)^2+(y-9)^2)/4) + 120exp(-((x-6)^2+(y-9)^2)/4)
                 for x in 1:24, y in 1:20]
        image[10:11, 9] .= 120 # Neighboring group inside the template window.
        for saturation in (Inf, 173.0), gain in (Inf, 4.0)
            function detect(solver)
                f = FlashFit(profile; min_amplitude=30, subpixels=grid, saturation,
                             split_min_rms_gain=gain, joint_solver=solver)
                s = Settings(threshold=20, min_area=2, overlap_area=8,
                             overlap_method=:joint_profile, flash_fit=f)
                centroid!(Detection[], workspace, image, s; background=60)
            end
            @test isequal(detect(:optimized), detect(:reference))
            gram, ref = detect(:gram), detect(:reference)
            @test [(h.x,h.y,h.area,h.method) for h in gram] == [(h.x,h.y,h.area,h.method) for h in ref]
            @test getproperty.(gram, :weight) ≈ getproperty.(ref, :weight) rtol=1e-11
        end
    end
end

@testset "Gram correlations use the calibrated grid and detector orientation" begin
    # A nonsymmetric rectangle exposes reversed offsets and transposed axes.
    profile = [Float64(x*x + x*y + y) for x in 1:3, y in 1:5]
    for solver in (:reference, :optimized)
        fit = FlashFit(profile; min_amplitude=5, joint_solver=solver)
        @test all(k -> k.correlations === nothing, fit.kernels)
    end
    for grid in (1, 2, 3, 4, 8)
        fit = FlashFit(profile; min_amplitude=5, subpixels=grid, joint_solver=:gram)
        kernels = fit.kernels
        w, h = size(kernels[1].pixels)
        @test all(k -> size(k.correlations) == (2w-1, 2h-1, grid^2), kernels)
        # Check every phase pair and displacement on the odd grid, plus
        # extreme phases on the other grids. Accumulate in detector order.
        indices = grid == 3 ? eachindex(kernels) : unique([1,grid,grid^2])
        for i in indices, j in indices, dy in 1-h:h-1, dx in 1-w:w-1
            a, b = kernels[i], kernels[j]
            expected = 0.0
            for y in 1:h, x in 1:w
                checkbounds(Bool, b.pixels, x-dx, y-dy) || continue
                expected += a.pixels[x,y]*b.pixels[x-dx,y-dy]
            end
            @test a.correlations[w+dx,h+dy,j] === expected
        end
    end
end

@testset "Gram lookup falls back for masks, cropped windows and costly tables" begin
    for (grid, side) in ((10, 11), (1, 131))
        fit = FlashFit(ones(side, side); min_amplitude=5, subpixels=grid, joint_solver=:gram)
        @test all(k -> k.correlations === nothing, fit.kernels)
    end
    for grid in (4, 10)
        fit = FlashFit(ones(11,11); min_amplitude=5, subpixels=grid, joint_solver=:gram)
        for (x, masked) in ((10,false), (1,false), (10,true), (24,false))
            r = zeros(32, 24)
            masked && (r[11,10] = NaN)
            a, b = [HGCM.gram_site(r, fit, HGCM.FittedFlash(grid*u+1,grid*10-1,5.0),
                                   count(isfinite, r), i) for (i,u) in enumerate((10,x))]
            @test (a.phase_index == 0) == masked
            @test (b.phase_index == 0) == (masked || x == 1)
            for (u,v) in ((a,b), (b,a))
                table = u.phase_index == 0 ? nothing : fit.kernels[u.phase_index].correlations
                @test HGCM.gram_overlap(r, fit, u, v, table) === HGCM.direct_gram_overlap(r, fit, u, v)
            end
        end
    end
end

@testset "Active amplitudes respond to distant changes in background" begin
    profile = zeros(3, 3)
    profile[2, 2] = 1
    gram = FlashFit(profile; min_amplitude=1, subpixels=1, joint_solver=:gram)
    active = FlashFit(profile; min_amplitude=1, subpixels=1, joint_solver=:active)
    data = zeros(34, 18)
    sites = [(x,y) for y in 3:4:15 for x in 3:4:31]
    data[sites[1]...] = 2
    data[sites[2]...] = 2000
    # The weak site projects to zero at first. Removing the bright site
    # lowers the mean enough to activate it, even with no shared pixels.
    total, n = HGCM.joint_residual_stats(data)
    @test total/n > data[sites[1]...]
    function solve(fit, count, ws)
        g = HGCM.begin_gram_group!(ws)
        peaks = [HGCM.FittedFlash(x,y,0.0) for (x,y) in sites[1:count]]
        owners = zeros(Int, size(data))
        for (i,p) in enumerate(peaks)
            owners[p.qx,p.qy] = i
        end
        r = copy(data)
        t = HGCM.fit_joint_amplitudes!(r, owners, peaks, fit, total, n, g)
        @test isempty(g.rows[1])
        return t, r, getproperty.(peaks, :amplitude)
    end
    ws = Workspace()
    @test isequal(solve(active,31,ws), solve(gram,31,Workspace()))
    @test ws.joint_windows.coordinates === nothing
    t, r, a = solve(active,32,ws)
    @test length(ws.joint_windows.coordinates) == 32
    @test a[1] ≈ 2 atol=0.001
    @test a[2] ≈ 2000 atol=0.001
    @test all(iszero, a[3:end])
    @test t ≈ sum(r) atol=1e-10
    @test maximum(abs, r) < 0.001
    @test isequal(solve(gram,32,ws), solve(gram,32,Workspace()))
end

@testset "Active joint solver reuses scratch and keeps worker order" begin
    profile = [exp(-(x^2+y^2)/4) for x in -4:4, y in -4:4]
    frame = zeros(90,48)
    for x in 5:6:83, y in 5:6:41
        frame[x-4:x+4,y-4:y+4] .+= (100 + mod(x*y, 70)) .* profile
    end
    # Keep the flashes in one group and mask individual saturated samples.
    frame[4:84,4:42] .+= 12
    ws = Workspace()
    parallel = ParallelWorkspace(workers=2, tiles=4)
    for gain in (Inf,4.0)
        fit = FlashFit(profile; min_amplitude=30, saturation=175,
                       split_min_rms_gain=gain, joint_solver=:active)
        settings = Settings(threshold=10, min_area=2, overlap_area=10,
                            overlap_method=:joint_profile, flash_fit=fit)
        expected = centroid!(Detection[], ws, frame, settings)
        @test length(expected) >= HGCM.ACTIVE_MIN_SITES
        @test ws.joint_windows.coordinates !== nothing
        @test all(h -> isfinite(h.weight) && h.weight >= 30, expected)
        for input in (frame, zero(frame), frame)
            out = [Detection[] for _ in parallel.workers]
            foreach_detection_parallel!([h -> push!(v,h) for v in out], parallel, input, settings)
            @test isequal(vcat(out...), input === frame ? expected : Detection[])
        end
    end
end

@testset "Spatial Gram builds preserve the ordered amplitude solve" begin
    # Include cropped supports, masked overlaps, stationary and moved sites,
    # retired owners, reoccupied slots and a change of build strategy.
    for (rx, grid) in ((3, 1), (5, 4), (7, 3))
        profile = [exp(-(x^2 + y^2)/6) for x in -rx:rx, y in -4:4]
        fit = FlashFit(profile; min_amplitude=3, joint_solver=:spatial, subpixels=grid)
        r = [80 + sin(x + 3y) for x in 1:48, y in 1:40]
        r[12:18, 7:10] .= NaN
        total, n = HGCM.joint_residual_stats(r)
        a, b = Workspace(), Workspace()
        serial = HGCM.begin_gram_group!(a)
        parallel = HGCM.begin_gram_group!(b, 4)
        for (len, moved, gap) in ((150, false, 0), (150, true, 7), (150, true, 0),
                                  (127, false, 2), (128, true, 0), (128, false, 1))
            owners = zeros(Int, size(r))
            peaks = HGCM.FittedFlash[]
            for i in 1:len
                x, y = 1 + 3 * mod(i-1, 15), 1 + 4 * div(i-1, 15)
                x += moved && isodd(i)
                push!(peaks, HGCM.FittedFlash(grid*x, grid*y, Float64(i)))
                gap > 0 && i % gap == 0 && continue
                owners[x, y] = i
            end
            function solve(g)
                data, points = copy(r), copy(peaks)
                t = HGCM.fit_joint_amplitudes!(data, owners, points, fit, total, n, g)
                return t, data, points
            end
            @test isequal(solve(serial), solve(parallel))
            @test serial.active == parallel.active
            for i in serial.active
                @test sort(serial.rows[i]; by=e -> e.neighbor) == sort(parallel.rows[i]; by=e -> e.neighbor)
            end
        end
        @test HGCM.begin_gram_group!(b).workers == 1
    end
end

@testset "Spatial split proposals keep temporary owners and compact in order" begin
    profile = [exp(-(x^2+y^2)/(2 * 1.3^2)) for x in -4:4, y in -4:4]
    fit = FlashFit(profile; min_amplitude=46, split_min_rms_gain=4, joint_solver=:spatial)
    residual = zeros(105, 108)
    members = trues(size(residual))
    peaks, active = HGCM.FittedFlash[], Int[]
    owners = zeros(Int, size(residual))
    for x in 10:16:90, y in 10:16:90
        # Leave gaps in the owner list. Alternate hidden pairs and singles.
        push!(peaks, HGCM.FittedFlash(4x, 4y, 0.0))
        pair = isodd(length(active))
        peak = HGCM.FittedFlash(4x + (pair ? 3 : 0), 4y, pair ? 185.0 : 145.0)
        push!(peaks, peak)
        push!(active, length(peaks))
        owners[HGCM.anchor(peak.qx,fit), y] = length(peaks)
        residual[x-4:x+4, y-4:y+4] .+= 145 .* profile
        pair && (residual[x-2:x+6, y-4:y+4] .+= 90 .* profile)
        HGCM.update_residual!(residual, fit, peak, -1)
    end
    r, o, p = copy(residual), copy(owners), copy(peaks)
    HGCM.split_flashes!(r, o, p, members, fit, HGCM.compact_split_score)
    @test length(p) > length(peaks)
    plan = HGCM.RefinementPlan()
    for workers in (2, 4, 2)
        data, ids, points = copy(residual), copy(owners), copy(peaks)
        HGCM.spatial_splits!(plan, active, data, ids, points, members, fit, workers)
        @test isequal((data, ids, points), (r, o, p))
    end
end

@testset "Spatial joint callbacks match active across schedules and workspace reuse" begin
    profile = [exp(-(x^2+y^2)/4) for x in -4:4, y in -4:4]
    frame = zeros(130, 85)
    frame[4:105, 4:74] .= 12
    for x in 6:6:102, y in 6:6:72
        frame[x-4:x+4, y-4:y+4] .+= (100 + mod(x*y, 70)) .* profile
    end
    frame[118:126, 10:18] .= 120 .* profile
    frame[121:122, 80] .= 60
    frame[35, 35] = 500
    opts(solver) = Settings(threshold=10, min_area=2, overlap_area=10,
        overlap_method=:joint_profile, merge_radius=1.1,
        flash_fit=FlashFit(profile; min_amplitude=30, saturation=180,
                           split_min_rms_gain=4, joint_solver=solver))
    spatial, active = opts(:spatial), opts(:active)
    expected = centroid!(Detection[], Workspace(), frame, active)
    @test length(expected) > HGCM.MIN_SPATIAL_GRAM
    @test isequal(centroid!(Detection[], Workspace(), frame, spatial), expected)
    for schedule in (:static, :spatial), workers in (1, 2, 4)
        ws = ParallelWorkspace(; workers, tiles=4, scheduling=schedule)
        out = [Detection[] for _ in 1:workers]
        sinks = [h -> push!(v, h) for v in out]
        foreach_detection_parallel!(sinks, ws, frame, active)
        baseline = deepcopy(out)
        @test isequal(vcat(out...), expected)
        for settings in (spatial, active, spatial)
            foreach(empty!, out)
            foreach_detection_parallel!(sinks, ws, zero(frame), settings)
            @test all(isempty, out)
            foreach_detection_parallel!(sinks, ws, frame, settings)
            @test isequal(out, baseline)
        end
        if schedule == :spatial && workers > 1
            @test any(w -> w.joint_windows isa HGCM.JointGram &&
                           w.joint_windows.workers == min(workers, Threads.nthreads()), ws.workers)
        end
    end
end

@testset "Sparse Gram rows follow motion, masks and ownership" begin
    workspace = Workspace()
    for (radius, grid) in ((5, 4), (3, 1), (7, 3))
        profile = zeros(2radius+1, 11)
        profile[2:end-1, 2:10] .= [exp(-(x^2+y^2)/6) for x in 1-radius:radius-1, y in -4:4]
        fit = FlashFit(profile; min_amplitude=5, subpixels=grid, joint_solver=:gram)
        for masked in (false, true)
            g = HGCM.begin_gram_group!(workspace)
            data = [8 + sin(x-y) + 55exp(-((x-12)^2+(y-8)^2)/6) +
                    90exp(-((x-15)^2+(y-9)^2)/7) for x in 1:44, y in 1:18]
            masked && (data[11:14, 4:11] .= NaN)
            # Exercise a stationary site next to a moved site, a subpixel
            # shift, a pruned slot, its reuse and a new split candidate.
            for (x, shift, present, count) in ((12,0,true,4), (12,1,true,4), (26,0,true,4),
                                               (26,0,false,4), (26,0,true,5), (12,0,true,3))
                peaks = [HGCM.FittedFlash(grid*u+dx, grid*v, a) for (u,v,dx,a) in
                         ((x,8,shift,20.), (15,9,0,35.), (1,1,0,7.), (41,15,0,25.), (29,9,0,12.))]
                resize!(peaks, count)
                owners = zeros(Int, size(data))
                for (i, p) in enumerate(peaks)
                    i == 1 && !present && continue
                    owners[HGCM.anchor(p.qx,fit), HGCM.anchor(p.qy,fit)] = i
                end
                total, n = HGCM.joint_residual_stats(data)
                r, expected = copy(data), copy(data)
                reference = copy(peaks)
                old = HGCM.fit_joint_amplitudes!(expected, owners, reference, fit, total, n, nothing)
                new = HGCM.fit_joint_amplitudes!(r, owners, peaks, fit, total, n, g)
                @test new ≈ old rtol=1e-12
                @test getproperty.(peaks, :amplitude) ≈ getproperty.(reference, :amplitude) atol=1e-10
                @test isnan.(r) == isnan.(data)
                @test r[isfinite.(data)] ≈ expected[isfinite.(data)] rtol=1e-12
                @test g.active == collect((present ? 1 : 2):count)
                # Form each column independently on the full detector.
                columns = [zeros(size(data)) for _ in peaks]
                for i in g.active
                    p = peaks[i]
                    HGCM.update_residual!(columns[i], fit, HGCM.FittedFlash(p.qx,p.qy,1.), 1)
                    columns[i][isnan.(data)] .= 0
                end
                for i in g.active
                    row = g.rows[i]
                    @test allunique(e.neighbor for e in row)
                    @test all(e.neighbor in g.active && e.neighbor != i for e in row)
                    for j in g.active
                        i == j && continue
                        idx = findfirst(e -> e.neighbor == j, row)
                        value = isnothing(idx) ? 0.0 : row[idx].product
                        @test value ≈ sum(columns[i].*columns[j]) rtol=1e-13
                    end
                end
            end
        end
    end
end

@testset "Joint products preserve ordered amplitude and background updates" begin
    profile = [exp(-(x^2+y^2)/5) for x in -5:5, y in -3:3]
    fit = FlashFit(profile; min_amplitude=4, joint_solver=:optimized)
    cache = HGCM.JointWindow[]
    for distance in (12, 13, 19), masked in (0, 1, 2, 3)
        # At 12 pixels the windows share a column. At 13 they just clear.
        x2 = 8 + distance
        residual = [5 + 80exp(-((x-8)^2+(y-7)^2)/5) +
                        70exp(-((x-x2)^2+(y-7)^2)/5) + sin(x+y)
                    for x in 1:40, y in 1:16]
        isodd(masked) && (residual[9, 6] = NaN)
        masked >= 2 && (residual[x2-1, 8] = NaN)
        total, n = HGCM.joint_residual_stats(residual)
        # Candidate 2 has been pruned. Candidate 4 overlaps candidate 3.
        peaks = [HGCM.FittedFlash(4x+1, 28, 0.0) for x in (8, 15, x2, x2+3)]
        owners = zeros(Int, size(residual))
        owners[8, 7], owners[x2, 7], owners[x2+3, 7] = 1, 3, 4
        reference = copy(peaks)
        expected = copy(residual)
        old = HGCM.fit_joint_amplitudes!(expected, owners, reference, fit, total, n, nothing)
        new = HGCM.fit_joint_amplitudes!(residual, owners, peaks, fit, total, n, cache)
        @test HGCM.joint_pair_allowed(cache[1], cache[2]) == (distance >= 13)
        @test !HGCM.joint_pair_allowed(cache[2], cache[3])
        @test [w.index for w in cache[1:3]] == [1, 3, 4]
        @test reference[1].amplitude > 0 && reference[3].amplitude > 0
        @test old === new
        @test isequal(peaks, reference)
        @test isequal(residual, expected)
    end
end

@testset "Joint fitting skips only verified zero weights" begin
    profile = zeros(11, 11)
    profile[2:10, 2:10] .= [exp(-(x^2+2y^2)/8) for x in -4:4, y in -4:4]
    tail = copy(profile)
    tail[1, 6] = 1e-30
    @test !FlashFit(profile; min_amplitude=5).compact_joint
    @test !FlashFit(tail; min_amplitude=5, joint_solver=:optimized).compact_joint
    @test !FlashFit(ones(9, 11); min_amplitude=5, joint_solver=:optimized).compact_joint
    for grid in (1, 3, 4)
        fit = FlashFit(profile; min_amplitude=5, subpixels=grid, joint_solver=:optimized)
        @test fit.compact_joint
        for masked in (false, true)
            residual = [sin(x+y) + x/5 for x in 1:42, y in 1:20]
            masked && (residual[10, 9] = NaN)
            total, n = HGCM.joint_residual_stats(residual)
            for dx in 0:grid-1, dy in 0:grid-1
                # Use different phases in the two windows.
                a = HGCM.FittedFlash(10grid+dx, 10grid+dy, 7.5)
                b = HGCM.FittedFlash(30grid-dx, 10grid-dy, 9.0)
                wa = HGCM.joint_window(residual, fit, a, n, 1)
                wb = HGCM.joint_window(residual, fit, b, n, 2)
                @test wa.compact && wb.compact && HGCM.joint_pair_allowed(wa, wb)
                products = HGCM.joint_products(residual, fit, wa, wb)
                for (peak, window, product) in zip((a, b), (wa, wb), products)
                    for sign in (-1, 1)
                        full, compact = copy(residual), copy(residual)
                        HGCM.update_residual!(full, fit, peak, sign)
                        HGCM.update_joint_residual!(compact, fit, window, -sign*peak.amplitude)
                        @test isequal(compact, full)
                    end
                    expected = HGCM.joint_score(residual, fit, peak.qx, peak.qy, total, n, peak.amplitude)
                    @test HGCM.cached_joint_score(residual, fit, window, total, n, peak.amplitude) === expected
                    @test HGCM.joint_amplitude(product, window.sumk, window.norm2,
                                               total, n, peak.amplitude) === expected
                    clean = HGCM.clean_joint_trials(residual, fit, peak)
                    @test clean == !window.masked
                    @test HGCM.score_joint_trial(clean, residual, fit, peak.qx, peak.qy,
                                                 total, n, peak.amplitude) === expected
                end
            end
        end
    end

    # The current template is clear, but a shifted trial can reach the mask.
    fit = FlashFit(profile; min_amplitude=5, joint_solver=:optimized)
    residual = ones(20, 20)
    residual[17, 10] = NaN
    peak = HGCM.FittedFlash(40, 40, 1.0)
    @test !HGCM.clean_joint_trials(residual, fit, peak)
    edge = HGCM.FittedFlash(4, 40, 1.0)
    @test !HGCM.clean_joint_trials(residual, fit, edge)
    @test !HGCM.joint_window(residual, fit, edge, 399, 1).compact

    # Only 81 pixels are visible. This is enough for a 10×10 box but
    # below the minimum of 85 for the original 13×13 window.
    fill!(residual, NaN)
    residual[6:14, 6:14] .= profile[2:10, 2:10]
    total, n = HGCM.joint_residual_stats(residual)
    window = HGCM.joint_window(residual, fit, peak, n, 1)
    @test window.compact && window.masked
    @test iszero(window.norm2)
    @test HGCM.cached_joint_score(residual, fit, window, total, n, peak.amplitude) ===
          HGCM.joint_score(residual, fit, peak.qx, peak.qy, total, n, peak.amplitude)
end

@testset "Joint updates at the boundary of two shifted boxes" begin
    profile = zeros(11, 11)
    profile[2:10, 2:10] .= [exp(-(x^2+y^2)/8) for x in -4:4, y in -4:4]
    fit = FlashFit(profile; min_amplitude=3, joint_solver=:optimized)
    cache = HGCM.JointWindow[]
    for gap in (10, 11, 12), horizontal in (true, false), masked in (true, false)
        # The first phase extends right (or down), the second left (or up).
        # At gap 10 the boxes share one column (or row). At 11 they touch.
        dx, dy = horizontal ? (gap, 0) : (0, gap)
        x, y = 9+dx, 9+dy
        peaks = [HGCM.FittedFlash(37, 37, 15.0), HGCM.FittedFlash(4x-1, 4y-1, 20.0)]
        residual = [7 + sin(i+j) + 60exp(-((i-9)^2+(j-9)^2)/6) +
                    90exp(-((i-x)^2+(j-y)^2)/5) for i in 1:30, j in 1:30]
        masked && (residual[x, y+1] = NaN)
        owners = zeros(Int, size(residual))
        owners[9, 9], owners[x, y] = 1, 2
        total, n = HGCM.joint_residual_stats(residual)
        expected, reference = copy(residual), copy(peaks)
        old = HGCM.fit_joint_amplitudes!(expected, owners, reference, fit, total, n, nothing)
        new = HGCM.fit_joint_amplitudes!(residual, owners, peaks, fit, total, n, cache)
        @test cache[1].compact && cache[2].compact
        @test HGCM.joint_pair_allowed(cache[1], cache[2]) == (gap >= 11)
        @test old === new
        @test isequal(peaks, reference)
        @test isequal(residual, expected)
    end
end

@testset "Joint amplitude masks and compact column boundaries" begin
    profile = zeros(11, 11)
    profile[2:10, 2:10] .= [exp(-(x^2+2y^2)/8) for x in -4:4, y in -4:4]
    fit = FlashFit(profile; min_amplitude=5, joint_solver=:optimized)
    a, b = HGCM.FittedFlash(37, 37, 7.5), HGCM.FittedFlash(93, 37, 9.0)
    # The first box starts at x=5. The mask at x=3 is in the padding.
    # Move the second mask across the vector/scalar boundary of box b.
    for lane in (1, 8, 9, 10)
        residual = [sin(x+y) + x/5 for x in 1:32, y in 1:18]
        residual[3, 9] = residual[18+lane, 9] = NaN
        total, n = HGCM.joint_residual_stats(residual)
        wa = HGCM.joint_window(residual, fit, a, n, 1)
        wb = HGCM.joint_window(residual, fit, b, n, 2)
        @test !wa.masked && wb.masked && HGCM.joint_pair_allowed(wa, wb)
        products = HGCM.joint_products(residual, fit, wa, wb)
        for (peak, w, p) in zip((a, b), (wa, wb), products)
            expected = HGCM.joint_score(residual, fit, peak.qx, peak.qy, total, n, peak.amplitude)
            @test HGCM.cached_joint_score(residual, fit, w, total, n, peak.amplitude) === expected
            @test HGCM.joint_amplitude(p, w.sumk, w.norm2, total, n, peak.amplitude) === expected
            full, compact = copy(residual), copy(residual)
            HGCM.update_residual!(full, fit, peak, -1)
            HGCM.update_joint_residual!(compact, fit, w, peak.amplitude)
            @test isequal(full, compact)
        end
    end

    # Adding one zero-weight pixel must still change the visibility decision.
    for visible in (84, 85)
        residual = fill(NaN, 18, 18)
        residual[5:13, 5:13] .= profile[2:10, 2:10]
        border_count = visible - 9*9
        residual[3, 3:(2+border_count)] .= 0.0
        total, n = HGCM.joint_residual_stats(residual)
        w = HGCM.joint_window(residual, fit, a, n, 1)
        @test n == visible
        @test (w.norm2 > 0) == (visible == 85)
        @test HGCM.cached_joint_score(residual, fit, w, total, n, a.amplitude) ===
              HGCM.joint_score(residual, fit, a.qx, a.qy, total, n, a.amplitude)
    end
end

@testset "Joint position batches preserve all eight scalar scores" begin
    profile = zeros(11, 11)
    profile[2:10, 2:10] .= [exp(-(x^2+2y^2+x*y)/9) for x in -4:4, y in -4:4]
    fit = FlashFit(profile; min_amplitude=5, joint_solver=:optimized)
    baseline = FlashFit(profile; min_amplitude=5)
    @test all(p -> length(p.weights) == 169, baseline.trial_plans)
    @test all(p -> length(p.weights) == 169+121, fit.trial_plans)
    @test isempty(FlashFit(profile; min_amplitude=5, subpixels=3, joint_solver=:optimized).trial_plans)
    for (a, b) in zip(baseline.trial_plans, fit.trial_plans)
        @test a.weights == b.weights[1:169]
    end
    profile[1, 6] = 1e-30
    tail = FlashFit(profile; min_amplitude=5, joint_solver=:optimized)
    @test all(p -> length(p.weights) == 169, tail.trial_plans)

    for missing in (0, 7, 84)
        residual = [sin(x-y) + x/3 + 80exp(-((x-8)^2+(y-8)^2)/6) for x in 1:15, y in 1:15]
        # Put all the missing pixels inside the central 13 × 13 window.
        window = view(residual, 2:14, 2:14)
        window[1:missing] .= NaN
        total, n = HGCM.joint_residual_stats(residual)
        for qx in 30:33, qy in 30:33, step in (2, 1)
            peak = HGCM.FittedFlash(qx, qy, 0.0)
            @test HGCM.joint_trial_region(residual, fit, peak) == (true, missing == 0)
            products, sums, squares = HGCM.joint_trial_sums(residual, fit, qx, qy, step)
            for (lane, (x, y)) in enumerate(HGCM.trial_positions(qx, qy, step))
                s = sums[lane].value
                norm2 = squares[lane].value - s*s/n
                score = HGCM.joint_amplitude(products[lane].value, s, norm2, total, n, 0.0)
                @test score === HGCM.joint_score(residual, fit, x, y, total, n)
            end
        end
    end

    # Compare complete searches with a forbidden move, a close neighbor,
    # a cropped halo and masks on either side of the visibility threshold.
    for x in (7, 8), missing in (0, 84, 85)
        residual = [8 + 90exp(-((i-x-1)^2+(j-9)^2)/7) for i in 1:21, j in 1:17]
        window = view(residual, x-6:x+6, 2:14)
        window[1:missing] .= NaN
        members = trues(size(residual))
        members[x+1, 9] = false
        peaks = [HGCM.FittedFlash(4x+1, 33, 10.0), HGCM.FittedFlash(4x+8, 32, 5.0)]
        owners = zeros(Int, size(residual))
        owners[x, 8], owners[x+2, 8] = 1, 2
        @test first(HGCM.joint_trial_region(residual, fit, peaks[1])) == (x == 8 && missing <= 84)
        total, n = HGCM.joint_residual_stats(residual)
        function refine(cache)
            r, o, p = copy(residual), copy(owners), copy(peaks)
            result = HGCM.refine_joint_positions!(r, o, p, members, fit, total, n, cache)
            return result, r, o, p
        end
        @test isequal(refine(HGCM.JointWindow[]), refine(nothing))
    end
end

@testset "Compact split scores retain the full patch background" begin
    profile = zeros(11, 11)
    profile[2:10, 2:10] .= [exp(-(x^2+y^2)/(2*1.3^2)) for x in -4:4, y in -4:4]
    for grid in (1, 3, 4)
        fit = FlashFit(profile; min_amplitude=5, subpixels=grid, joint_solver=:optimized)
        @test fit.compact_joint
        for (x, y) in ((13, 14), (1, 2), (24, 26)), masked in (false, true)
            residual = [8 + i/7 + sin(i+j) + 85exp(-((i-x)^2+(j-y)^2)/3) +
                        65exp(-((i-x-2)^2+(j-y)^2)/4) for i in 1:25, j in 1:26]
            masked && (residual[x, y] = NaN)
            point = (grid*x, grid*y)
            patch = HGCM.split_patch(residual, fit, point)
            for dx in 0:grid-1, dy in 0:grid-1
                p = (point[1]+dx, point[2]-dy)
                @test HGCM.compact_split_score(patch, fit, p) === HGCM.split_score(patch, fit, p)
                # Opposite phases, partial overlap and disjoint supports.
                for offset in (1, 2, 11)
                    q = (point[1]+offset*grid-dx, point[2]+dy)
                    @test HGCM.compact_split_score(patch, fit, p, q) ===
                          HGCM.split_score(patch, fit, p, q)
                end
            end
        end
    end

    # A fixed pair on a clean patch exercises both the separation check
    # during refinement and the common one-versus-two acceptance test.
    image = fill(60.0, 35, 32)
    image[11:21, 10:20] .+= 145 .* profile
    image[13:23, 10:20] .+= 90 .* profile
    function detect(solver, cutoff)
        fit = FlashFit(profile; min_amplitude=46, joint_solver=solver, split_min_rms_gain=cutoff)
        settings = Settings(; threshold=15, min_area=2, overlap_area=9,
                            overlap_method=:joint_profile, flash_fit=fit)
        return centroid!(Detection[], Workspace(), image, settings; background=60)
    end
    for (cutoff, expected) in ((1.0, 2), (100.0, 1))
        hits = detect(:reference, cutoff)
        @test length(hits) == expected
        @test isequal(detect(:optimized, cutoff), hits)
    end
end

@testset "Adaptive flash-profile fitting" begin
    profile = [exp(-(x^2 + y^2) / (2*1.7^2)) for x in -8:8, y in -8:8]
    flash(cx, cy, width, amplitude) = [
        amplitude * exp(-((x-cx)^2 + (y-cy)^2)/(2*(1.7width)^2)) for x in 1:46, y in 1:39]
    settings(flash_fit; overlap_method=:adaptive_profile) =
        Settings(; threshold=28, min_area=2, overlap_area=30, overlap_method, flash_fit)
    adaptive = AdaptiveFlashFit(profile; min_amplitude=60, min_separation=2)
    widths_only = AdaptiveFlashFit(profile; min_amplitude=60, min_separation=2, split_gain=Inf)
    fixed = FlashFit(profile; min_amplitude=60, min_separation=2)

    workspace = Workspace()
    hits = Detection[]
    single = 60 .+ flash(24.25, 18.5, 1.15, 1700)
    @test length(centroid!(hits, workspace, single, settings(fixed; overlap_method=:profile);
                           background=60)) > 1
    hit = only(centroid!(hits, workspace, single, settings(adaptive); background=60))
    @test hit.x ≈ 24.25 atol=0.25
    @test hit.y ≈ 18.5 atol=0.25
    @test hit.method === :profile

    pair = 60 .+ flash(24.25, 18.5, 1.20, 300) .+ flash(27.25, 18.5, 1.0, 90)
    @test length(centroid!(hits, workspace, pair, settings(widths_only); background=60)) == 1
    @test length(centroid!(hits, workspace, pair, settings(adaptive); background=60)) == 2
    left, right = sort(hits; by=hit -> hit.x)
    @test left.x ≈ 24.25 atol=0.5
    @test right.x ≈ 27.25 atol=0.5
    @test left.y ≈ 18.5 atol=0.5
    @test right.y ≈ 18.5 atol=0.5
    @test left.area == right.area >= 30
    @test min(left.weight, right.weight) >= 60

    expected = copy(hits)
    for labeling in (:stock, :runs, :tiled)
        streamed = Detection[]
        foreach_detection!(Workspace(; labeling, tiles=3), pair, settings(adaptive); background=60) do hit
            push!(streamed, hit)
        end
        @test streamed == expected
    end
    parallel = ParallelWorkspace(; workers=2, tiles=3)
    outputs = [Detection[], Detection[]]
    callbacks = [hit -> push!(output, hit) for output in outputs]
    foreach_detection_parallel!(callbacks, parallel, pair, settings(adaptive); background=60)
    @test vcat(outputs...) == expected
    @test isempty(centroid!(hits, workspace, fill(60.0, size(pair)), settings(adaptive); background=60))

    @test_throws ArgumentError settings(fixed)
    @test_throws ArgumentError settings(adaptive; overlap_method=:profile)
    @test_throws ArgumentError centroid!(hits, workspace, pair, settings(nothing); background=60)
    @test_throws ArgumentError AdaptiveFlashFit(ones(4, 3); min_amplitude=60)
    @test_throws ArgumentError AdaptiveFlashFit(profile; min_amplitude=60, scales=[1, 0])
    @test_throws ArgumentError AdaptiveFlashFit(profile; min_amplitude=60, radius=1)
    @test_throws ArgumentError AdaptiveFlashFit(profile; min_amplitude=60, split_gain=0)
end

@testset "Joint fitting from gradient candidates" begin
    profile = [exp(-(x^2 + y^2) / (2 * 1.3^2)) for x in -4:4, y in -4:4]
    image = fill(73.0, 40, 32)
    expected_x = [12.0, 16.0, 20.0]
    expected_amplitudes = [160.0, 130.0, 110.0]
    for (x, amplitude) in zip(Int.(expected_x), expected_amplitudes)
        image[x-4:x+4, 10:18] .+= amplitude .* profile
    end
    # Insert a sharp extra peak in the same group with too little flash-shaped
    # light. The unmodeled constant offset is shared by the three real flashes.
    image[16, 11] += 40
    gradient = Settings(threshold=28, min_area=2, overlap_area=9, overlap_method=:gradient)
    seeds = centroid!(Detection[], Workspace(), image, gradient; background=60)
    @test length(seeds) == 4
    @test all(hit -> hit.area == seeds[1].area, seeds)

    fit = FlashFit(profile; min_amplitude=46)
    joint = Settings(threshold=28, min_area=2, overlap_area=9, overlap_method=:joint_profile,
                     flash_fit=fit)
    expected_order = centroid!(Detection[], Workspace(), image, joint; background=60)
    hits = sort(expected_order; by=hit -> hit.x)
    @test getproperty.(hits, :x) == expected_x
    @test getproperty.(hits, :y) == fill(14.0, 3)
    @test getproperty.(hits, :weight) ≈ expected_amplitudes atol=1
    @test all(hit -> hit.method === :profile && hit.area == seeds[1].area, hits)
    broad = [60 + 100*exp(-((x-18)^2 + (y-16)^2)/(2*7^2)) for x in 1:40, y in 1:32]
    @test length(centroid!(Detection[], Workspace(), broad, gradient; background=60)) == 1
    @test isempty(centroid!(Detection[], Workspace(), broad, joint; background=60))

    for labeling in (:runs, :stock, :tiled)
        ws = Workspace(; labeling, tiles=3)
        streamed = Detection[]
        foreach_detection!(hit -> push!(streamed, hit), ws, image, joint; background=60)
        @test streamed == expected_order
        @test isempty(centroid!(streamed, ws, fill(60.0, size(image)), joint; background=60))
    end

    required = Settings(threshold=28, min_area=2, overlap_area=9, overlap_method=:joint_profile)
    @test_throws ArgumentError centroid!(Detection[], Workspace(), image, required; background=60)
end

@testset "Configurable flash-fit subpixel grid" begin
    profile = [exp(-(x^2 + y^2) / 2) for x in -3:3, y in -3:3]
    shifted = HGCM.shifted_profile(profile, 3/8, 0.0)
    image = fill(60.0, 27, 27)
    image[9:17, 10:18] .+= 140 .* shifted
    ws = Workspace()
    output = Detection[]
    for n in (1, 3, 4, 8)
        fit = FlashFit(profile; min_amplitude=35, subpixels=n)
        @test size(fit.kernels) == (n, n)
        for q in 13n-n:13n+n
            @test q - n*HGCM.anchor(q, fit) == HGCM.phase(q, fit) - 1 - n ÷ 2
        end
        settings = Settings(threshold=15, min_area=2, overlap_area=10, flash_fit=fit)
        hit = only(centroid!(output, ws, image, settings; background=60))
        @test hit.method === :profile
        @test hit.x*n ≈ round(hit.x*n)
        @test hit.y*n ≈ round(hit.y*n)
        @test abs(hit.x - 13.375) <= 1/n
        if n == 8
            @test hit.x == 13.375
            @test hit.y == 14.0
        end
    end
end

@testset "Choose when to apply the flash amplitude cutoff" begin
    profile = [exp(-(x^2 + y^2) / (2 * 1.3^2)) for x in -4:4, y in -4:4]
    shifted = HGCM.shifted_profile(profile, -0.5, -0.5)
    workspace = Workspace()
    for subpixels in (2, 4)
        default_fit = FlashFit(profile; min_amplitude=50, subpixels)
        early = Settings(; threshold=12, min_area=2, overlap_area=8, flash_fit=default_fit)
        flash_fit = FlashFit(profile; min_amplitude=50, subpixels, early_seed_cutoff=false)
        settings = Settings(; threshold=12, min_area=2, overlap_area=8, flash_fit)
        image = fill(60.0, 33, 33)
        image[12:22, 12:22] .+= 55 .* shifted
        amplitude, _ = HGCM.fit_flash_at(image .- 60, flash_fit, 16subpixels, 16subpixels)
        @test 0 < amplitude < flash_fit.min_amplitude
        @test isempty(centroid!(Detection[], workspace, image, early; background=60))
        hit = only(centroid!(Detection[], workspace, image, settings; background=60))
        @test (hit.x, hit.y) == (16.5, 16.5)
        @test hit.weight ≈ 55
        image[12:22, 12:22] .-= 10 .* shifted
        @test isempty(centroid!(Detection[], workspace, image, settings; background=60))
    end

    # A half-pixel shift on both axes can leave a second peak in the residual
    # when refinement tests only one axis at a time.
    image = [60 + 140exp(-((x-16.5)^2 + (y-16.5)^2) / (2 * 1.3^2))
             for x in 1:33, y in 1:33]
    flash_fit = FlashFit(profile; min_amplitude=22, subpixels=2)
    settings = Settings(; threshold=12, min_area=2, overlap_area=8, flash_fit)
    hit = only(centroid!(Detection[], workspace, image, settings; background=60))
    @test (hit.x, hit.y) == (16.5, 16.5)
end

@testset "Saturated and edge flash fitting" begin
    sigma = 1.3
    profile = [exp(-(x^2 + y^2) / (2sigma^2)) for x in -4:4, y in -4:4]
    workspace = Workspace()
    frame(x0, y0) = [60 + 180 * HGCM.profile_pixel(profile, x-x0+5, y-y0+5)
                     for x in 1:33, y in 1:33]
    for saturation in (180.0, 130.0, 100.0, 80.0)
        flash_fit = FlashFit(profile; min_amplitude=22, saturation)
        settings = Settings(; threshold=12, min_area=2, overlap_area=8, flash_fit)
        image = min.(frame(17, 17), saturation)
        @test image[17, 17] == saturation
        @test count(==(saturation), image) >= 5
        hit = only(centroid!(Detection[], workspace, image, settings; background=60))
        @test (hit.x, hit.y) == (17.0, 17.0)
        @test hit.weight ≈ 180
        # A map changes the residual, but saturation is specified in raw ADU.
        @test only(centroid!(Detection[], workspace, image, settings;
                             background=fill(60.0, size(image)))) == hit
        @test isempty(centroid!(Detection[], workspace, fill(saturation, 11, 11), settings;
                                background=60))
    end

    flash_fit = FlashFit(profile; min_amplitude=22)
    settings = Settings(; threshold=12, min_area=2, overlap_area=8, flash_fit)
    for (x, y) in ((1, 1), (1, 17), (3, 17), (17, 33), (33, 33))
        image = frame(x, y)
        hits = centroid!(Detection[], workspace, image, settings; background=60)
        hit = only(hits)
        @test (hit.x, hit.y) == (Float64(x), Float64(y))
        @test hit.weight ≈ 180
        @test hit.method === :profile
        streamed = Detection[]
        foreach_detection!(workspace, image, settings; background=60) do hit
            push!(streamed, hit)
        end
        @test streamed == hits
    end
end

@testset "Flash scores with and without masked pixels" begin
    profile = [exp(-(x^2 + 1.4y^2) / 2) for x in -2:2, y in -3:3]
    fit = FlashFit(profile; min_amplitude=30)
    for qy in 39:42, qx in 43:46
        kernel = fit.kernels[HGCM.phase(qx, fit), HGCM.phase(qy, fit)].pixels
        x, y = HGCM.anchor(qx, fit), HGCM.anchor(qy, fit)
        half_width, half_height = size(kernel) .÷ 2
        residual = fill(10.0, 22, 22)
        window = view(residual, x-half_width:x+half_width, y-half_height:y+half_height)
        window .+= 50 .* kernel
        for masked in (false, true)
            masked && (window[1:3] .= NaN)
            usable = isfinite.(window)
            valid_kernel = kernel[usable]
            mean_kernel = sum(valid_kernel) / length(valid_kernel)
            expected_gain = 50^2 * sum(abs2, valid_kernel .- mean_kernel)
            amplitude, gain = HGCM.fit_flash_at(residual, fit, qx, qy)
            @test amplitude ≈ 50
            @test gain ≈ expected_gain
        end
    end
    @test HGCM.fit_flash_at(fill(NaN, 22, 22), fit, 44, 44) == (0.0, 0.0)
end

@testset "Centroid coordinates and connected pixels" begin
    ws, hits = Workspace(), Detection[]
    image = fill(UInt16(100), 12, 8)
    settings = Settings(threshold=5, min_area=2, overlap_area=length(image) + 1)
    image[4, 3] = 120
    image[5, 4] = 110
    image[9, 3] = 180
    centroid!(hits, ws, image, settings; background=100)
    @test length(hits) == 1
    @test hits[1].method == :moment
    @test hits[1].area == 2
    @test hits[1].x ≈ 4 + 1/3
    @test hits[1].y ≈ 3 + 1/3
    fill!(image, 100)
    @test isempty(centroid!(hits, ws, image, settings; background=100))
    image[1:2, 1] .= [120, 110]
    hit = only(centroid!(hits, ws, image, settings; background=100))
    @test hit.x ≈ 1 + 1/3
    @test hit.y == 1.0
    @test Detection(1, 2, 3, :moment).area == 0
    @test_throws MethodError centroid!(hits, ws, zeros(UInt16, 2, 2, 1), settings)
    @test_throws ArgumentError Settings(threshold=NaN, overlap_area=20)
end

@testset "Stock UInt16 seeds use the same strict cut as the floating scan" begin
    image = UInt16[0 0 3 0 65535; 1 0 5 0 65534; 2 0 6 0 0]
    settings = Settings(threshold=1, min_area=1, overlap_area=length(image)+1)
    ws = Workspace(labeling=:stock)
    for cut in (-1e20, -0.25, 0.0, 0.5, prevfloat(5.0), 5.0, nextfloat(5.0),
                65534.75, 65535.0, 65536.0, 1e20)
        background = cut - settings.threshold
        expected = centroid!(Detection[], ws, Float64.(image), settings; background)
        actual = centroid!(Detection[], ws, image, settings; background)
        @test isequal(actual, expected)
        @test sum(h -> h.area, actual; init=0) == count(>(cut), image)
    end
end

@testset "Strip seams join components before area filtering" begin
    image = fill(UInt16(100), 10, 6)
    image[9, :] .= 115
    image[2:3, 3] .= 120
    image[6:7, 3] .= 125
    image[4:5, 4] .= 135
    settings = Settings(threshold=5, min_area=6, overlap_area=61)
    stock = centroid!(Detection[], Workspace(labeling=:stock), image, settings; background=100)
    @test length(stock) == 2
    @test stock[1].x == 9
    @test [hit.area for hit in stock] == [6, 6]
    for tiles in (1, 2, 4, 8)
        ws, hits = Workspace(labeling=:tiled, tiles=tiles), Detection[]
        @test centroid!(hits, ws, image, settings; background=100) == stock
        @test isempty(centroid!(hits, ws, fill(UInt16(100), 1, 1), settings; background=100))
        @test centroid!(hits, ws, image, settings; background=100) == stock
    end
    @test centroid!(Detection[], Workspace(), image, settings; background=100) == stock
    @test_throws ArgumentError Workspace(labeling=:invalid)
    @test_throws ArgumentError Workspace(labeling=:tiled, tiles=0)
end

@testset "Gradient resolution of overlapping flashes" begin
    ws, hits = Workspace(), Detection[]
    centers = ((10.25, 12.2, 140.0), (17.1, 12.35, 108.0))
    image = [sum(amplitude * exp(-((x - cx)^2 + (y - cy)^2) / (2 * 1.6^2))
                 for (cx, cy, amplitude) in centers) for x in 1:30, y in 1:24]
    moment = Settings(threshold=6, overlap_area=1000)
    @test length(centroid!(hits, ws, image, moment)) == 1
    area = count(>(moment.threshold), image)
    @test only(hits).area == area
    gradient = Settings(threshold=6, overlap_area=20, overlap_method=:gradient)
    @test length(centroid!(hits, ws, image, gradient)) == 2
    stock = centroid!(Detection[], Workspace(labeling=:stock), image, gradient)
    @test isequal(hits, stock)
    @test isequal(centroid!(Detection[], Workspace(labeling=:tiled, tiles=2), image, gradient), stock)
    sort!(hits; by=hit->hit.x)
    for (hit, (x, y, _)) in zip(hits, centers)
        @test hit.method == :gradient
        @test hit.area == area
        @test isapprox(hit.x, x; atol=0.15)
        @test isapprox(hit.y, y; atol=0.15)
    end
    merged = Settings(threshold=6, overlap_area=20, overlap_method=:gradient, merge_radius=20)
    merged_hit = only(centroid!(hits, ws, image, merged))
    @test merged_hit.method == :gradient
    @test merged_hit.area == area
    image = zeros(15, 12)
    image[6:7, 7] .= 10
    plateau = Settings(threshold=1, min_area=1, overlap_area=1, overlap_method=:gradient)
    @test only(centroid!(hits, ws, image, plateau)).x ≈ 6.5
    image[1:2, 1] .= [12, 8]
    stock = centroid!(Detection[], Workspace(labeling=:stock), image, plateau)
    @test stock[1].method == :moment
    @test isequal(centroid!(hits, ws, image, plateau), stock)
    @test isequal(centroid!(hits, Workspace(labeling=:tiled, tiles=2), image, plateau), stock)
end

@testset "Finalized detection callbacks" begin
    centers = ((10.25, 12.2, 140.0), (17.1, 12.35, 108.0))
    image = [100 + sum(amplitude * exp(-((x - cx)^2 + (y - cy)^2) / (2 * 1.6^2))
                       for (cx, cy, amplitude) in centers) for x in 1:30, y in 1:24]
    image[2:3, 3] .= [117, 125]
    settings = Settings(threshold=6, min_area=2, overlap_area=20, overlap_method=:gradient)
    expected = centroid!(Detection[], Workspace(labeling=:stock), image, settings; background=100)
    @test [hit.method for hit in expected] == [:moment, :gradient, :gradient]

    for labeling in (:stock, :runs, :tiled)
        ws = Workspace(; labeling, tiles=4)
        actual = Detection[]
        result = foreach_detection!(ws, image, settings; background=100) do hit
            push!(actual, hit)
        end
        @test isnothing(result)
        @test isequal(actual, expected)
        @test isequal(centroid!(Detection[], ws, image, settings; background=100), actual)

        for empty_frame in (zeros(0, 0), fill(100.0, 5, 5))
            @test isnothing(foreach_detection!(_ -> error("Unexpected detection"),
                                               ws, empty_frame, settings; background=100))
        end
        @test_throws ArgumentError foreach_detection!(_ -> error("Unexpected detection"),
                                                       ws, image, settings; background=Inf)
        @test_throws ErrorException foreach_detection!(_ -> error("Stopped by callback"),
                                                       ws, image, settings; background=100)
        empty!(actual)
        foreach_detection!(hit -> push!(actual, hit), ws, image, settings; background=100)
        @test isequal(actual, expected)
    end
end

@testset "Parallel detection callbacks" begin
    profile = [exp(-(x^2 + y^2) / 2) for x in -3:3, y in -3:3]
    image = fill(UInt16(60), 64, 48)
    for (x, y) in ((12, 24), (40, 11), (45, 36))
        image[(x - 3):(x + 3), (y - 3):(y + 3)] .+= round.(UInt16, 140 .* profile)
        image[x:(x + 6), (y - 3):(y + 3)] .+= round.(UInt16, 105 .* profile)
    end
    image[6:7, 5] .= 100
    flash_fit = FlashFit(profile; min_amplitude=28)
    profile_settings = Settings(; threshold=15, min_area=2, overlap_area=10, flash_fit)
    gradient_settings = Settings(; threshold=15, min_area=2, overlap_area=10, overlap_method=:gradient)
    inline = Workspace(; labeling=:tiled, tiles=4)
    parallel = ParallelWorkspace(; workers=4, tiles=4)
    outputs = [Detection[] for _ in 1:4]
    emitters = [hit -> push!(output, hit) for output in outputs]
    @test clipped_background!(parallel, image) == clipped_background!(inline, image)
    @test_throws ArgumentError ParallelWorkspace(; workers=0)
    @test_throws ArgumentError ParallelWorkspace(; tiles=0)
    @test_throws ArgumentError foreach_detection_parallel!(emitters[1:2], parallel, image,
                                                          profile_settings; background=60)
    uncalibrated = Settings(threshold=15, min_area=2, overlap_area=10)
    @test_throws ArgumentError foreach_detection_parallel!(emitters, parallel, image,
                                                           uncalibrated; background=60)
    @test all(isempty, outputs)
    for settings in (profile_settings, gradient_settings)
        expected = centroid!(Detection[], inline, image, settings; background=60)
        @test any(hit -> hit.method === settings.overlap_method && hit.y == 24, expected)
        foreach(empty!, outputs)
        @test isnothing(foreach_detection_parallel!(emitters, parallel, image, settings; background=60))
        @test isequal(vcat(outputs...), expected)
        @test count(!isempty, outputs) > 1
        single = ParallelWorkspace(; workers=1, tiles=4)
        empty!(first(outputs))
        foreach_detection_parallel!((first(emitters),), single, image, settings; background=60)
        @test isequal(first(outputs), expected)
    end

    for (frame, background) in ((view(image, collect(1:64), :), 60), (image, BigFloat(60)))
        foreach(empty!, outputs)
        expected = centroid!(Detection[], inline, frame, profile_settings; background)
        foreach_detection_parallel!(emitters, parallel, frame, profile_settings; background)
        @test isequal(first(outputs), expected)
        @test all(isempty, outputs[2:end])
    end

    foreach(empty!, outputs)
    foreach_detection_parallel!(emitters, parallel, fill(UInt16(60), 64, 48),
                                profile_settings; background=60)
    @test all(isempty, outputs)
    failing = fill(_ -> error("Stopped by callback"), 4)
    @test_throws CompositeException foreach_detection_parallel!(failing, parallel, image,
                                                               profile_settings; background=60)
    foreach_detection_parallel!(emitters, parallel, image, profile_settings; background=60)
    @test isequal(vcat(outputs...), centroid!(Detection[], inline, image, profile_settings; background=60))
end

@testset "Fixed background image" begin
    profile = [exp(-(x^2 + y^2) / 2) for x in -3:3, y in -3:3]
    fit = FlashFit(profile; min_amplitude=28)
    dark = [95.25 + mod(7x + 3y, 30) for x in 1:50, y in 1:36]
    frame = floor.(UInt16, dark)
    for (x, y) in ((10, 9), (22, 18), (39, 28))
        frame[x-3:x+3, y-3:y+3] .+= round.(UInt16, 150 .* profile)
    end
    frame[4:5, 3] .+= 42
    original, offsets = copy(frame), copy(dark)
    corrected = Float64.(frame) .- dark
    ws = Workspace(labeling=:tiled, tiles=4)
    parallel = ParallelWorkspace(workers=3, tiles=4)
    outputs = [Detection[] for _ in 1:3]
    emitters = [hit -> push!(out, hit) for out in outputs]
    for method in (:gradient, :profile, :joint_profile)
        settings = Settings(threshold=12, min_area=2, overlap_area=8, overlap_method=method,
                            flash_fit=method === :gradient ? nothing : fit)
        expected = centroid!(Detection[], ws, corrected, settings)
        @test length(expected) == 4
        @test centroid!(Detection[], ws, frame, settings; background=dark) == expected
        fifo = Workspace(labeling=:stock)
        @test centroid!(Detection[], fifo, frame, settings; background=dark) ==
              centroid!(Detection[], fifo, corrected, settings)
        streamed = Detection[]
        foreach_detection!(hit -> push!(streamed, hit), ws, frame, settings; background=dark)
        @test streamed == expected
        foreach(empty!, outputs)
        foreach_detection_parallel!(emitters, parallel, frame, settings; background=dark)
        @test vcat(outputs...) == expected
        @test count(!isempty, outputs) > 1
        @test all(w -> w.joint_windows === nothing, parallel.workers)
        if method === :joint_profile
            optimized = Settings(threshold=12, min_area=2, overlap_area=8, overlap_method=method,
                flash_fit=FlashFit(profile; min_amplitude=28, joint_solver=:optimized))
            foreach(empty!, outputs)
            foreach_detection_parallel!(emitters, parallel, frame, optimized; background=dark)
            @test isequal(vcat(outputs...), expected)
            buffers = [w.joint_windows for w in parallel.workers if w.joint_windows !== nothing]
            @test length(buffers) >= 2
            @test allunique(objectid.(buffers))
            gram = Settings(threshold=12, min_area=2, overlap_area=8, overlap_method=method,
                flash_fit=FlashFit(profile; min_amplitude=28, joint_solver=:gram))
            serial = centroid!(Detection[], ws, frame, gram; background=dark)
            for _ in 1:2
                foreach(empty!, outputs)
                foreach_detection_parallel!(emitters, parallel, frame, gram; background=dark)
                @test isequal(vcat(outputs...), serial)
            end
            graphs = [w.joint_windows for w in parallel.workers if w.joint_windows isa HGCM.JointGram]
            @test length(graphs) >= 2
            @test allunique(objectid.(graphs))
        end
    end
    @test frame == original && dark == offsets

    settings = Settings(threshold=5, min_area=1, overlap_area=20)
    pixels = UInt16[0 40; 105 106]
    map = UInt16[110 40; 100 100]
    hits = centroid!(Detection[], ws, pixels, settings; background=map)
    @test only(hits) == Detection(2, 2, 6, :moment, 1)
    @test isempty(centroid!(hits, ws, pixels, settings; background=pixels))
    @test_throws DimensionMismatch centroid!(hits, ws, pixels, settings; background=dark)
    @test_throws ArgumentError centroid!(hits, Workspace(), pixels, settings; background=fill(NaN, 2, 2))
    @test_throws DimensionMismatch foreach_detection_parallel!(emitters, parallel, pixels, settings;
                                                              background=dark)
end

@testset "UInt16 background" begin
    ws = Workspace()
    @test clipped_background!(ws, fill(UInt16(110), 2, 4)) == 110
    @test clipped_background!(ws, reshape(UInt16[100, 101, 101, 102], 2, 2)) == 101
    @test clipped_background!(ws, reshape(UInt16[100, 101, 102, 103], 2, 2)) == 101.5
    image = fill(UInt16(109), 10, 10)
    image[3, 4] = 65535
    @test clipped_background!(ws, image) == 109
end

@testset "Frame-wide background with private histograms" begin
    serial = Workspace()
    tiled = Workspace(labeling=:tiled, tiles=3)
    parallel = ParallelWorkspace(workers=4, tiles=2)
    single = ParallelWorkspace(workers=1)
    # Uneven strips, all UInt16 bins, and a non-contiguous view with a bright tail.
    full = reshape(repeat(collect(UInt16(0):typemax(UInt16)), 16), 1024, 1024)
    padded = fill(UInt16(110), 1030, 1025)
    padded[2:1025, 1:350] .= 90
    padded[3, end] = typemax(UInt16)
    cropped = view(padded, 2:1025, :)
    small = UInt16[100 101; 102 103]
    indexed = view(full, :, collect(1024:-1:1))
    @test HGCM.background_strips(indexed, 4) == 1
    for frame in (full, cropped, zeros(UInt16, 1024, 1024), small, indexed, full)
        expected = clipped_background!(serial, frame)
        for ws in (tiled, parallel, single)
            @test clipped_background!(ws, frame) == expected
            hist = ws isa Workspace ? ws.histogram : first(ws.workers).histogram
            @test hist == serial.histogram
        end
    end
    @test length(tiled.extra_histograms) == min(Threads.nthreads(), 3) - 1
    @test isempty(serial.extra_histograms)
    @test_throws ArgumentError clipped_background!(tiled, zeros(UInt16, 0, 1))
    @test_throws ArgumentError clipped_background!(parallel, zeros(UInt16, 1, 0))
end

@testset "Spatial gradient candidate merging" begin
    candidate(x, y, weight=1.0) = Detection(x, y, weight, :gradient, 12)
    function compare(candidates, radius, extent=64)
        grid = HGCM.CandidateGrid()
        HGCM.reset_candidate_grid!(grid, radius, extent)
        linear, spatial = Detection[], Detection[]
        for hit in candidates
            HGCM.merge_candidate!(linear, hit, radius)
            HGCM.merge_candidate!(spatial, grid, hit, radius)
            @test isequal(spatial, linear)
        end
        return spatial
    end

    # Equal distances across cells choose the first insertion regardless of
    # the order in which the grid visits those cells.
    tie = [candidate(4, 2), candidate(2, 2), candidate(3, 2)]
    result = compare(tie, 1.5)
    @test result[1].x == 3.5
    @test result[2].x == 2.0

    # A merge crosses a cell boundary. The next hit can only see the new cell.
    moved = [candidate(1.8, 2), candidate(3.2, 2, 10), candidate(4.4, 2)]
    moved_expected = compare(moved, 1.5)
    @test length(moved_expected) == 1

    # A point at exactly the radius stays separate.
    @test length(compare([candidate(1.0, 1), candidate(2.5, 1)], 1.5)) == 2
    @test length(compare([candidate(1.0, 1), candidate(prevfloat(2.5), 1)], 1.5)) == 1
    compare([candidate(NaN, 2), candidate(3, 2), candidate(3.1, 2)], 1.5)
    compare([candidate(1.0e30, 2), candidate(1.0e30, 2)], 1.5)

    # Exercise subpixel distances, negative grid coordinates, repeated hits,
    # and reset the grid between components with different radii.
    grid = HGCM.CandidateGrid()
    for radius in (0.0, nextfloat(0.0), 0.2, 1.0, 1.5, 3.0, 50.0, 100.0)
        HGCM.reset_candidate_grid!(grid, radius, 64)
        linear, spatial = Detection[], Detection[]
        for i in 1:240
            hit = candidate(mod(47i, 113)/8 - 2, mod(19i, 79)/8 - 2, 1 + mod(i, 7))
            HGCM.merge_candidate!(linear, hit, radius)
            HGCM.merge_candidate!(spatial, grid, hit, radius)
            @test isequal(spatial, linear)
        end
    end

    # Reset a populated grid even when a later hit disabled spatial lookup.
    HGCM.reset_candidate_grid!(grid, 1.5, 1024)
    spatial = Detection[]
    for x in 3:3:768
        HGCM.merge_candidate!(spatial, grid, candidate(x, 2), 1.5)
    end
    @test length(grid.heads) == 256
    HGCM.merge_candidate!(spatial, grid, candidate(NaN, 2), 1.5)
    HGCM.reset_candidate_grid!(grid, 1.5, 1024)
    @test isempty(grid.heads)
    empty!(spatial)
    for hit in moved
        HGCM.merge_candidate!(spatial, grid, hit, 1.5)
    end
    @test isequal(spatial, moved_expected)
    HGCM.reset_candidate_grid!(grid, 1.5, 1024)
    @test isempty(grid.heads)
end

@testset "Batched flash scores preserve scalar scores bit for bit" begin
    profile = [exp(-(x*x + 2y*y) / 4) for x in -4:4, y in -2:2]
    image = [16sin(x + 2y) + 7cos(3x - y) for x in 1:25, y in 1:21]
    masked = copy(image)
    masked[10:12, 8:10] .= NaN
    for subpixels in (3, 4, 5), residual in (image, masked)
        fit = HGCM.FlashFit(profile; min_amplitude=1, subpixels)
        steps = subpixels == 3 ? (1,) : (1, 2)
        # Include every subpixel phase, all image corners, and masked pixels.
        for x in (1, 2, 10, 11, 24, 25), y in (1, 2, 8, 9, 20, 21),
            dx in 0:subpixels-1, dy in 0:subpixels-1, step in steps
            cx = subpixels*x + dx
            cy = subpixels*y + dy
            expected = map(HGCM.trial_positions(cx, cy, step)) do (qx, qy)
                HGCM.fit_flash_at(residual, fit, qx, qy)
            end
            actual = HGCM.score_flash_trials(residual, fit, cx, cy, step)
            @test map(pair -> map(x -> reinterpret(UInt64, x), pair), actual) ==
                  map(pair -> map(x -> reinterpret(UInt64, x), pair), expected)
        end
    end
end


@testset "Unmerged gradient warm start" begin
    profile = [exp(-(x^2 + y^2) / (2 * 1.3^2)) for x in -4:4, y in -4:4]
    residual = zeros(33, 33)
    residual[12:22, 12:22] .= 140 .* HGCM.shifted_profile(profile, 0.25, -0.25)
    @test HGCM.gradient_trial_position(residual, 68, 68, 4) == (69, 67)
    @test HGCM.gradient_trial_position(residual, 4, 68, 4) == (4, 68)
    masked = copy(residual)
    masked[18, 17] = NaN
    @test HGCM.gradient_trial_position(masked, 68, 68, 4) == (68, 67)

    @test !FlashFit(profile; min_amplitude=22).gradient_warm_start
    fit = FlashFit(profile; min_amplitude=22, gradient_warm_start=true)
    settings = Settings(; threshold=12, min_area=2, overlap_area=8, flash_fit=fit)
    hits = centroid!(Detection[], Workspace(), residual .+ 60, settings; background=60)
    hit = only(hits)
    @test (hit.x, hit.y) == (17.25, 16.75)
    @test hit.weight ≈ 140

    dim = fill(60.0, 33, 33)
    dim[12:22, 12:22] .+= 55 .* HGCM.shifted_profile(profile, -0.5, -0.5)
    fit = FlashFit(profile; min_amplitude=50, gradient_warm_start=true)
    settings = Settings(; threshold=12, min_area=2, overlap_area=8, flash_fit=fit)
    @test isempty(centroid!(Detection[], Workspace(), dim, settings; background=60))
end

include("central_recovery.jl")
include("scheduling.jl")

@testset "Fixed profiles ignore bright pixels in a neighboring group" begin
    profile = [exp(-(x*x + y*y)/4.5) for x in -5:5, y in -5:5]
    frame = fill(60.0, 41, 41)
    frame[10:20, 16:26] .+= 160 .* profile
    frame[18:28, 16:26] .+= 100 .* profile
    parallel = ParallelWorkspace(workers=2, tiles=4)
    for gain in (Inf, 4.0), warm in (false, true)
        fit = FlashFit(profile; min_amplitude=60, min_separation=2,
                      gradient_warm_start=warm, split_min_rms_gain=gain)
        settings = Settings(threshold=28, min_area=2, overlap_area=2, flash_fit=fit)
        expected = centroid!(Detection[], Workspace(), frame, settings; background=60)
        @test [(h.x, h.y, h.area, h.method) for h in expected] ==
              [(15.0, 21.0, 21, :profile), (23.0, 21.0, 21, :profile)]
        for bg in (60, fill(60.0, size(frame)))
            for labeling in (:stock, :runs, :tiled)
                ws = Workspace(; labeling, tiles=4)
                @test centroid!(Detection[], ws, frame, settings; background=bg) == expected
                streamed = Detection[]
                foreach_detection!(ws, frame, settings; background=bg) do hit
                    push!(streamed, hit)
                end
                @test streamed == expected
            end
            for mode in (:static, :balanced, :dynamic, :cooperative, :spatial)
                parallel = ParallelWorkspace(workers=2, tiles=4, scheduling=mode)
                buckets = [Detection[], Detection[]]
                foreach_detection_parallel!([h -> push!(v,h) for v in buckets],
                                            parallel, frame, settings; background=bg)
                @test vcat(buckets...) == expected
            end
        end
    end
end

@testset "Masked prefix and SIMD scores match an ordered scalar scan" begin
    profile = [exp(-(x*x + 1.5y*y)/4.5) for x in -4:4, y in -3:3]
    image = [40cos(x/2) + 7sin(y) for x in 1:25, y in 1:23]
    for n in (3, 4)
        fit = FlashFit(profile; min_amplitude=1, subpixels=n)
        w, h = size(first(fit.kernels).pixels)
        # A full-window scalar reference always sums the surviving weights
        # from scratch, including when no samples are missing.
        function reference(frame, qx, qy)
            k = fit.kernels[HGCM.phase(qx, fit), HGCM.phase(qy, fit)].pixels
            x = HGCM.anchor(qx, fit) - w÷2 - 1
            y = HGCM.anchor(qy, fit) - h÷2 - 1
            return HGCM.fit_masked_flash(frame, k, x, y)
        end
        frame = copy(image)
        patch = view(frame, 13-w÷2:13+w÷2, 12-h÷2:12+h÷2)
        for i in 1:length(patch)
            copyto!(frame, image)
            patch[i] = isodd(i) ? NaN : Inf
            qx, qy = n*13, n*12
            @test HGCM.fit_flash_at(frame, fit, qx, qy) === reference(frame, qx, qy)
            for step in (n == 4 ? (1, 2) : (1,))
                expected = map(p -> reference(frame, p...), HGCM.trial_positions(qx, qy, step))
                @test HGCM.score_flash_trials(frame, fit, qx, qy, step) === expected
            end
        end
        # Cross the minimum-visibility threshold in only some lanes.
        for masked in (length(patch)÷2, length(patch)÷2 + 1, length(patch))
            copyto!(frame, image)
            patch[1:masked] .= NaN
            for dx in 0:n-1, dy in 0:n-1
                qx, qy = n*13+dx, n*12+dy
                expected = map(p -> reference(frame, p...), HGCM.trial_positions(qx, qy, 1))
                @test HGCM.score_flash_trials(frame, fit, qx, qy, 1) === expected
            end
        end
    end
end
