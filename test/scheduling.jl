@testset "Profile scheduling preserves each callback stream" begin
    @test ParallelWorkspace().scheduling === :spatial
    @test_throws ArgumentError ParallelWorkspace(scheduling=:unknown)
    profile = [exp(-(x^2+y^2)/3) for x in -3:3, y in -3:3]
    settings = Settings(threshold=12, min_area=2, overlap_area=10,
        flash_fit=FlashFit(profile; min_amplitude=25, gradient_warm_start=true,
                           saturation=230, split_min_rms_gain=4))
    # One large group across strip boundaries, including a saturated seed,
    # followed by several independent fits, a moment and a rejected pixel.
    dense = fill(UInt16(60), 162, 160)
    dense[1:136, 1:140] .= 80
    for y in 8:20:136, x in 8:20:132
        dense[x-3:x+3, y-3:y+3] .+= round.(UInt16, 110 .* profile)
    end
    dense[8, 8] = 240
    for y in 8:13:150
        dense[148:154, y-3:y+3] .+= round.(UInt16, 140 .* profile)
    end
    dense[10:11, 155] .= 104
    dense[22, 154] = 120
    sparse = fill(UInt16(60), 32, 24)
    sparse[4:5, 7] .= 110
    single = dense[1:136, 1:140]
    function collect_hits(w, frame, bg)
        outputs = [Detection[] for _ in w.workers]
        foreach_detection_parallel!([h -> push!(v, h) for v in outputs], w, frame,
                                    settings; background=bg)
        outputs
    end
    reference = ParallelWorkspace(workers=4, tiles=4, scheduling=:static)
    default_ws = ParallelWorkspace(workers=4, tiles=4)
    spatial = ParallelWorkspace(workers=4, tiles=4, scheduling=:spatial)
    @test isequal(collect_hits(default_ws, dense, 60), collect_hits(spatial, dense, 60))
    @test any(s -> !isempty(s.flash_fit_workspace.refinement.pending), default_ws.workers) ==
          (Threads.nthreads() > 1)
    for mode in (:balanced, :dynamic, :cooperative, :spatial)
        w = ParallelWorkspace(workers=4, tiles=4, scheduling=mode)
        for (image, bg) in ((dense, 60), (sparse, 60), (single, 60),
                            (dense, fill(60.25, size(dense))), (zero(dense), 0),
                            (view(dense, collect(1:162), :), 60))
            expected = collect_hits(reference, image, bg)
            @test isequal(collect_hits(w, image, bg), expected)
        end
        @test any(s -> !isempty(s.flash_fit_workspace.seed_chunks), w.workers) ==
              (mode in (:cooperative, :spatial) && Threads.nthreads() > 1)
        @test any(s -> !isempty(s.flash_fit_workspace.refinement.pending), w.workers) ==
              (mode === :spatial && Threads.nthreads() > 1)
        @test_throws CompositeException foreach_detection_parallel!(
            fill(_ -> error("interrupted"), 4), w, dense, settings; background=60)
        @test isequal(collect_hits(w, dense, 60), collect_hits(reference, dense, 60))
        one = ParallelWorkspace(workers=1, tiles=1, scheduling=mode)
        @test isequal(only(collect_hits(one, dense, 60)), vcat(collect_hits(reference, dense, 60)...))
    end
end

@testset "Spatial refinement orders conflicting jobs" begin
    fit = FlashFit(ones(11, 7); min_amplitude=10, min_separation=2)
    plan = HGCM.RefinementPlan()
    # A-B-C is a transitive chain. D has no dependencies. A and B can
    # touch only after allowing for warm starts and positional trials.
    seeds = [(-1.0, 40, 4x) for x in (10, 26, 42, 70)]
    HGCM.plan_refinement!(plan, seeds, fit, (90, 40), true)
    @test plan.ready == [1, 4]
    @test plan.pending == [0, 1, 1, 0]
    @test plan.successors[1] == [2]
    @test plan.successors[2] == [3]
    # Owner lookups can extend beyond the kernel.
    wide = FlashFit(ones(3, 3); min_amplitude=10, min_separation=9)
    HGCM.plan_refinement!(plan, seeds, wide, (90, 40), false)
    @test plan.ready == [1, 4]
end

@testset "Spatial updates match serial residuals and owners" begin
    # Many equal scores, overlapping windows, dim seeds and clipped edges.
    frame = fill(45.0, 141, 121)
    profile = [exp(-(x^2 + y^2) / 4) for x in -4:4, y in -3:3]
    for y in 4:10:118, x in 5:9:137
        a = (x+y) % 3 == 0 ? 38 : 135
        frame[x-4:x+4, y-3:y+3] .+= a .* profile
        frame[x+1, y] += 12
    end
    frame[5:6, 4] .= 255
    queue = collect(eachindex(frame))
    serial, spatial = HGCM.FlashFitWorkspace(), HGCM.FlashFitWorkspace()
    for (grid, warm) in ((4, true), (3, false), (1, true))
        fit = FlashFit(profile; min_amplitude=50, min_separation=2, saturation=240,
                       subpixels=grid, gradient_warm_start=warm, early_seed_cutoff=false)
        expected = Detection[]
        HGCM.fit_component!(expected, serial, frame, queue, fit, 20; cut=32)
        @test length(expected) >= HGCM.MIN_SPATIAL_JOBS
        for _ in 1:3
            actual = Detection[]
            HGCM.fit_component!(actual, spatial, frame, queue, fit, 20;
                                cut=32, seed_workers=4, spatial=true)
            @test isequal(actual, expected)
            @test isequal(spatial.peaks, serial.peaks)
            @test isequal(spatial.residual, serial.residual)
            @test spatial.owners == serial.owners
            @test !isempty(spatial.refinement.pending)
            @test all(iszero, spatial.refinement.pending)
        end
    end
end
