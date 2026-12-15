@testset "Profile scheduling preserves each callback stream" begin
    @test ParallelWorkspace().scheduling === :static
    @test_throws ArgumentError ParallelWorkspace(scheduling=:unknown)
    profile = [exp(-(x^2+y^2)/3) for x in -3:3, y in -3:3]
    settings = Settings(threshold=12, min_area=2, overlap_area=10,
        flash_fit=FlashFit(profile; min_amplitude=25, gradient_warm_start=true,
                           saturation=230, split_min_rms_gain=4))
    # One large group across strip boundaries, including a saturated seed,
    # followed by several independent fits, a moment and a rejected pixel.
    dense = fill(UInt16(60), 162, 160)
    dense[1:136, 1:140] .= 80
    for y in 8:26:136, x in 8:26:132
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
    reference = ParallelWorkspace(workers=4, tiles=4)
    for mode in (:balanced, :dynamic, :cooperative)
        w = ParallelWorkspace(workers=4, tiles=4, scheduling=mode)
        for (image, bg) in ((dense, 60), (sparse, 60), (single, 60),
                            (dense, fill(60.25, size(dense))), (zero(dense), 0),
                            (view(dense, collect(1:162), :), 60))
            expected = collect_hits(reference, image, bg)
            @test isequal(collect_hits(w, image, bg), expected)
        end
        @test any(s -> !isempty(s.flash_fit_workspace.seed_chunks), w.workers) ==
              (mode === :cooperative && Threads.nthreads() > 1)
        @test_throws CompositeException foreach_detection_parallel!(
            fill(_ -> error("interrupted"), 4), w, dense, settings; background=60)
        @test isequal(collect_hits(w, dense, 60), collect_hits(reference, dense, 60))
        one = ParallelWorkspace(workers=1, tiles=1, scheduling=mode)
        @test isequal(only(collect_hits(one, dense, 60)), vcat(collect_hits(reference, dense, 60)...))
    end
end
