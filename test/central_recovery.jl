@testset "Central recovery preserves outside detections" begin
    center = (51, 49)
    image = [round(UInt16, 60 + 300exp(-((x-center[1])^2 + (y-center[2])^2) / 100))
             for x in 1:104, y in 1:101]
    image[57:58, 49] .+= 130
    image[77, 48:50] .+= 100
    image[19:20, 30] .+= 110
    image[40:41, 86] .+= 120
    untouched = copy(image)
    settings = Settings(threshold=25, min_area=2, overlap_area=length(image)+1)
    recovery = CentralRecovery(; center)
    outside(hit) = hypot(hit.x-center[1], hit.y-center[2]) >= recovery.radius

    for background in (60, fill(60.0, size(image))), labeling in (:runs, :tiled)
        workspace = Workspace(; labeling, tiles=3)
        original = centroid!(Detection[], workspace, image, settings; background)
        hits = copy(original)
        @test centroid!(hits, workspace, image, settings; background, central_recovery=recovery) === hits
        @test isequal(filter(outside, hits), filter(outside, original))
        @test any(hit -> hit.x == 77 && hit.y == 49, filter(outside, hits))
        @test !isequal(filter(!outside, hits), filter(!outside, original))
        @test any(hit -> abs(hit.x-57.5) < 1 && abs(hit.y-49) < 1, hits)
        @test image == untouched

        if background isa Matrix
            @test all(==(60), background)
        end
        blank = fill(UInt16(60), size(image))
        @test isempty(centroid!(hits, workspace, blank, settings; background, central_recovery=recovery))
    end

    original = centroid!(Detection[], Workspace(), image, settings; background=60)
    for radius in (8, 31)
        custom = CentralRecovery(; center, radius)
        protected(hit) = hypot(hit.x-center[1], hit.y-center[2]) >= radius
        hits = centroid!(Detection[], Workspace(), image, settings; background=60,
                         central_recovery=custom)
        @test isequal(filter(protected, hits), filter(protected, original))
    end

    @test_throws ArgumentError CentralRecovery(; center, radius=0)
    @test_throws ArgumentError CentralRecovery(; center=(NaN, 49))
    @test_throws ArgumentError centroid!(Detection[], Workspace(), image, settings;
        central_recovery=CentralRecovery(; center=(0, 49)))
end

@testset "A flash crossing the recovery boundary is counted once" begin
    center = (55, 55)
    recovery = CentralRecovery(; center, radius=26)
    profile = [exp(-(x^2+y^2)/(2*1.3^2)) for x in -8:8, y in -8:8]
    settings = Settings(threshold=28, min_area=2, overlap_area=40, merge_radius=1.5,
        flash_fit=AdaptiveFlashFit(profile; min_amplitude=60, min_separation=2, passes=3,
            subpixels=4, gradient_warm_start=true, split_gain=4),
        overlap_method=:adaptive_profile)
    slope = [60 + 150exp(-((x-55)^2+(y-55)^2)/(2*12^2)) for x in 1:109, y in 1:109]
    workspace = Workspace()
    outside(hit) = hypot(hit.x-55, hit.y-55) >= recovery.radius

    for (r, angle, width, originally_outside) in ((26.0, 0, 1.1, false), (25.82, 31, 1.3, true))
        tx, ty = 55+r*cosd(angle), 55+r*sind(angle)
        raw = UInt16[round(slope[x,y]+85exp(-((x-tx)^2+(y-ty)^2)/(2width^2)))
                     for x in 1:109, y in 1:109]
        near_flash(hit) = hypot(hit.x-tx, hit.y-ty) < 1.4
        standard = centroid!(Detection[], workspace, raw, settings; background=60)
        offsets = HGCM.recovery_background(raw, 60, recovery)
        corrected = centroid!(Detection[], workspace, raw, settings; background=offsets)
        standard_hit = only(filter(near_flash, standard))
        corrected_hit = only(filter(near_flash, corrected))
        @test outside(standard_hit) == originally_outside
        @test outside(corrected_hit) != originally_outside

        merged = centroid!(Detection[], workspace, raw, settings; background=60, central_recovery=recovery)
        @test isequal(filter(near_flash, merged), [standard_hit])
        @test isequal(filter(outside, merged), filter(outside, standard))
    end

    # A close same-side match takes priority over a more distant flash across
    # the circle. Both genuinely separate flashes should survive.
    outer = Detection(81.2, 55.0, 110.0, :moment, 8)
    inner = Detection(80.7, 55.0, 80.0, :moment, 6)
    corrected_inner = Detection(80.8, 55.0, 70.0, :moment, 5)
    @test isequal(HGCM.merge_recovery!([outer, inner], [corrected_inner], recovery),
                  [outer, corrected_inner])
end
