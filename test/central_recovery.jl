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
