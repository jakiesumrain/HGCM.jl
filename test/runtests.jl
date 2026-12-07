using Test
using HDF5
using HGCM

@testset "Centroid coordinates and connected pixels" begin
    ws, hits = Workspace(), Detection[]
    settings = Settings(threshold=5, min_area=2, overlap_area=20)
    image = fill(UInt16(100), 12, 8)
    image[4, 3] = 120
    image[5, 4] = 110
    image[9, 3] = 180
    centroid!(hits, ws, image, settings; background=100)
    @test length(hits) == 1
    @test hits[1].method == :moment
    @test hits[1].x ≈ 3 + 1/3
    @test hits[1].y ≈ 2 + 1/3
    fill!(image, 100)
    @test isempty(centroid!(hits, ws, image, settings; background=100))
    image[1:2, 1] .= [120, 110]
    @test only(centroid!(hits, ws, image, settings; background=100)).x ≈ 1/3
    @test_throws ArgumentError Settings(threshold=NaN, overlap_area=20)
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
    @test stock[1].x == 8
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
    centers = ((9.25, 11.2, 140.0), (16.1, 11.35, 108.0))
    image = [sum(amplitude * exp(-((x - 1 - cx)^2 + (y - 1 - cy)^2) / (2 * 1.6^2))
                 for (cx, cy, amplitude) in centers) for x in 1:30, y in 1:24]
    moment = Settings(threshold=6, overlap_area=1000)
    @test length(centroid!(hits, ws, image, moment)) == 1
    gradient = Settings(threshold=6, overlap_area=20)
    @test length(centroid!(hits, ws, image, gradient)) == 2
    stock = centroid!(Detection[], Workspace(labeling=:stock), image, gradient)
    @test isequal(hits, stock)
    @test isequal(centroid!(Detection[], Workspace(labeling=:tiled, tiles=2), image, gradient), stock)
    sort!(hits; by=hit->hit.x)
    for (hit, (x, y, _)) in zip(hits, centers)
        @test hit.method == :gradient
        @test isapprox(hit.x, x; atol=0.15)
        @test isapprox(hit.y, y; atol=0.15)
    end
    image = zeros(15, 12)
    image[6:7, 7] .= 10
    plateau = Settings(threshold=1, min_area=1, overlap_area=1)
    @test only(centroid!(hits, ws, image, plateau)).x ≈ 5.5
    image[1:2, 1] .= [12, 8]
    stock = centroid!(Detection[], Workspace(labeling=:stock), image, plateau)
    @test stock[1].method == :moment
    @test isequal(centroid!(hits, ws, image, plateau), stock)
    @test isequal(centroid!(hits, Workspace(labeling=:tiled, tiles=2), image, plateau), stock)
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

@testset "Andor files, ordering and empty frames" begin
    mktempdir() do dir
        inputs = mkdir(joinpath(dir, "inputs"))
        image = fill(UInt16(100), 12, 8, 2)
        image[4:5, 3, 2] .= 125
        meta = zeros(Int64, 5, 2)
        meta[4, :] .= 1_700_000_000
        meta[5, :] .= [0, 100]
        for name in ("b.h5", "a.h5")
            h5open(joinpath(inputs, name), "w") do file
                group = create_group(file, "raw")
                group["data"] = image
                group["meta"] = meta
            end
        end
        output = joinpath(dir, "results.h5")
        settings = Settings(threshold=5, min_area=2, overlap_area=20)
        summary = run_andor(inputs, output, settings; batch_size=1, warmup=true)
        @test summary.frames == 4
        @test summary.events == 2
        h5open(output, "r") do file
            @test read(attributes(file)["labeling"]) == "runs"
            @test read(attributes(file)["tiles"]) == 1
            @test read(file, "files") == ["a.h5", "b.h5"]
            @test read(file, "frames/count") == [0, 1, 0, 1]
            @test read(file, "frames/file_index") == [0, 0, 1, 1]
            @test read(file, "frames/source_row") == [0, 1, 0, 1]
            @test read(file, "frames/timestamp_ns")[2] == 1_700_000_000_000_000_100
            @test read(file, "events/frame") == [1, 3]
            @test read(file, "events/x") ≈ [3.5, 3.5]
            @test read(file, "events/y") ≈ [2.0, 2.0]
            @test read(file, "batches/first_frame") == collect(0:3)
        end
        for labeling in (:stock, :tiled)
            comparison = joinpath(dir, "$labeling.h5")
            result = run_andor(inputs, comparison, settings; labeling, tiles=4)
            @test result.frames == summary.frames && result.events == summary.events
            h5open(comparison, "r") do file
                @test read(attributes(file)["labeling"]) == string(labeling)
                @test read(attributes(file)["tiles"]) == (labeling === :tiled ? 4 : 1)
                @test read(file, "frames/count") == [0, 1, 0, 1]
                @test read(file, "events/frame") == [1, 3]
                @test read(file, "events/x") == [3.5, 3.5]
            end
        end
        empty_output = joinpath(dir, "empty.h5")
        high_threshold = Settings(threshold=100, min_area=2, overlap_area=20)
        run_andor(joinpath(inputs, "a.h5"), empty_output, high_threshold)
        @test isempty(h5read(empty_output, "events/x"))
        @test_throws ArgumentError run_andor(inputs, output, settings)
    end
end
