using PrecompileTools: @setup_workload, @compile_workload

@setup_workload begin
    profile = [exp(-(x^2 + y^2) / 4) for x in -5:5, y in -5:5]
    frame = fill(UInt16(60), 512, 512)
    frame[10:12, 10] .= (110, 150, 110)
    sparse = frame[1:32, 1:32] .- UInt16(60)

    # One connected group across a strip boundary. Its area and 36 peaks
    # allow shared scans and spatial refinement on multithreaded builds.
    frame[209:304, 209:304] .= 95
    flash = round.(UInt16, 150 .* profile)
    for y in 216:16:296, x in 216:16:296
        frame[x-5:x+5, y-5:y+5] .+= flash
    end

    @compile_workload begin
        workspace = Workspace()
        hits = Detection[]
        moments = Settings(threshold=28, overlap_area=length(sparse) + 1)
        centroid!(hits, workspace, sparse, moments)

        fit = FlashFit(profile; min_amplitude=60.0, min_separation=2.0)
        settings = Settings(; threshold=28, min_area=2, overlap_area=40, flash_fit=fit)
        background = clipped_background!(workspace, frame)
        centroid!(hits, workspace, frame, settings; background)

        parallel = ParallelWorkspace(workers=2, tiles=2)
        offset = clipped_background!(parallel, frame)
        foreach_detection_parallel!([identity, identity], parallel, frame, settings;
                                    background=offset)

        # Compile joint fitting on a concrete calibration before callbacks
        # encounter it through the abstract Settings field.
        joint_fit = FlashFit(profile; min_amplitude=60.0, joint_solver=:optimized)
        joint = Settings(; threshold=28, overlap_area=40, overlap_method=:joint_profile,
                         flash_fit=joint_fit)
        centroid!(hits, workspace, frame, joint; background)
    end
end
