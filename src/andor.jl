function andor_paths(input)
    if isfile(input)
        return [abspath(input)]
    end
    isdir(input) || throw(ArgumentError("Andor input does not exist: $input"))
    paths = filter(path -> isfile(path) && endswith(lowercase(path), ".h5"),
                   readdir(input; join=true, sort=true))
    isempty(paths) && throw(ArgumentError("no .h5 files found in $input"))
    return paths
end

function append_events!(event_frame, event_x, event_y, event_method, detections, frame)
    for hit in detections
        push!(event_frame, frame)
        push!(event_x, hit.x)
        push!(event_y, hit.y)
        push!(event_method, hit.method === :moment ? 0 : 1)
    end
    return nothing
end

function andor_frame!(hits, workspace, image, settings, background_mode)
    started = time_ns()
    background = background_mode === :sigma_clip ? clipped_background!(workspace, image) : 0.0
    background_s = (time_ns() - started) / 1e9
    started = time_ns()
    centroid!(hits, workspace, image, settings; background)
    detect_s = (time_ns() - started) / 1e9
    return background, background_s, detect_s
end

"""
    run_andor(input, output, settings; batch_size=32, background=:sigma_clip,
              warmup=false, labeling=:runs, tiles=Threads.nthreads())

Read Andor UInt16 HDF5 frames and write detections, frame counts, and timing
data. A directory is read in filename order. Indices in the output are zero-based.
The output must be a new file. See the README for the HDF5 schema.
"""
function run_andor(input::AbstractString, output::AbstractString, settings::Settings;
                   batch_size::Integer=32, background::Symbol=:sigma_clip, warmup::Bool=false,
                   labeling::Symbol=:runs, tiles::Integer=Threads.nthreads())
    batch_size > 0 || throw(ArgumentError("batch_size must be positive"))
    background in (:none, :sigma_clip) || throw(ArgumentError("background must be :none or :sigma_clip"))
    paths = andor_paths(input)
    output = abspath(output)
    ispath(output) && throw(ArgumentError("output already exists: $output"))
    isdir(dirname(output)) || throw(ArgumentError("output directory does not exist: $(dirname(output))"))

    workspace, hits = Workspace(; labeling, tiles), Detection[]
    frame_file, frame_row, frame_timestamp, frame_count = Int[], Int[], Int64[], Int[]
    frame_background, frame_background_s, frame_detect_s = Float64[], Float64[], Float64[]
    batch_first, batch_count, batch_read_s = Int[], Int[], Float64[]
    event_frame, event_x, event_y, event_method = Int[], Float64[], Float64[], UInt8[]
    warmup_s = 0.0
    for (file_index, path) in enumerate(paths)
        h5open(path, "r") do file
            data = file["raw/data"]
            ndims(data) == 3 && eltype(data) == UInt16 ||
                throw(ArgumentError("raw/data must be an Andor UInt16 image stack in $path"))
            width, height, nframes = size(data)
            width > 0 && height > 0 || throw(ArgumentError("empty image dimensions in $path"))
            meta = read(file, "raw/meta")
            ndims(meta) == 2 && size(meta, 1) >= 5 && size(meta, 2) == nframes ||
                throw(ArgumentError("raw/meta must have a timestamp for each frame in $path"))
            if warmup && iszero(warmup_s) && nframes > 0
                started = time_ns()
                sample = data[:, :, 1:min(nframes, 4)]
                for i in axes(sample, 3)
                    andor_frame!(hits, workspace, view(sample, :, :, i), settings, background)
                end
                warmup_s = (time_ns() - started) / 1e9
            end
            for first in 1:batch_size:nframes
                last = min(first + batch_size - 1, nframes)
                started = time_ns()
                stack = data[:, :, first:last]
                read_s = (time_ns() - started) / 1e9
                push!(batch_first, length(frame_count))
                push!(batch_count, last - first + 1)
                push!(batch_read_s, read_s)
                for (i, row) in enumerate(first:last)
                    image = view(stack, :, :, i)
                    offset, prep_s, detect_s = andor_frame!(hits, workspace, image, settings, background)
                    append_events!(event_frame, event_x, event_y, event_method, hits, length(frame_count))
                    push!(frame_file, file_index - 1)
                    push!(frame_row, row - 1)
                    push!(frame_timestamp, 1_000_000_000 * Int64(meta[4, row]) + Int64(meta[5, row]))
                    push!(frame_count, length(hits))
                    push!(frame_background, offset)
                    push!(frame_background_s, prep_s)
                    push!(frame_detect_s, detect_s)
                end
            end
        end
    end
    isempty(frame_count) && throw(ArgumentError("no frames in the Andor input"))
    started = time_ns()
    temp, stream = mktemp(dirname(output))
    close(stream)
    try
        h5open(temp, "w") do file
            attrs = attributes(file)
            attrs["format_version"] = 1
            attrs["background"] = string(background)
            attrs["threshold"] = settings.threshold
            attrs["min_area"] = settings.min_area
            attrs["overlap_area"] = settings.overlap_area
            attrs["merge_radius"] = settings.merge_radius
            attrs["labeling"] = string(labeling)
            attrs["tiles"] = labeling === :tiled ? workspace.labels.tile_limit : 1
            attrs["warmup_s"] = warmup_s
            file["files"] = basename.(paths)
            frames = create_group(file, "frames")
            frames["file_index"], frames["source_row"] = frame_file, frame_row
            frames["timestamp_ns"], frames["count"] = frame_timestamp, frame_count
            frames["background"] = frame_background
            frames["background_s"], frames["detect_s"] = frame_background_s, frame_detect_s
            batches = create_group(file, "batches")
            batches["first_frame"], batches["count"], batches["read_s"] = batch_first, batch_count, batch_read_s
            events = create_group(file, "events")
            events["frame"], events["x"], events["y"] = event_frame, event_x, event_y
            events["method"] = event_method
        end
        mv(temp, output)
    finally
        isfile(temp) && rm(temp)
    end
    write_s = (time_ns() - started) / 1e9
    return (; frames=length(frame_count), events=length(event_frame),
              warmup_s, read_s=sum(batch_read_s), background_s=sum(frame_background_s),
              detect_s=sum(frame_detect_s), write_s)
end
