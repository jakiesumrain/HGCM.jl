module HGCM

export Settings, Workspace, ParallelWorkspace, Detection, FlashFit, AdaptiveFlashFit, CentralRecovery, centroid!,
       foreach_detection!, foreach_detection_parallel!, clipped_background!

include("flash_fit.jl")
include("flash_split.jl")
include("flash_joint.jl")
include("flash_adaptive.jl")

"""
Spot selection and overlap settings. Threshold is in background-subtracted ADU.
Profile fitting is the default overlap method. Supply `flash_fit` if the frame
can contain a group of `overlap_area` pixels. Select `:gradient` for gradient splitting,
`:joint_profile` to seed a shared profile fit with the gradient scan, or
`:adaptive_profile` with an `AdaptiveFlashFit` for the experimental width-bank fit.
Set `overlap_area` above the frame's pixel count for moments only.
"""
struct Settings
    threshold::Float64
    min_area::Int
    overlap_area::Int
    merge_radius::Float64
    overlap_method::Symbol
    flash_fit::Union{Nothing,FlashFit,AdaptiveFlashFit}

    function Settings(; threshold, min_area=3, overlap_area, merge_radius=1.5,
                      flash_fit::Union{Nothing,FlashFit,AdaptiveFlashFit}=nothing,
                      overlap_method::Symbol=:profile)
        isfinite(threshold) && threshold > 0 || throw(ArgumentError("threshold must be finite and positive"))
        min_area >= 1 || throw(ArgumentError("min_area must be positive"))
        overlap_area >= min_area || throw(ArgumentError("overlap_area must be at least min_area"))
        isfinite(merge_radius) && merge_radius >= 0 || throw(ArgumentError("merge_radius must be finite and nonnegative"))
        overlap_method in (:profile, :gradient, :joint_profile, :adaptive_profile) ||
            throw(ArgumentError("overlap_method must be :profile, :gradient, :joint_profile or :adaptive_profile"))
        overlap_method === :gradient && flash_fit !== nothing &&
            throw(ArgumentError("overlap_method=:gradient does not use flash_fit"))
        if overlap_method === :adaptive_profile && flash_fit isa FlashFit
            throw(ArgumentError("adaptive_profile requires AdaptiveFlashFit"))
        end
        if overlap_method !== :adaptive_profile && flash_fit isa AdaptiveFlashFit
            throw(ArgumentError("AdaptiveFlashFit requires overlap_method=:adaptive_profile"))
        end
        new(threshold, min_area, overlap_area, merge_radius, overlap_method, flash_fit)
    end
end

"""
One-based subpixel x/y. Weight is the peak signal, the sum of merged peak
signals, or the fitted peak amplitude for `:profile` detections.
`area` counts the above-threshold pixels in the connected group. Multiple
detections from the same group share its area.
"""
struct Detection
    x::Float64
    y::Float64
    weight::Float64
    method::Symbol
    area::Int
end

# A manually constructed detection can omit its area.
Detection(x, y, weight, method) = Detection(x, y, weight, method, 0)

include("labeling.jl")
include("candidate_grid.jl")

"""
    Workspace(; labeling=:runs, tiles=Threads.nthreads())

Scratch space for one caller. Use `:runs` for serial run-length labeling,
`:tiled` for threaded strips, or `:stock` for the original flood fill.
`tiles` sets the maximum number of strips for `:tiled`.
"""
mutable struct Workspace
    visited::BitMatrix
    queue::Vector{Int}
    candidates::Vector{Detection}
    histogram::Vector{Int}
    labels::Union{Nothing,LabelWorkspace}
    candidate_grid::CandidateGrid
    flash_fit_workspace::FlashFitWorkspace
    extra_histograms::Vector{Vector{Int}}
    joint_windows::Union{Nothing,Vector{JointWindow},JointGram}
end

Workspace(visited, queue, candidates, histogram) = Workspace(visited, queue, candidates, histogram, nothing)
Workspace(visited, queue, candidates, histogram, labels) =
    Workspace(visited, queue, candidates, histogram, labels, CandidateGrid())
Workspace(visited, queue, candidates, histogram, labels, candidate_grid) =
    Workspace(visited, queue, candidates, histogram, labels, candidate_grid, FlashFitWorkspace())
Workspace(visited, queue, candidates, histogram, labels, candidate_grid, flash_fit_workspace) =
    Workspace(visited, queue, candidates, histogram, labels, candidate_grid, flash_fit_workspace,
              Vector{Int}[])
Workspace(visited, queue, candidates, histogram, labels, candidate_grid, flash_fit_workspace, extra_histograms) =
    Workspace(visited, queue, candidates, histogram, labels, candidate_grid, flash_fit_workspace,
              extra_histograms, nothing)

function Workspace(; labeling::Symbol=:runs, tiles::Integer=Threads.nthreads())
    labeling in (:runs, :tiled, :stock) || throw(ArgumentError("labeling must be :runs, :tiled, or :stock"))
    tiles > 0 || throw(ArgumentError("tiles must be positive"))
    labels = labeling === :stock ? nothing : LabelWorkspace(labeling === :tiled ? Int(tiles) : 1)
    return Workspace(falses(0, 0), Int[], Detection[], zeros(Int, 65536), labels)
end

include("scheduling.jl")

"""
    ParallelWorkspace(; workers=Threads.nthreads(), tiles=Threads.nthreads(), scheduling=:spatial)

Reusable scratch for one frame processed by `foreach_detection_parallel!`.
Use one callback per worker. `tiles` controls strip labeling and `workers`
controls the number of groups of connected components finalized in parallel.
For fixed profile fits, `:static` keeps contiguous label ranges, `:balanced`
assigns large groups first by pixel count, and `:dynamic` lets workers claim
the next largest group. `:cooperative` also shares large seed scans.
The default `:spatial` also refines independent flashes concurrently.
All schedules except `:static` buffer overlap results to preserve callback order.
"""
struct ParallelWorkspace
    labels::LabelWorkspace
    workers::Vector{Workspace}
    scheduling::Symbol
    schedule::ProfileSchedule
end

function ParallelWorkspace(; workers::Integer=Threads.nthreads(), tiles::Integer=Threads.nthreads(),
                           scheduling::Symbol=:spatial)
    workers > 0 || throw(ArgumentError("workers must be positive"))
    tiles > 0 || throw(ArgumentError("tiles must be positive"))
    scheduling in (:static, :balanced, :dynamic, :cooperative, :spatial) ||
        throw(ArgumentError("unknown parallel scheduling mode: $scheduling"))
    return ParallelWorkspace(LabelWorkspace(Int(tiles)),
                             [Workspace(; labeling=:stock) for _ in 1:Int(workers)],
                             scheduling, ProfileSchedule(Int(workers)))
end

"""
    clipped_background!(workspace, image::AbstractMatrix{UInt16})

Median after at most five passes of clipping at three population standard
deviations around the current median. The histogram avoids sorting a full frame.
For large strided frames, tiled and parallel workspaces can count pixels on
multiple threads. Clipping always uses one histogram for the entire frame.
"""
function clipped_background!(workspace::Workspace, image::AbstractMatrix{UInt16})
    isempty(image) && throw(ArgumentError("image is empty"))
    labels = workspace.labels
    limit = isnothing(labels) ? 1 : labels.tile_limit
    strips = background_strips(image, limit)
    while length(workspace.extra_histograms) < strips - 1
        push!(workspace.extra_histograms, similar(workspace.histogram))
    end
    return frame_background!(workspace, image, strips)
end

function clipped_background!(workspace::ParallelWorkspace, image::AbstractMatrix{UInt16})
    isempty(image) && throw(ArgumentError("image is empty"))
    return frame_background!(workspace, image, background_strips(image, length(workspace.workers)))
end

# Amortize clearing and merging 65,536 counters per strip. As in labeling,
# only share in-memory strided images between tasks.
background_strips(image, limit) = 1
background_strips(image::StridedMatrix, limit) =
    max(1, min(limit, Threads.nthreads(), size(image, 2), length(image) ÷ 131072))

strip_histogram(ws::Workspace, i) = i == 1 ? ws.histogram : ws.extra_histograms[i - 1]
strip_histogram(ws::ParallelWorkspace, i) = ws.workers[i].histogram

function count_pixels!(hist, image)
    fill!(hist, 0)
    @inbounds for value in image
        hist[Int(value) + 1] += 1
    end
    return findlast(>(0), hist)::Int
end

function frame_background!(workspace, image, strips)
    hist = strip_histogram(workspace, 1)
    if strips == 1
        hi = count_pixels!(hist, image)
    else
        # Camera frames often occupy only a few hundred of the 65,536 bins.
        # Track each strip's last populated bin to skip merging long zero tails.
        lastbins = Vector{Int}(undef, strips)
        Threads.@threads for i in 1:strips
            rows = strip_rows(size(image, 2), strips, i)
            lastbins[i] = count_pixels!(strip_histogram(workspace, i), view(image, :, rows))
        end
        for i in 2:strips
            partial = strip_histogram(workspace, i)
            @inbounds @simd for bin in 1:lastbins[i]
                hist[bin] += partial[bin]
            end
        end
        hi = maximum(lastbins)
    end
    lo = findfirst(>(0), hist)::Int
    for _ in 1:5
        center, spread = histogram_stats(hist, lo, hi)
        new_lo = max(lo, ceil(Int, center - 3spread))
        new_hi = min(hi, floor(Int, center + 3spread))
        new_lo == lo && new_hi == hi && return center - 1
        # If the included pixels stayed the same, another pass gives the same bounds.
        lo, hi = new_lo, new_hi
    end
    center, _ = histogram_stats(hist, lo, hi)
    return center - 1
end

function histogram_stats(hist, lo, hi)
    n = 0
    first_moment = 0.0
    second_moment = 0.0
    # Use coordinates relative to the lowest bin to reduce cancellation.
    @inbounds for i in lo:hi
        count = hist[i]
        position = Float64(i - lo)
        n += count
        first_moment += count * position
        second_moment += count * position^2
    end
    lower_rank = (n + 1) ÷ 2
    upper_rank = n ÷ 2 + 1
    cumulative = 0
    first_bin = 0
    @inbounds for i in lo:hi
        cumulative += hist[i]
        if cumulative >= lower_rank && first_bin == 0
            first_bin = i
        end
        if cumulative >= upper_rank
            mean = first_moment / n
            deviation = sqrt(max(0.0, second_moment / n - mean^2))
            return (first_bin + i) / 2, deviation
        end
    end
    error("sigma clipping removed every pixel")
end

# Read corrected pixels on demand, keeping raw ADU available for saturation.
struct CorrectedFrame{I<:AbstractMatrix,B<:AbstractMatrix} <: AbstractMatrix{Float64}
    raw::I
    dark::B
end

Base.size(frame::CorrectedFrame) = size(frame.raw)
Base.@propagate_inbounds function Base.getindex(frame::CorrectedFrame, indices::Vararg{Int,N}) where N
    offset = Float64(frame.dark[indices...])
    isfinite(offset) || throw(ArgumentError("background pixels must be finite"))
    return Float64(frame.raw[indices...]) - offset
end

raw_frame(image) = image
raw_frame(image::CorrectedFrame) = image.raw
threadable(image) = image isa StridedMatrix
threadable(image::CorrectedFrame) = threadable(image.raw) && threadable(image.dark)

const Background = Union{Real,AbstractMatrix{<:Real}}

function prepare_frame(image, settings, background::Real)
    validate_centroid_input(image, settings, background)
    return image, background
end

function prepare_frame(image, settings, background::AbstractMatrix)
    validate_centroid_input(image, settings, 0)
    Base.require_one_based_indexing(background)
    size(image) == size(background) || throw(DimensionMismatch("background must match the frame size"))
    return CorrectedFrame(image, background), 0.0
end

@inline axis_peak(a, b, c) = b >= a && b >= c && (b > a || b > c)

@inline function gradient_offset(image, x, y, dx, dy, width, height)
    @inbounds center = Float64(image[x + dx, y + dy]) - image[x - dx, y - dy]
    iszero(center) && return 0.0
    side = center > 0 ? 1 : -1
    far_x, far_y = x + 2side * dx, y + 2side * dy
    1 <= far_x <= width && 1 <= far_y <= height || return 0.0
    @inbounds other = side * (Float64(image[far_x, far_y]) - image[x, y])
    signbit(center) == signbit(other) && !iszero(other) && return 0.0
    return side * center / (center - other)
end

include("central_recovery.jl")

"""
    centroid!(detections, workspace, image, settings; background=0, central_recovery=nothing)

Detect spots in one 2D frame indexed as `image[x, y]`. Replace the contents of
`detections` with those spots and return the vector. The center of
`image[1, 1]` is `(1.0, 1.0)`. Pass a finite scalar or a same-size matrix
of finite offsets as `background`. Matrix subtraction uses Float64 and keeps
the supplied image intact. Saturation always refers to the raw image.

Pass a `CentralRecovery` to replace detections strictly inside its circle
using a second pass with a smooth local background. Original detections at
or outside the radius retain their values and order. When a matched detection
crosses the boundary between the two passes, HGCM retains its original record.
"""
function centroid!(detections::Vector{Detection}, workspace::Workspace,
                   image::AbstractMatrix{<:Real}, settings::Settings; background::Background=0,
                   central_recovery::Union{Nothing,CentralRecovery}=nothing)
    if central_recovery !== nothing && !isempty(image)
        return recover_centroids!(detections, workspace, image, settings, background, central_recovery)
    end
    frame, offset = prepare_frame(image, settings, background)
    empty!(detections)
    centroid_frame!(detections, workspace, frame, settings, offset)
    return detections
end

struct DetectionCallback{F}
    emit::F
end

@inline function Base.push!(sink::DetectionCallback, detection::Detection)
    sink.emit(detection)
    return sink
end

@inline function Base.append!(sink::DetectionCallback, detections::Vector{Detection})
    for detection in detections
        push!(sink, detection)
    end
    return sink
end

"""
    foreach_detection!(emit, workspace, image, settings; background=0)

Call `emit(detection)` once per finalized detection in the same order as
`centroid!`. Calls are synchronous and serial, including with tiled labeling.
Gradient detections are emitted after candidate merging for their component.
Profile detections are emitted after refitting their component.
Callback return values are ignored. This function returns `nothing`.

Pass the image and background in the same units as for `centroid!`. Keep the
image and workspace available to this call until all callbacks finish.
"""
function foreach_detection!(emit, workspace::Workspace, image::AbstractMatrix{<:Real},
                            settings::Settings; background::Background=0)
    frame, offset = prepare_frame(image, settings, background)
    return centroid_frame!(DetectionCallback(emit), workspace, frame, settings, offset)
end

"""
    foreach_detection_parallel!(emitters, workspace::ParallelWorkspace, image, settings; background=0)

Label the frame and join strip boundaries, then finalize independent connected
components. Provide one callable per worker in a tuple or a one-based vector.
Each callable receives a consecutive part of the usual detection sequence and
may run concurrently with other callables. Callables can receive no hits.

Keep the image and workspace available until the call returns. Give each
callable separate mutable state or synchronize access to shared state. On
failure, some callables may already have received detections. This call waits
for the workers and returns `nothing` on success.
"""
function foreach_detection_parallel!(emitters::Union{Tuple,AbstractVector},
                                     workspace::ParallelWorkspace, image::AbstractMatrix{<:Real},
                                     settings::Settings; background::Background=0)
    Base.require_one_based_indexing(emitters)
    length(emitters) == length(workspace.workers) ||
        throw(ArgumentError("provide one emitter per worker"))
    frame, offset = prepare_frame(image, settings, background)
    return parallel_frame!(emitters, workspace, frame, settings, offset)
end

function parallel_frame!(emitters, workspace, image, settings, background)
    isempty(image) && return nothing

    cut = settings.threshold + background
    if promote_type(Float64, typeof(background)) !== Float64
        return flood_centroid!(DetectionCallback(first(emitters)), first(workspace.workers),
                               image, settings, cut, background)
    end

    parents, components = label_components!(workspace.labels, image, cut, background)
    isempty(parents) && return nothing
    workers = min(length(emitters), length(parents))
    if workspace.scheduling === :spatial && settings.overlap_method === :joint_profile &&
       length(emitters) > 1 && threadable(image) && settings.overlap_area <= length(image) &&
       (settings.flash_fit::FlashFit).spatial_joint
        return scheduled_profiles!(emitters, workspace, image, settings, cut, background,
                                   parents, components, workers, settings)
    end
    if workspace.scheduling !== :static && settings.overlap_method === :profile &&
       length(emitters) > 1 && threadable(image) && settings.overlap_area <= length(image)
        return scheduled_profiles!(emitters, workspace, image, settings, cut, background,
                                   parents, components, workers)
    end
    if workers == 1 || !threadable(image)
        return finalize_components!(DetectionCallback(first(emitters)), first(workspace.workers),
                                    image, settings, cut, background, parents, components,
                                    eachindex(parents))
    end

    Threads.@threads :dynamic for worker in 1:workers
        indices = strip_rows(length(parents), workers, worker)
        finalize_components!(DetectionCallback(emitters[worker]), workspace.workers[worker],
                             image, settings, cut, background, parents, components, indices)
    end
    return nothing
end

function validate_centroid_input(image, settings, background)
    Base.require_one_based_indexing(image)
    isfinite(background) || throw(ArgumentError("background must be finite"))
    if settings.overlap_method !== :gradient && settings.flash_fit === nothing &&
       settings.overlap_area <= length(image)
        throw(ArgumentError("provide flash_fit for profile fitting, choose overlap_method=:gradient, or set overlap_area above length(image)"))
    end
    return nothing
end

function centroid_frame!(detections, workspace, image, settings, background)
    isempty(image) && return nothing
    labels = workspace.labels
    cut = settings.threshold + background
    if labels === nothing || promote_type(Float64, typeof(background)) !== Float64
        flood_centroid!(detections, workspace, image, settings, cut, background)
    else
        runs_centroid!(detections, workspace, labels, image, settings, cut, background)
    end
    return nothing
end

function reset_visited!(workspace, dimensions)
    if size(workspace.visited) != dimensions
        workspace.visited = falses(dimensions)
    else
        fill!(workspace.visited, false)
    end
    return workspace.visited
end

function trace_component!(workspace, image, index, cut, background)
    width, height = size(image)
    visited, queue = workspace.visited, workspace.queue
    empty!(queue)
    push!(queue, index)
    @inbounds visited[index] = true
    head = 1
    weight = mx = my = peak = 0.0
    @inbounds while head <= length(queue)
        current = queue[head]
        head += 1
        y, x = divrem(current - 1, width)
        y += 1
        x += 1
        value = Float64(image[current]) - background
        weight += value
        mx += value * x
        my += value * y
        peak = max(peak, value)
        for ny in max(y - 1, 1):min(y + 1, height), nx in max(x - 1, 1):min(x + 1, width)
            neighbor = nx + (ny - 1) * width
            if !visited[neighbor] && image[neighbor] > cut
                visited[neighbor] = true
                push!(queue, neighbor)
            end
        end
    end
    return weight, mx, my, peak
end

function gradient_candidates!(workspace, image, background, merge_radius; saturation=nothing)
    queue, candidates = workspace.queue, workspace.candidates
    area = length(queue)
    width, height = size(image)
    empty!(candidates)
    grid = workspace.candidate_grid
    reset_candidate_grid!(grid, merge_radius, max(width, height))
    @inbounds for current in queue
        y, x = divrem(current - 1, width)
        y += 1
        x += 1
        value = image[x, y]
        saturation !== nothing && raw_frame(image)[x, y] >= saturation && continue
        if 1 < x < width && 1 < y < height
            axis_peak(image[x - 1, y], value, image[x + 1, y]) || continue
            axis_peak(image[x, y - 1], value, image[x, y + 1]) || continue
        else
            # Joint fitting can use the visible part of a flash at an edge.
            saturation !== nothing && flash_seed(image, x, y) || continue
        end
        sx = 1 < x < width ? gradient_offset(image, x, y, 1, 0, width, height) : 0.0
        sy = 1 < y < height ? gradient_offset(image, x, y, 0, 1, width, height) : 0.0
        saturation !== nothing && !(isfinite(sx) && isfinite(sy)) && continue
        peak_value = Float64(value) - background
        merge_candidate!(candidates, grid, Detection(x + sx, y + sy, peak_value, :gradient, area),
                         merge_radius)
    end
    return candidates
end

function append_traced!(detections, workspace, image, settings, background, weight, mx, my, peak)
    queue = workspace.queue
    area = length(queue)
    if area >= settings.overlap_area
        if settings.overlap_method === :adaptive_profile
            adaptive = settings.flash_fit::AdaptiveFlashFit
            fit_component!(detections, workspace.flash_fit_workspace, image, queue,
                           adaptive.nominal, background; adaptive, cut=settings.threshold + background)
            return nothing
        end
        if settings.overlap_method === :profile
            fit_component!(detections, workspace.flash_fit_workspace, image, queue,
                           settings.flash_fit::FlashFit, background; cut=settings.threshold + background)
            return nothing
        end
        if settings.overlap_method === :joint_profile
            fit = settings.flash_fit::FlashFit
            gradient_candidates!(workspace, image, background, settings.merge_radius;
                                 saturation=fit.saturation)
            fit_component!(detections, workspace.flash_fit_workspace, image, queue, fit, background;
                           joint=workspace, cut=settings.threshold + background)
            return nothing
        end
        candidates = gradient_candidates!(workspace, image, background, settings.merge_radius)
        if !isempty(candidates)
            append!(detections, candidates)
            return nothing
        end
    end
    push!(detections, Detection(mx / weight, my / weight, peak, :moment, area))
    return nothing
end

function flood_centroid!(detections, workspace, image, settings, cut, background)
    visited = reset_visited!(workspace, size(image))
    # For UInt16 seeds, compare integers instead of converting each pixel.
    # Floor preserves strict >, including fractional and out-of-range cuts.
    seed_cut = image isa Matrix{UInt16} && cut isa Float64 ?
               floor(Int, clamp(cut, -1.0, Float64(typemax(UInt16)))) : cut
    @inbounds for index in 1:length(image)
        image[index] > seed_cut && !visited[index] || continue
        moments = trace_component!(workspace, image, index, cut, background)
        length(workspace.queue) >= settings.min_area || continue
        append_traced!(detections, workspace, image, settings, background, moments...)
    end
    return nothing
end

function runs_centroid!(detections, workspace, labels, image, settings, cut, background)
    parents, components = label_components!(labels, image, cut, background)
    return finalize_components!(detections, workspace, image, settings, cut, background,
                                parents, components, eachindex(parents))
end

function finalize_components!(detections, workspace, image, settings, cut, background,
                              parents, components, indices)
    visited_ready = false
    @inbounds for i in indices
        parents[i] == i || continue
        component = components[i]
        component.area >= settings.min_area || continue
        if component.area >= settings.overlap_area
            if !visited_ready
                reset_visited!(workspace, size(image))
                visited_ready = true
            end
            # Candidate merging depends on order. Replay the original queue only for this group.
            moments = trace_component!(workspace, image, component.first_pixel, cut, background)
            append_traced!(detections, workspace, image, settings, background, moments...)
        else
            push!(detections, Detection(component.mx / component.weight, component.my / component.weight,
                                        component.peak, :moment, component.area))
        end
    end
    return nothing
end

include("precompile.jl")

end
