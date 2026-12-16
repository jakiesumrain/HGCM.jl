const FlashTrialVector = NTuple{8,VecElement{Float64}}

# Vectorize across trials while keeping separate, ordered sums for each trial.
@inline add_trials(a, b) = Base.llvmcall("""
    %sum = fadd <8 x double> %0, %1
    ret <8 x double> %sum
    """, FlashTrialVector, Tuple{FlashTrialVector,FlashTrialVector}, a, b)

@inline trial_products(a, b) = Base.llvmcall("""
    %product = fmul <8 x double> %0, %1
    ret <8 x double> %product
    """, FlashTrialVector, Tuple{FlashTrialVector,FlashTrialVector}, a, b)

# Each tuple stores the weights of the eight trial positions at one pixel.
struct FlashTrialPlan
    offset_x::NTuple{8,Int}
    offset_y::NTuple{8,Int}
    total::NTuple{8,Float64}
    variance::NTuple{8,Float64}
    # Kernel-relative weights first. Only optimized compact plans append
    # the detector-aligned weights used by joint position refinement.
    weights::Vector{FlashTrialVector}
    row_prefix::Vector{NTuple{2,NTuple{8,Float64}}}
end

@inline function trial_positions(cx, cy, step)
    return ((cx-step, cy), (cx+step, cy), (cx, cy-step), (cx, cy+step),
            (cx-step, cy-step), (cx+step, cy-step), (cx-step, cy+step), (cx+step, cy+step))
end

function FlashTrialPlan(kernels, cx, cy, step)
    n = size(kernels, 1)
    middle = n ÷ 2
    positions = trial_positions(cx, cy, step)
    dx = map(p -> fld(p[1] + middle, n), positions)
    dy = map(p -> fld(p[2] + middle, n), positions)
    trials = map(positions) do (x, y)
        kernels[mod(x + middle, n) + 1, mod(y + middle, n) + 1]
    end
    weights = [map(kernel -> VecElement(kernel.pixels[i]), trials) for i in eachindex(kernels[1].pixels)]
    w, h = size(first(trials).pixels)
    row_prefix = [(map(k -> k.prefix[row*w+1][1], trials),
                   map(k -> k.prefix[row*w+1][2], trials)) for row in 0:h-1]
    return FlashTrialPlan(dx, dy, map(k -> k.total, trials), map(k -> k.variance, trials),
                          weights, row_prefix)
end

struct FlashKernel
    pixels::Matrix{Float64}
    total::Float64
    variance::Float64
    # Ordered sums through each pixel, including the empty prefix at index 1.
    prefix::Vector{NTuple{2,Float64}}
    correlations::Union{Nothing,Array{Float64,3}}

    function FlashKernel(pixels)
        total = squares = 0.0
        prefix = Vector{NTuple{2,Float64}}(undef, length(pixels)+1)
        prefix[1] = (0.0, 0.0)
        for (i, k) in enumerate(pixels)
            total += k
            squares += k*k
            prefix[i+1] = (total, squares)
        end
        return new(pixels, total, squares - total*total/length(pixels), prefix, nothing)
    end

    FlashKernel(k::FlashKernel, correlations) =
        new(k.pixels, k.total, k.variance, k.prefix, correlations)
end

function validated_profile_peak(profile)
    Base.require_one_based_indexing(profile)
    all(n -> n >= 3 && isodd(n), size(profile)) ||
        throw(ArgumentError("profile dimensions must be odd and at least three"))
    all(v -> isfinite(v) && v >= 0, profile) ||
        throw(ArgumentError("profile must be finite and nonnegative"))
    peak = maximum(profile)
    peak > 0 || throw(ArgumentError("profile must have a positive peak"))
    return peak
end

"""
    FlashFit(profile; min_amplitude, min_separation=1.5, passes=3,
             saturation=Inf, subpixels=4, early_seed_cutoff=true,
             gradient_warm_start=false, split_min_rms_gain=Inf, joint_solver=:reference)

Prepare an odd-sized, nonnegative single-flash profile indexed as `profile[x, y]`,
with its origin at the middle pixel. The fit normalizes it to unit peak.
`min_amplitude` is the smallest accepted fitted peak signal. By default, it
also filters unmasked seeds before refinement. Set `early_seed_cutoff=false`
to apply the cutoff only after refinement. Seeds from saturated regions
always use the final cutoff.
`min_separation` is the minimum distance between fitted centers in one group.
The fit keeps at most one center per nearest detector pixel.
`passes` bounds the rounds of finding residual peaks and refitting their
neighbors in `:profile`, or refining positions in `:joint_profile`.
All profile fits automatically mask above-threshold pixels belonging to
other connected groups. This also applies to the optional pair test.
Pixels at or above `saturation` in the supplied image are masked.
`subpixels` sets the number of grid subdivisions per pixel on each axis.
The fit prepares `subpixels^2` shifted kernels.
`gradient_warm_start=true` tests a gradient-based starting position for each
unmasked seed that reaches refinement. The fitter uses it if the profile fit
has better gain than the integer seed and passes the separation check.
`split_min_rms_gain` enables an experimental one-versus-two flash test.
It is the minimum square root of the squared-error reduction per visible
pixel, in the same units as the image. The default `Inf` disables the test.
For `:joint_profile`, `joint_solver=:optimized` caches fixed-position template
statistics during amplitude sweeps. Experimental `:gram` uses sparse
template interactions and can change rounding. Experimental `:active`
also screens small projected steps in large solves. It can change fitted
weights and detection decisions. Experimental `:spatial` uses the same active
solver with parallel graph construction and split testing on a spatial
ParallelWorkspace. The default is `:reference`.
"""
struct FlashFit{N}
    kernels::Matrix{FlashKernel}
    trial_plans::Array{FlashTrialPlan,3}
    min_amplitude::Float64
    min_separation::Float64
    passes::Int
    saturation::Float64
    early_seed_cutoff::Bool
    gradient_warm_start::Bool
    optimized_joint::Bool
    compact_joint::Bool
    gram_joint::Bool
    active_joint::Bool
    spatial_joint::Bool
    split_min_rms_gain::Float64

    function FlashFit(profile::AbstractMatrix{<:Real}; min_amplitude,
                      min_separation=1.5, passes::Integer=3, saturation=Inf,
                      subpixels::Integer=4, early_seed_cutoff::Bool=true,
                      gradient_warm_start::Bool=false, split_min_rms_gain=Inf,
                      joint_solver::Symbol=:reference)
        peak = validated_profile_peak(profile)
        isfinite(min_amplitude) && min_amplitude > 0 ||
            throw(ArgumentError("min_amplitude must be finite and positive"))
        isfinite(min_separation) && min_separation > 0 ||
            throw(ArgumentError("min_separation must be finite and positive"))
        passes >= 1 || throw(ArgumentError("passes must be positive"))
        saturation > 0 || throw(ArgumentError("saturation must be positive"))
        subpixels >= 1 || throw(ArgumentError("subpixels must be positive"))
        split_min_rms_gain > 0 || throw(ArgumentError("split_min_rms_gain must be positive"))
        joint_solver in (:reference, :optimized, :gram, :active, :spatial) ||
            throw(ArgumentError("joint_solver must be :reference, :optimized, :gram, :active or :spatial"))
        n = Int(subpixels)
        offsets = -(n ÷ 2):(n - 1 - n ÷ 2)
        template = Matrix{Float64}(profile ./ peak)
        kernels = [FlashKernel(shifted_profile(template, dx / n, dy / n)) for dx in offsets, dy in offsets]
        trial_plans = n == 4 ? [FlashTrialPlan(kernels, x, y, step) for x in offsets, y in offsets, step in 1:2] :
                      Array{FlashTrialPlan}(undef, 0, 0, 0)
        compact = joint_solver !== :reference && compact_joint_kernels(kernels)
        compact && n == 4 && append_joint_trial_weights!(trial_plans)
        active = joint_solver in (:active, :spatial)
        gram = joint_solver === :gram || active
        gram && prepare_gram_correlations!(kernels)
        return new{n}(kernels, trial_plans, min_amplitude, min_separation, passes,
                      saturation, early_seed_cutoff, gradient_warm_start,
                      joint_solver === :optimized, compact, gram, active, joint_solver === :spatial,
                      split_min_rms_gain)
    end
end

@inline profile_pixel(p, x, y) = checkbounds(Bool, p, x, y) ? p[x, y] : 0.0

function shifted_profile(p, dx, dy)
    w, h = size(p)
    kernel = zeros(w + 2, h + 2)
    for y in axes(kernel, 2), x in axes(kernel, 1)
        px, py = x - 1 - dx, y - 1 - dy
        i, j = floor(Int, px), floor(Int, py)
        u, v = px - i, py - j
        low = (1-u)*profile_pixel(p, i, j) + u*profile_pixel(p, i+1, j)
        high = (1-u)*profile_pixel(p, i, j+1) + u*profile_pixel(p, i+1, j+1)
        kernel[x, y] = (1-v)*low + v*high
    end
    return kernel
end

struct FittedFlash
    qx::Int
    qy::Int
    amplitude::Float64
end

include("spatial_refinement.jl")
include("joint_cache.jl")
include("joint_gram.jl")

struct FlashFitWorkspace
    residual::Vector{Float64}
    owners::Vector{Int}
    peaks::Vector{FittedFlash}
    seeds::Vector{Tuple{Float64,Int,Int}}
    plateau::Vector{CartesianIndex{2}}
    members::Vector{Bool}
    widths::Vector{Int}
    seed_chunks::Vector{Vector{Tuple{Float64,Int,Int}}}
    refinement::RefinementPlan
end

FlashFitWorkspace() =
    FlashFitWorkspace(Float64[], Int[], FittedFlash[], Tuple{Float64,Int,Int}[],
                      CartesianIndex{2}[], Bool[], Int[], Vector{Tuple{Float64,Int,Int}}[],
                      RefinementPlan())

function fit_image_buffer!(buffer, width, height)
    n = width * height
    length(buffer) < n && resize!(buffer, n)
    # The view lets the vector grow again after this component finishes.
    return reshape(view(buffer, 1:n), width, height)
end

@inline grid_size(::FlashFit{N}) where {N} = N
@inline anchor(q, ::FlashFit{N}) where {N} = fld(q + N ÷ 2, N)
@inline phase(q, ::FlashFit{N}) where {N} = mod(q + N ÷ 2, N) + 1

@inline function fit_flash_at(residual, fit::FlashFit{N}, qx, qy) where {N}
    width, height = size(residual)
    N <= qx <= N*width && N <= qy <= N*height || return 0.0, 0.0
    phase_kernel = fit.kernels[phase(qx, fit), phase(qy, fit)]
    kernel = phase_kernel.pixels
    w, h = size(kernel)
    left, top = anchor(qx, fit) - w ÷ 2 - 1, anchor(qy, fit) - h ÷ 2 - 1
    if !(0 <= left <= width - w && 0 <= top <= height - h)
        return fit_masked_flash(residual, kernel, left, top)
    end
    data = product = 0.0
    @inbounds for j in 1:h, i in 1:w
        z = residual[left + i, top + j]
        if !isfinite(z)
            return finish_masked_flash(residual, phase_kernel, left, top, (j-1)*w+i, data, product)
        end
        data += z
        product += kernel[i, j] * z
    end
    return flash_score(data, product, phase_kernel.total, phase_kernel.variance, w*h)
end

# The first missing sample is at pixel first. Subtracting its weight from
# a rounded total can change the score. Keep the exact prefix and accumulate
# only the surviving suffix, in the same order as fit_masked_flash.
function finish_masked_flash(residual, kernel, left, top, first, data, product)
    w, h = size(kernel.pixels)
    row, col = divrem(first-1, w)
    model, model2 = kernel.prefix[first]
    excluded = 1
    @inbounds for j in row+1:h
        start = j == row+1 ? col+2 : 1
        for i in start:w
            z = residual[left+i, top+j]
            if !isfinite(z)
                excluded += 1
                continue
            end
            k = kernel.pixels[i,j]
            model += k
            model2 += k*k
            data += z
            product += k*z
        end
    end
    n = w*h - excluded
    n >= max(3, cld(w*h, 2)) || return 0.0, 0.0
    return flash_score(data, product, model, model2 - model*model/n, n)
end

@inline function visible_kernel(residual, kernel, left, top)
    cols = max(1, 1-left):min(size(kernel, 1), size(residual, 1)-left)
    rows = max(1, 1-top):min(size(kernel, 2), size(residual, 2)-top)
    return cols, rows
end

function fit_masked_flash(residual, kernel, left, top)
    cols, rows = visible_kernel(residual, kernel, left, top)
    n = 0
    model = model2 = data = product = 0.0
    @inbounds for j in rows, i in cols
        z = residual[left + i, top + j]
        isfinite(z) || continue
        k = kernel[i, j]
        n += 1
        model += k
        model2 += k*k
        data += z
        product += k*z
    end
    n >= max(3, cld(length(cols)*length(rows), 2)) || return 0.0, 0.0
    variance = model2 - model*model/n
    return flash_score(data, product, model, variance, n)
end

@inline function flash_score(data, product, model, variance, n)
    # Eliminate the fitted constant background from the least squares fit.
    variance > eps(Float64) || return 0.0, 0.0
    amplitude = (product - model*data/n) / variance
    isfinite(amplitude) && amplitude > 0 || return 0.0, 0.0
    gain = amplitude*amplitude*variance
    return isfinite(gain) ? (amplitude, gain) : (0.0, 0.0)
end

function update_residual!(residual, fit, peak, sign)
    kernel = fit.kernels[phase(peak.qx, fit), phase(peak.qy, fit)].pixels
    left = anchor(peak.qx, fit) - size(kernel, 1) ÷ 2 - 1
    top = anchor(peak.qy, fit) - size(kernel, 2) ÷ 2 - 1
    amplitude = sign * peak.amplitude
    cols, rows = visible_kernel(residual, kernel, left, top)
    @inbounds for j in rows, i in cols
        residual[left + i, top + j] += amplitude * kernel[i, j]
    end
    return nothing
end

function is_separated(owners, peaks, fit, qx, qy)
    x, y = anchor(qx, fit), anchor(qy, fit)
    reach = ceil(Int, min(fit.min_separation, max(size(owners)...))) + 1
    separation2 = (grid_size(fit) * fit.min_separation)^2
    # The owner grid stores one center per anchor pixel.
    owners[x, y] == 0 || return false
    @inbounds for j in max(1, y-reach):min(y+reach, size(owners, 2)),
                  i in max(1, x-reach):min(x+reach, size(owners, 1))
        id = owners[i, j]
        id == 0 && continue
        peak = peaks[id]
        (peak.qx-qx)^2 + (peak.qy-qy)^2 < separation2 && return false
    end
    return true
end

# Four subdivisions are the common live-processing grid, with steps 2 and 1.
# The scalar scorer handles other grids and detector edges.
@inline function score_flash_trials(residual, fit::FlashFit, cx, cy, step)
    return map(p -> fit_flash_at(residual, fit, p...), trial_positions(cx, cy, step))
end

function score_flash_trials(residual, fit::FlashFit{4}, cx, cy, step)
    width, height = size(residual)
    w, h = size(@inbounds fit.kernels[1].pixels)
    xlo = anchor(cx-step, fit) - w ÷ 2
    ylo = anchor(cy-step, fit) - h ÷ 2
    xhi = anchor(cx+step, fit) + w ÷ 2
    yhi = anchor(cy+step, fit) + h ÷ 2
    positions = trial_positions(cx, cy, step)
    if !(4 <= cx-step && cx+step <= 4width && 4 <= cy-step && cy+step <= 4height &&
         1 <= xlo && xhi <= width && 1 <= ylo && yhi <= height)
        return map(p -> fit_flash_at(residual, fit, p...), positions)
    end

    plan = @inbounds fit.trial_plans[phase(cx, fit), phase(cy, fit), step]
    left = anchor(cx, fit) - w ÷ 2 - 1
    top = anchor(cy, fit) - h ÷ 2 - 1
    offsets = map((dx, dy) -> dx + dy*width, plan.offset_x, plan.offset_y)
    # Check one row at a time. Preserve the completed rows if any lane
    # first encounters a missing pixel, then switch to five masked sums.
    data = product = ntuple(_ -> VecElement(0.0), Val(8))
    pixel = 0
    @inbounds for j in 1:h
        old_data, old_product = data, product
        for i in 1:w
            index = (top + j - 1)*width + left + i
            pixel += 1
            values = map(offset -> VecElement(@inbounds residual[index + offset]), offsets)
            data = add_trials(data, values)
            product = add_trials(product, trial_products(plan.weights[pixel], values))
        end
        if any(v -> !isfinite(v.value), data)
            return masked_trial_scores(residual, plan, offsets, left, top, w, h,
                                       j, old_data, old_product)
        end
    end
    return finish_clean_trials(data, product, plan, w*h)
end

@inline function finish_clean_trials(data, product, plan, area)
    return ntuple(Val(8)) do lane
        flash_score(data[lane].value, product[lane].value, plan.total[lane], plan.variance[lane], area)
    end
end

# Each lane corresponds to a different trial center. A masked sample adds
# zero to all five sums in its lane. Never multiply NaN by zero to mask it.
function masked_trial_scores(residual, plan, offsets, left, top, w, h, row, data, product)
    width = size(residual, 1)
    prefix, prefix2 = plan.row_prefix[row]
    model, squares = map(VecElement, prefix), map(VecElement, prefix2)
    pixel = (row-1)*w
    counts = ntuple(_ -> VecElement(Float64((row-1)*w)), Val(8))
    weights = plan.weights
    @inbounds for j in row:h, i in 1:w
        index = (top + j - 1)*width + left + i
        pixel += 1
        values = map(offset -> VecElement(@inbounds residual[index + offset]), offsets)
        valid = map(z -> isfinite(z.value), values)
        signal = map((ok,z) -> VecElement(ifelse(ok, z.value, 0.0)), valid, values)
        k = map((ok,v) -> VecElement(ifelse(ok, v.value, 0.0)), valid, weights[pixel])
        counts = add_trials(counts, map(ok -> VecElement(Float64(ok)), valid))
        model = add_trials(model, k)
        squares = add_trials(squares, trial_products(k, k))
        data = add_trials(data, signal)
        product = add_trials(product, trial_products(k, signal))
    end
    return finish_masked_trials(data, product, model, squares, counts, w*h)
end

@inline function finish_masked_trials(data, product, model, squares, counts, area)
    return ntuple(Val(8)) do lane
        n = Int(counts[lane].value)
        n >= max(3, cld(area, 2)) || return (0.0, 0.0)
        total = model[lane].value
        variance = squares[lane].value - total*total/n
        flash_score(data[lane].value, product[lane].value, total, variance, n)
    end
end

function gradient_trial_position(residual, qx, qy, n)
    x, y = qx ÷ n, qy ÷ n
    width, height = size(residual)
    1 < x < width && 1 < y < height || return qx, qy
    dx = gradient_offset(residual, x, y, 1, 0, width, height)
    dy = gradient_offset(residual, x, y, 0, 1, width, height)
    # A derivative that encounters a masked pixel can be nonfinite.
    shift_x = isfinite(dx) ? round(Int, n*dx) : 0
    shift_y = isfinite(dy) ? round(Int, n*dy) : 0
    return qx + shift_x, qy + shift_y
end

function refine_flash(residual, owners, peaks, fit, qx, qy, gradient_start=false)
    amplitude, gain = fit_flash_at(residual, fit, qx, qy)
    if gain > 0 && !is_separated(owners, peaks, fit, qx, qy)
        amplitude = gain = 0.0
    end
    best = FittedFlash(qx, qy, amplitude)
    n = grid_size(fit)
    if gradient_start
        x, y = gradient_trial_position(residual, qx, qy, n)
        if (x, y) != (qx, qy)
            trial_amplitude, trial_gain = fit_flash_at(residual, fit, x, y)
            if trial_gain > gain && is_separated(owners, peaks, fit, x, y)
                best = FittedFlash(x, y, trial_amplitude)
                gain = trial_gain
            end
        end
    end
    step = n ÷ 2
    while step > 0
        cx, cy = best.qx, best.qy
        positions = trial_positions(cx, cy, step)
        scores = score_flash_trials(residual, fit, cx, cy, step)
        for lane in eachindex(positions)
            x, y = positions[lane]
            amplitude, trial_gain = scores[lane]
            if trial_gain > gain && is_separated(owners, peaks, fit, x, y)
                best = FittedFlash(x, y, amplitude)
                gain = trial_gain
            end
        end
        step ÷= 2
    end
    return best.amplitude >= fit.min_amplitude ? best : FittedFlash(best.qx, best.qy, 0.0)
end

@inline function peak_neighbor(residual, x, y)
    checkbounds(Bool, residual, x, y) || return -Inf
    value = @inbounds residual[x, y]
    return isfinite(value) ? value : -Inf
end

@inline function flash_seed(residual, x, y)
    left = peak_neighbor(residual, x-1, y)
    right = peak_neighbor(residual, x+1, y)
    top = peak_neighbor(residual, x, y-1)
    bottom = peak_neighbor(residual, x, y+1)
    value = @inbounds residual[x, y]
    return axis_peak(left, value, right) && axis_peak(top, value, bottom)
end

function seed_clipped_regions!(seeds, plateau, owners, group, points, origin, n)
    width, height = size(owners)
    for index in group
        start = points[index] - origin
        owners[start] == -1 || continue
        empty!(plateau)
        push!(plateau, start)
        owners[start] = 0
        sx = sy = 0.0
        head = 1
        while head <= length(plateau)
            x, y = Tuple(plateau[head])
            head += 1
            sx += x
            sy += y
            for j in max(1, y-1):min(height, y+1), i in max(1, x-1):min(width, x+1)
                owners[i, j] == -1 || continue
                owners[i, j] = 0
                push!(plateau, CartesianIndex(i, j))
            end
        end
        # Try the center of the clipped area before its visible wings. This
        # also works if no individual clipped pixel shows a brightness peak.
        qx = round(Int, n*sx/length(plateau))
        qy = round(Int, n*sy/length(plateau))
        push!(seeds, (-Inf, qy, qx))
    end
    return nothing
end

function refit_one!(residual, owners, peaks, fit, i)
    peak = peaks[i]
    iszero(peak.amplitude) && return nothing
    owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = 0
    update_residual!(residual, fit, peak, 1)
    refined = refine_flash(residual, owners, peaks, fit, peak.qx, peak.qy)
    peaks[i] = refined
    if refined.amplitude > 0
        owners[anchor(refined.qx, fit), anchor(refined.qy, fit)] = i
        update_residual!(residual, fit, refined, -1)
    end
    return nothing
end

function refit_flashes!(residual, owners, peaks, fit)
    for i in eachindex(peaks)
        refit_one!(residual, owners, peaks, fit, i)
    end
    return nothing
end

function fit_component!(detections, scratch, image, queue, fit, background;
                        cut, joint=nothing, adaptive=nothing, seed_workers=1,
                        spatial=false)
    points = CartesianIndices(image)
    first_point = points[first(queue)]
    xlo = xhi = first_point[1]
    ylo = yhi = first_point[2]
    for index in queue
        x, y = Tuple(points[index])
        xlo, xhi = min(xlo, x), max(xhi, x)
        ylo, yhi = min(ylo, y), max(yhi, y)
    end
    w, h = size(fit.kernels[1, 1].pixels)
    xlo, xhi = max(1, xlo-w÷2-2), min(size(image, 1), xhi+w÷2+2)
    ylo, yhi = max(1, ylo-h÷2-2), min(size(image, 2), yhi+h÷2+2)
    width, height = xhi-xlo+1, yhi-ylo+1
    residual = fit_image_buffer!(scratch.residual, width, height)
    owners = fit_image_buffer!(scratch.owners, width, height)
    fill!(owners, 0)
    peaks = empty!(scratch.peaks)
    n = grid_size(fit)
    origin = CartesianIndex(xlo-1, ylo-1)
    members = fit_image_buffer!(scratch.members, width, height)
    fill!(members, false)
    for index in queue
        members[points[index] - origin] = true
    end
    clipped = false
    for y in ylo:yhi, x in xlo:xhi
        value = image[x, y]
        i, j = x-xlo+1, y-ylo+1
        if raw_frame(image)[x, y] >= fit.saturation
            residual[i, j] = NaN
            owners[i, j] = -1
            clipped = true
        elseif value > cut && !members[i, j]
            # The fit uses the current component and surrounding pixels at or below
            # the threshold. A neighboring component supplies its own spots.
            residual[i, j] = NaN
        else
            residual[i, j] = Float64(value) - background
        end
    end
    cache = nothing
    if adaptive !== nothing
        fit_adaptive_flashes!(residual, owners, peaks, members, adaptive, scratch, queue, points, origin, clipped)
    elseif joint === nothing
        fit_residual_flashes!(residual, owners, peaks, fit, scratch, queue, points, origin,
                              clipped, seed_workers, spatial)
    else
        if fit.gram_joint
            cache = begin_gram_group!(joint, fit.spatial_joint && spatial ? seed_workers : 1)
        elseif fit.optimized_joint
            if !(joint.joint_windows isa Vector{JointWindow})
                joint.joint_windows = JointWindow[]
            end
            cache = joint.joint_windows::Vector{JointWindow}
        end
        fit_gradient_flashes!(residual, owners, peaks, members, fit, scratch,
                              queue, points, origin, joint.candidates, clipped, cache)
    end
    if adaptive === nothing && isfinite(fit.split_min_rms_gain) && !isempty(peaks)
        original_count = length(peaks)
        if cache isa JointGram && cache.workers > 1 && length(cache.active) >= MIN_SPATIAL_JOBS
            spatial_splits!(scratch.refinement, cache.active, residual, owners, peaks, members,
                            fit, cache.workers)
        elseif cache !== nothing
            split_flashes!(residual, owners, peaks, members, fit, compact_split_score)
        else
            split_flashes!(residual, owners, peaks, members, fit)
        end
        if joint !== nothing && length(peaks) > original_count
            total, visible = joint_residual_stats(residual)
            total = fit_joint_amplitudes!(residual, owners, peaks, fit, total, visible, cache)
            prune_joint_flashes!(residual, owners, peaks, fit, total, visible, cache)
        end
    end
    for peak in peaks
        peak.amplitude > 0 || continue
        push!(detections, Detection(xlo-1 + peak.qx/n, ylo-1 + peak.qy/n,
                                    peak.amplitude, :profile, length(queue)))
    end
    return nothing
end

function score_seeds!(seeds, residual, fit, queue, points, origin, indices)
    n = grid_size(fit)
    @inbounds for i in indices
        x, y = Tuple(points[queue[i]] - origin)
        flash_seed(residual, x, y) || continue
        amplitude, gain = fit_flash_at(residual, fit, n*x, n*y)
        gain > 0 || continue
        fit.early_seed_cutoff && amplitude < fit.min_amplitude && continue
        push!(seeds, (-gain, n*y, n*x))
    end
    return nothing
end

# Only share the read-only scan. Finish all tasks before refining any peak
# or subtracting its profile. The first chunk follows any saturated seeds.
function share_seed_scan!(scratch, residual, fit, queue, points, origin, parts)
    chunks = scratch.seed_chunks
    while length(chunks) < parts - 1
        push!(chunks, similar(scratch.seeds, 0))
    end
    @sync begin
        for i in 2:parts
            Threads.@spawn score_seeds!(empty!(chunks[i-1]), residual, fit, queue, points,
                                        origin, strip_rows(length(queue), parts, i))
        end
        score_seeds!(scratch.seeds, residual, fit, queue, points, origin,
                     strip_rows(length(queue), parts, 1))
    end
    for i in 1:parts-1
        append!(scratch.seeds, chunks[i])
    end
end

function refine_seed(residual, owners, peaks, fit, seed)
    rank, qy, qx = seed
    n = grid_size(fit)
    # An earlier subtraction may have removed this unmasked peak.
    if isfinite(rank) && !flash_seed(residual, qx ÷ n, qy ÷ n)
        return FittedFlash(qx, qy, 0.0)
    end
    return refine_flash(residual, owners, peaks, fit, qx, qy,
                        fit.gradient_warm_start && isfinite(rank))
end

function fit_residual_flashes!(residual, owners, peaks, fit, scratch,
                               queue, points, origin, clipped, seed_workers, spatial)
    seeds = scratch.seeds
    n = grid_size(fit)
    parts = min(seed_workers, length(queue) ÷ 4096)
    workers = spatial ? parts : 1
    for pass in 1:fit.passes
        empty!(seeds)
        if pass == 1 && clipped
            seed_clipped_regions!(seeds, scratch.plateau, owners, queue, points, origin, n)
            fill!(owners, 0)
        end
        if parts > 1
            share_seed_scan!(scratch, residual, fit, queue, points, origin, parts)
        else
            score_seeds!(seeds, residual, fit, queue, points, origin, eachindex(queue))
        end
        isempty(seeds) && break
        sort!(seeds)
        if workers > 1 && length(seeds) >= MIN_SPATIAL_JOBS
            spatial_seeds!(scratch.refinement, residual, owners, peaks, fit, seeds, workers)
        else
            for seed in seeds
                peak = refine_seed(residual, owners, peaks, fit, seed)
                peak.amplitude > 0 || continue
                push!(peaks, peak)
                owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = length(peaks)
                update_residual!(residual, fit, peak, -1)
            end
        end
        refit_pass!(scratch.refinement, residual, owners, peaks, fit, workers)
    end
    refit_pass!(scratch.refinement, residual, owners, peaks, fit, workers)
    return nothing
end
