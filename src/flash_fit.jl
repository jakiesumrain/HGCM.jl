"""
    FlashFit(profile; min_amplitude, min_separation=1.5, passes=3, saturation=Inf)

Prepare an odd-sized, nonnegative single-flash profile indexed as `profile[x, y]`,
with its origin at the middle pixel. The fit normalizes it to unit peak.
`min_amplitude` is the smallest fitted peak signal in image intensity units.
`min_separation` is the minimum distance between fitted centers in one group.
The fit keeps at most one center per nearest detector pixel.
`passes` bounds the rounds of finding residual peaks and refitting their
neighbors. Pixels at or above `saturation` in the supplied image are masked.
"""
struct FlashFit
    kernels::Matrix{Matrix{Float64}}
    min_amplitude::Float64
    min_separation::Float64
    passes::Int
    saturation::Float64

    function FlashFit(profile::AbstractMatrix{<:Real}; min_amplitude,
                      min_separation=1.5, passes::Integer=3, saturation=Inf)
        Base.require_one_based_indexing(profile)
        all(n -> n >= 3 && isodd(n), size(profile)) ||
            throw(ArgumentError("profile dimensions must be odd and at least three"))
        all(v -> isfinite(v) && v >= 0, profile) ||
            throw(ArgumentError("profile must be finite and nonnegative"))
        peak = maximum(profile)
        peak > 0 || throw(ArgumentError("profile must have a positive peak"))
        isfinite(min_amplitude) && min_amplitude > 0 ||
            throw(ArgumentError("min_amplitude must be finite and positive"))
        isfinite(min_separation) && min_separation > 0 ||
            throw(ArgumentError("min_separation must be finite and positive"))
        passes >= 1 || throw(ArgumentError("passes must be positive"))
        saturation > 0 || throw(ArgumentError("saturation must be positive"))
        template = Matrix{Float64}(profile ./ peak)
        kernels = [shifted_profile(template, dx / 4, dy / 4) for dx in -2:1, dy in -2:1]
        return new(kernels, min_amplitude, min_separation, passes, saturation)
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

@inline anchor(q) = fld(q + 2, 4)
@inline phase(q) = mod(q + 2, 4) + 1

@inline function fit_flash_at(residual, fit, qx, qy)
    kernel = fit.kernels[phase(qx), phase(qy)]
    w, h = size(kernel)
    left, top = anchor(qx) - w ÷ 2 - 1, anchor(qy) - h ÷ 2 - 1
    0 <= left <= size(residual, 1) - w && 0 <= top <= size(residual, 2) - h ||
        return 0.0, 0.0
    n = 0
    model = model2 = data = product = 0.0
    @inbounds for j in 1:h, i in 1:w
        z = residual[left + i, top + j]
        isfinite(z) || continue
        k = kernel[i, j]
        n += 1
        model += k
        model2 += k*k
        data += z
        product += k*z
    end
    n >= cld(w*h, 2) || return 0.0, 0.0
    # Eliminate the fitted constant background from the two-parameter least squares fit.
    variance = model2 - model*model/n
    variance > eps(Float64) || return 0.0, 0.0
    amplitude = (product - model*data/n) / variance
    amplitude >= fit.min_amplitude || return 0.0, 0.0
    return amplitude, amplitude*amplitude*variance
end

function update_residual!(residual, fit, peak, sign)
    kernel = fit.kernels[phase(peak.qx), phase(peak.qy)]
    left = anchor(peak.qx) - size(kernel, 1) ÷ 2 - 1
    top = anchor(peak.qy) - size(kernel, 2) ÷ 2 - 1
    amplitude = sign * peak.amplitude
    @inbounds for j in axes(kernel, 2), i in axes(kernel, 1)
        residual[left + i, top + j] += amplitude * kernel[i, j]
    end
    return nothing
end

function is_separated(owners, peaks, fit, qx, qy)
    x, y = anchor(qx), anchor(qy)
    reach = ceil(Int, min(fit.min_separation, max(size(owners)...))) + 1
    separation2 = (4 * fit.min_separation)^2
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

function refine_flash(residual, owners, peaks, fit, qx, qy)
    amplitude, gain = fit_flash_at(residual, fit, qx, qy)
    if gain > 0 && !is_separated(owners, peaks, fit, qx, qy)
        amplitude = gain = 0.0
    end
    best = FittedFlash(qx, qy, amplitude)
    for step in (2, 1)
        cx, cy = best.qx, best.qy
        for (dx, dy) in ((-step, 0), (step, 0), (0, -step), (0, step))
            x, y = cx + dx, cy + dy
            amplitude, trial_gain = fit_flash_at(residual, fit, x, y)
            if trial_gain > gain && is_separated(owners, peaks, fit, x, y)
                best = FittedFlash(x, y, amplitude)
                gain = trial_gain
            end
        end
    end
    return best
end

function refit_flashes!(residual, owners, peaks, fit)
    for i in eachindex(peaks)
        peak = peaks[i]
        iszero(peak.amplitude) && continue
        owners[anchor(peak.qx), anchor(peak.qy)] = 0
        update_residual!(residual, fit, peak, 1)
        refined = refine_flash(residual, owners, peaks, fit, peak.qx, peak.qy)
        peaks[i] = refined
        if refined.amplitude > 0
            owners[anchor(refined.qx), anchor(refined.qy)] = i
            update_residual!(residual, fit, refined, -1)
        end
    end
    return nothing
end

function fit_component!(detections, image, queue, fit, background)
    points = CartesianIndices(image)
    first_point = points[first(queue)]
    xlo = xhi = first_point[1]
    ylo = yhi = first_point[2]
    for index in queue
        x, y = Tuple(points[index])
        xlo, xhi = min(xlo, x), max(xhi, x)
        ylo, yhi = min(ylo, y), max(yhi, y)
    end
    w, h = size(fit.kernels[1, 1])
    xlo, xhi = max(1, xlo-w÷2-2), min(size(image, 1), xhi+w÷2+2)
    ylo, yhi = max(1, ylo-h÷2-2), min(size(image, 2), yhi+h÷2+2)
    residual = Matrix{Float64}(undef, xhi-xlo+1, yhi-ylo+1)
    for y in ylo:yhi, x in xlo:xhi
        value = image[x, y]
        residual[x-xlo+1, y-ylo+1] = value >= fit.saturation ? NaN : Float64(value) - background
    end
    owners = zeros(Int, size(residual))
    peaks = FittedFlash[]
    seeds = Tuple{Float64,Int,Int}[]
    for _ in 1:fit.passes
        empty!(seeds)
        @inbounds for index in queue
            px, py = Tuple(points[index])
            x, y = px-xlo+1, py-ylo+1
            1 < x < size(residual, 1) && 1 < y < size(residual, 2) || continue
            value = residual[x, y]
            axis_peak(residual[x-1, y], value, residual[x+1, y]) || continue
            axis_peak(residual[x, y-1], value, residual[x, y+1]) || continue
            _, gain = fit_flash_at(residual, fit, 4x, 4y)
            gain > 0 && push!(seeds, (-gain, y, x))
        end
        isempty(seeds) && break
        sort!(seeds)
        for (_, y, x) in seeds
            peak = refine_flash(residual, owners, peaks, fit, 4x, 4y)
            peak.amplitude > 0 || continue
            push!(peaks, peak)
            owners[anchor(peak.qx), anchor(peak.qy)] = length(peaks)
            update_residual!(residual, fit, peak, -1)
        end
        refit_flashes!(residual, owners, peaks, fit)
    end
    refit_flashes!(residual, owners, peaks, fit)
    for peak in peaks
        peak.amplitude > 0 || continue
        push!(detections, Detection(xlo-1 + peak.qx/4, ylo-1 + peak.qy/4,
                                    peak.amplitude, :profile, length(queue)))
    end
    return nothing
end
