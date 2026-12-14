"""
    CentralRecovery(; center, radius=26)

Opt-in central flash recovery for `centroid!`. Use a one-based detector
`center=(x, y)` and a positive replacement `radius` in pixels. The center is
fixed for output selection. The smooth background can follow a small per-frame
shift near that center.
"""
struct CentralRecovery
    center::NTuple{2,Float64}
    radius::Float64

    function CentralRecovery(; center::Tuple{Real,Real}, radius::Real=26)
        all(isfinite, center) || throw(ArgumentError("recovery center must be finite"))
        isfinite(radius) && radius > 0 ||
            throw(ArgumentError("recovery radius must be finite and positive"))
        return new(Float64.(center), radius)
    end
end

recovery_distance(hit, recovery) = hypot(hit.x - recovery.center[1], hit.y - recovery.center[2])

const CENTRAL_SMOOTHING = exp.(-((-11:11) ./ 2.75).^2 ./ 2)

# Reflect at the edge of the small window used to locate the broad maximum.
function reflect_pixel(index, bounds)
    offset = mod(index - first(bounds), 2 * length(bounds))
    return min(first(bounds) + offset, last(bounds) + length(bounds) - offset)
end

function pedestal_center(frame, center)
    x, y = round.(Int, center)
    width, height = size(frame)
    window_x, window_y = max(1, x-9):min(width, x+9), max(1, y-9):min(height, y+9)
    xs, ys = max(1, x-3):min(width, x+3), max(1, y-3):min(height, y+3)
    smoothed = [
        sum(wx * wy * frame[reflect_pixel(px+ix-12, window_x), reflect_pixel(py+iy-12, window_y)]
            for (ix, wx) in enumerate(CENTRAL_SMOOTHING), (iy, wy) in enumerate(CENTRAL_SMOOTHING))
        for px in xs, py in ys
    ]
    peak_x = max(1, x-2)-first(xs)+1:min(width, x+2)-first(xs)+1
    peak_y = max(1, y-2)-first(ys)+1:min(height, y+2)-first(ys)+1
    # Match camera row order when equal pixels share the maximum.
    peak = argmax(view(smoothed, peak_x, peak_y))
    ix, iy = peak_x[peak[1]], peak_y[peak[2]]
    dx = 1 < ix < length(xs) ? peak_offset(smoothed[ix-1, iy], smoothed[ix, iy], smoothed[ix+1, iy]) : 0.0
    dy = 1 < iy < length(ys) ? peak_offset(smoothed[ix, iy-1], smoothed[ix, iy], smoothed[ix, iy+1]) : 0.0
    return xs[ix] + dx, ys[iy] + dy
end

function peak_offset(left, middle, right)
    curvature = left - 2middle + right
    curvature < 0 || return 0.0
    return clamp(0.5 * (left - right) / curvature, -0.5, 0.5)
end

function decreasing_profile!(levels, weights)
    # Pool neighboring annuli when the outer sample is brighter.
    starts = Int[]
    means = Float64[]
    masses = Float64[]
    for i in eachindex(levels)
        push!(starts, i)
        push!(means, levels[i])
        push!(masses, weights[i])
        while length(means) > 1 && means[end-1] < means[end]
            mass = pop!(masses)
            mean = pop!(means)
            pop!(starts)
            means[end] = (means[end] * masses[end] + mean * mass) / (masses[end] + mass)
            masses[end] += mass
        end
    end
    for i in eachindex(starts)
        stop = i < length(starts) ? starts[i+1]-1 : length(levels)
        levels[starts[i]:stop] .= means[i]
    end
    return levels
end

# Every caller supplies a nonempty vector of radii or camera levels.
function annular_median!(samples)
    invalid = findfirst(isnan, samples)
    invalid === nothing || return samples[invalid]
    n = length(samples)
    middle = cld(n, 2)
    isodd(n) && return partialsort!(samples, middle)
    pair = partialsort!(samples, middle:middle+1)
    return pair[1]/2 + pair[2]/2
end

function pedestal_profile(frame, cx, cy)
    values = [Float64[] for _ in 1:36]
    distances = [Float64[] for _ in 1:36]
    for y in max(1, ceil(Int, cy-36)):min(size(frame, 2), floor(Int, cy+36)),
        x in max(1, ceil(Int, cx-36)):min(size(frame, 1), floor(Int, cx+36))
        r = hypot(x-cx, y-cy)
        band = floor(Int, r+0.5)+1
        band > length(values) && continue
        push!(values[band], frame[x, y])
        push!(distances[band], r)
    end
    bands = findall(!isempty, values)
    radii = [annular_median!(distances[i]) for i in bands]
    reference = findfirst(>=(28), radii)
    reference === nothing && return radii, zeros(length(radii))
    levels = [annular_median!(values[i]) for i in bands]
    decreasing_profile!(levels, [sqrt(length(values[i])) for i in bands])
    outer_level = annular_median!(levels[reference:end])
    return radii, max.(0, levels .- outer_level)
end

function endpoint_slope(h, next_h, slope, next_slope)
    d = ((2h + next_h) * slope - h * next_slope) / (h + next_h)
    return clamp(d, 3slope, 0)
end

function pedestal_slopes(radii, levels)
    h = diff(radii)
    slopes = diff(levels) ./ h
    deriv = zeros(length(radii))
    for i in 2:length(radii)-1
        slopes[i-1] < 0 && slopes[i] < 0 || continue
        left, right = 2h[i] + h[i-1], h[i] + 2h[i-1]
        deriv[i] = (left + right) / (left / slopes[i-1] + right / slopes[i])
    end
    deriv[1] = endpoint_slope(h[1], h[2], slopes[1], slopes[2])
    deriv[end] = endpoint_slope(h[end], h[end-1], slopes[end], slopes[end-1])
    return deriv
end

function pedestal_value(r, radii, levels, deriv)
    i = clamp(searchsortedlast(radii, r), 1, length(radii)-1)
    h = radii[i+1] - radii[i]
    t = clamp((r-radii[i]) / h, 0, 1)
    a = (1-t)^2 * ((1+2t) * levels[i] + t*h * deriv[i])
    b = t^2 * ((3-2t) * levels[i+1] + (t-1)*h * deriv[i+1])
    blend = clamp((r-23)/15, 0, 1)
    taper = 1 - blend^3 * (10 + blend * (-15 + 6blend))
    return (a+b) * taper
end

function recovery_background(frame, background, recovery)
    cx, cy = recovery.center
    width, height = size(frame)
    1 <= cx <= width && 1 <= cy <= height ||
        throw(ArgumentError("recovery center must be inside the frame"))
    cx, cy = pedestal_center(frame, recovery.center)
    radii, levels = pedestal_profile(frame, cx, cy)
    length(radii) >= 3 && any(>(0), levels) || return nothing
    deriv = pedestal_slopes(radii, levels)
    offsets = background isa Real ? fill(Float64(background), size(frame)) : Float64.(background)
    for y in max(1, ceil(Int, cy-38)):min(height, floor(Int, cy+38)),
        x in max(1, ceil(Int, cx-38)):min(width, floor(Int, cx+38))
        r = hypot(x-cx, y-cy)
        r < 38 || continue
        offsets[x, y] += pedestal_value(r, radii, levels, deriv)
    end
    return offsets
end

function recover_centroids!(detections, workspace, image, settings, background, recovery)
    frame, _ = prepare_frame(image, settings, background)
    offsets = recovery_background(frame, background, recovery)
    centroid!(detections, workspace, image, settings; background)
    offsets === nothing && return detections
    recovered = centroid!(Detection[], workspace, image, settings; background=offsets)
    merge_recovery!(detections, recovered, recovery)
    return detections
end

function merge_recovery!(original, recovered, recovery)
    radius = recovery.radius
    original_radii = [recovery_distance(hit, recovery) for hit in original]
    recovered_radii = [recovery_distance(hit, recovery) for hit in recovered]
    keep_original = original_radii .>= radius
    keep_recovered = recovered_radii .< radius
    match_radius = 1.0
    # A cross-boundary pair is within one pixel of the circle. Include a second
    # pixel so a closer same-side counterpart can take priority.
    near_boundary(r) = abs(r - radius) <= 2 * match_radius
    original_indices = findall(near_boundary, original_radii)
    recovered_indices = findall(near_boundary, recovered_radii)
    pairs = Tuple{Float64,Int,Int}[]
    for i in original_indices, j in recovered_indices
        distance = candidate_distance2(original[i], recovered[j])
        distance <= match_radius^2 && push!(pairs, (distance, i, j))
    end
    sort!(pairs)
    matched_original = falses(length(original))
    matched_recovered = falses(length(recovered))
    for (_, i, j) in pairs
        (matched_original[i] || matched_recovered[j]) && continue
        matched_original[i] = matched_recovered[j] = true
        if keep_original[i] == keep_recovered[j]
            # The fits straddle the circle, so radial selection kept both or
            # neither. Retain the original record for this matched flash.
            keep_original[i] = true
            keep_recovered[j] = false
        end
    end
    deleteat!(original, .!keep_original)
    append!(original, recovered[keep_recovered])
    return original
end
