# Fit both hypotheses to the same pixels. The input patch has the other
# accepted flashes subtracted, but still includes the flash being tested.
function split_patch(residual, fit, (qx, qy))
    w, h = size(fit.kernels[1].pixels)
    x, y = anchor(qx, fit), anchor(qy, fit)
    xlo, xhi = max(1, x-w÷2-2), min(size(residual, 1), x+w÷2+2)
    ylo, yhi = max(1, y-h÷2-2), min(size(residual, 2), y+h÷2+2)
    pixels = view(residual, xlo:xhi, ylo:yhi)
    n = 0
    total = squares = 0.0
    for value in pixels
        isfinite(value) || continue
        n += 1
        total += value
        squares += value*value
    end
    variance = n == 0 ? 0.0 : squares - total*total/n
    return (; pixels, xlo, ylo, n, total, variance)
end

@inline function split_kernel(patch, fit, (qx, qy))
    kernel = fit.kernels[phase(qx, fit), phase(qy, fit)].pixels
    ox = anchor(qx, fit) - size(kernel, 1)÷2 - patch.xlo
    oy = anchor(qy, fit) - size(kernel, 2)÷2 - patch.ylo
    return kernel, ox, oy
end

function split_score(patch, fit, p1, p2=p1; second_fit=fit, amplitude_floor=0.0)
    k1, x1, y1 = split_kernel(patch, fit, p1)
    k2, x2, y2 = split_kernel(patch, second_fit, p2)
    pair = p1 != p2
    s1 = s2 = d1 = d2 = v1 = v2 = cross = 0.0
    @inbounds for y in axes(patch.pixels, 2), x in axes(patch.pixels, 1)
        z = patch.pixels[x, y]
        isfinite(z) || continue
        u = profile_pixel(k1, x-x1, y-y1)
        v = pair ? profile_pixel(k2, x-x2, y-y2) : 0.0
        s1 += u
        s2 += v
        d1 += u*z
        d2 += v*z
        v1 += u*u
        v2 += v*v
        cross += u*v
    end
    return solve_split(patch, pair, s1, d1, v1, s2, d2, v2, cross, amplitude_floor)
end

@inline function solve_split(patch, pair, s1, d1, v1, s2, d2, v2, cross, amplitude_floor)
    n = patch.n
    a = v1 - s1*s1/n
    if !pair
        amplitude, gain = flash_score(patch.total, d1, s1, a, n)
        return amplitude, 0.0, gain
    end
    # Center each template and the data to eliminate the shared background.
    b = v2 - s2*s2/n
    c = cross - s1*s2/n
    r1 = d1 - s1*patch.total/n
    r2 = d2 - s2*patch.total/n
    det = a*b - c*c
    det > eps(Float64)*max(1.0, a*b) || return 0.0, 0.0, 0.0
    a1, a2 = (b*r1 - c*r2)/det, (a*r2 - c*r1)/det
    if amplitude_floor > 0 && min(a1, a2) < amplitude_floor
        floor = amplitude_floor
        first = max(floor, (r1 - c*floor) / a), floor
        second = floor, max(floor, (r2 - c*floor) / b)
        constrained_gain(x, y) = 2*(x*r1 + y*r2) - (a*x*x + 2*c*x*y + b*y*y)
        first_gain, second_gain = constrained_gain(first...), constrained_gain(second...)
        return first_gain >= second_gain ? (first..., first_gain) : (second..., second_gain)
    end
    gain = a1*r1 + a2*r2
    return a1 > 0 && a2 > 0 && isfinite(gain) ? (a1, a2, gain) : (0.0, 0.0, 0.0)
end

# A split compares two templates on one fixed patch. Each template's
# moments need only its own support. Their cross term needs the intersection.
@inline function split_support(patch, fit, point)
    px, py = phase(point[1], fit), phase(point[2], fit)
    k = fit.kernels[px, py]
    _, left, top = split_kernel(patch, fit, point)
    x, y = joint_start(px, grid_size(fit)), joint_start(py, grid_size(fit))
    return (; k, left, top, x, y)
end

@inline function split_moments(patch, s, clean)
    pixels = patch.pixels
    kernel = s.k.pixels
    x0, y0 = s.left+s.x, s.top+s.y
    x1, y1 = x0+JOINT_SUPPORT-1, y0+JOINT_SUPPORT-1
    if clean && 1 <= x0 && x1 <= size(pixels, 1) && 1 <= y0 && y1 <= size(pixels, 2)
        product = compact_product(pixels, kernel, s.left, s.top, s.x, s.y, false)
        total, squares = s.k.prefix[end]
        return total, product, squares
    end
    total = product = squares = 0.0
    @inbounds for y in max(1, y0):min(size(pixels, 2), y1),
                  x in max(1, x0):min(size(pixels, 1), x1)
        z = pixels[x, y]
        isfinite(z) || continue
        v = kernel[x-s.left, y-s.top]
        total += v
        product += v*z
        squares += v*v
    end
    return total, product, squares
end

@inline function split_cross(patch, a, b, clean)
    ax, ay = a.left+a.x, a.top+a.y
    bx, by = b.left+b.x, b.top+b.y
    xhi = min(size(patch.pixels, 1), min(ax, bx)+JOINT_SUPPORT-1)
    yhi = min(size(patch.pixels, 2), min(ay, by)+JOINT_SUPPORT-1)
    cross = 0.0
    @inbounds for y in max(1, ay, by):yhi, x in max(1, ax, bx):xhi
        clean || isfinite(patch.pixels[x, y]) || continue
        cross += a.k.pixels[x-a.left, y-a.top]*b.k.pixels[x-b.left, y-b.top]
    end
    return cross
end

function compact_split_score(patch, fit, p1, p2=p1)
    fit.compact_joint || return split_score(patch, fit, p1, p2)
    # The background and acceptance threshold still use every visible
    # pixel in the original patch, including the zero-weight border.
    clean = patch.n == length(patch.pixels)
    a = split_support(patch, fit, p1)
    s1, d1, v1 = split_moments(patch, a, clean)
    if p1 == p2
        return solve_split(patch, false, s1, d1, v1, 0.0, 0.0, 0.0, 0.0, 0.0)
    end
    b = split_support(patch, fit, p2)
    s2, d2, v2 = split_moments(patch, b, clean)
    cross = split_cross(patch, a, b, clean)
    return solve_split(patch, true, s1, d1, v1, s2, d2, v2, cross, 0.0)
end

@inline split_distance2(p, q) = (p[1]-q[1])^2 + (p[2]-q[2])^2

function try_flash_split(residual, owners, peaks, members, fit, peak, score=split_score)
    n = grid_size(fit)
    p = (peak.qx, peak.qy)
    patch = split_patch(residual, fit, p)
    patch.n >= max(6, cld(length(patch.pixels), 2)) || return nothing
    needed = patch.n * fit.split_min_rms_gain^2
    # Even a perfect pair cannot improve on a single this well fit by this much.
    single = p
    _, _, single_gain = score(patch, fit, single)
    patch.variance - single_gain >= needed || return nothing

    separation2 = (n * fit.min_separation)^2
    separation2 <= (4n)^2 || return nothing
    function eligible(q)
        x, y = q
        return n <= x <= n*size(residual, 1) && n <= y <= n*size(residual, 2) &&
               split_distance2(p, q) <= (2n)^2 && is_separated(owners, peaks, fit, x, y)
    end
    function in_component(q)
        return eligible(q) && members[anchor(q[1], fit), anchor(q[2], fit)]
    end
    function separated(q1, q2)
        return split_distance2(q1, q2) >= separation2 &&
               (anchor(q1[1], fit), anchor(q1[2], fit)) !=
               (anchor(q2[1], fit), anchor(q2[2], fit))
    end

    # Optimize the one-flash reference in the same window as the pair.
    step = max(1, n÷2)
    while step > 0
        for q in trial_positions(single..., step)
            eligible(q) || continue
            _, _, gain = score(patch, fit, q)
            if gain > single_gain
                single, single_gain = q, gain
            end
        end
        step ÷= 2
    end
    patch.variance - single_gain >= needed || return nothing

    # Propose pairs along four axes even if the patch has one visible peak.
    # Try an offset midpoint for unequal amplitudes.
    best = (p, p)
    a1 = a2 = best_gain = 0.0
    half = ceil(Int, fit.min_separation * n / 2)
    for (dx, dy) in ((1, 0), (0, 1), (1, 1), (1, -1)),
        radius in (half, half + cld(n, 2)), shift in (0, -n÷2, n÷2)
        norm = hypot(dx, dy)
        u, v = (shift-radius)/norm, (shift+radius)/norm
        q1 = (single[1]+round(Int, u*dx), single[2]+round(Int, u*dy))
        q2 = (single[1]+round(Int, v*dx), single[2]+round(Int, v*dy))
        in_component(q1) && in_component(q2) && separated(q1, q2) || continue
        b1, b2, gain = score(patch, fit, q1, q2)
        if gain > best_gain
            best, a1, a2, best_gain = (q1, q2), b1, b2, gain
        end
    end
    best_gain > 0 || return nothing

    # At every trial solve the two amplitudes jointly. Move each center
    # in turn on the same subpixel grid as the original profile fitter.
    step = max(1, n÷2)
    while step > 0
        for _ in 1:2, i in 1:2
            for q in trial_positions(best[i]..., step)
                in_component(q) && separated(q, best[3-i]) || continue
                pair = i == 1 ? (q, best[2]) : (best[1], q)
                b1, b2, gain = score(patch, fit, pair...)
                if gain > best_gain
                    best, a1, a2, best_gain = pair, b1, b2, gain
                end
            end
        end
        step ÷= 2
    end

    min(a1, a2) >= fit.min_amplitude && best_gain - single_gain >= needed || return nothing
    first, second = FittedFlash(best[1]..., a1), FittedFlash(best[2]..., a2)
    return split_distance2(p, best[1]) <= split_distance2(p, best[2]) ?
           (first, second) : (second, first)
end

@inline function split_one!(residual, owners, peaks, members, fit, score::F, i, slot) where {F}
    peak = peaks[i]
    peak.amplitude > 0 || return nothing
    owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = 0
    update_residual!(residual, fit, peak, 1)
    pair = try_flash_split(residual, owners, peaks, members, fit, peak, score)
    if pair !== nothing
        peak, added = pair
        peaks[i] = peak
        if slot === nothing
            push!(peaks, added)
        else
            peaks[slot] = added
        end
        owners[anchor(added.qx, fit), anchor(added.qy, fit)] = slot === nothing ? length(peaks) : slot
        update_residual!(residual, fit, added, -1)
    end
    owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = i
    update_residual!(residual, fit, peak, -1)
    return nothing
end

function split_flashes!(residual, owners, peaks, members, fit, score::F=split_score) where {F}
    # Make one proposal per original detection. Newly added flashes are
    # neighbors for subsequent proposals but are not recursively split.
    for i in eachindex(peaks)
        split_one!(residual, owners, peaks, members, fit, score, i, nothing)
    end
    return nothing
end
