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

@inline split_distance2(p, q) = (p[1]-q[1])^2 + (p[2]-q[2])^2

function try_flash_split(residual, owners, peaks, members, fit, peak)
    n = grid_size(fit)
    p = (peak.qx, peak.qy)
    patch = split_patch(residual, fit, p)
    patch.n >= max(6, cld(length(patch.pixels), 2)) || return nothing
    needed = patch.n * fit.split_min_rms_gain^2
    # Even a perfect pair cannot improve on a single this well fit by this much.
    single = p
    _, _, single_gain = split_score(patch, fit, single)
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
            _, _, gain = split_score(patch, fit, q)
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
        b1, b2, gain = split_score(patch, fit, q1, q2)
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
                b1, b2, gain = split_score(patch, fit, pair...)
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

function split_flashes!(residual, owners, peaks, members, fit)
    # Make one proposal per original detection. Newly added flashes are
    # neighbors for subsequent proposals but are not recursively split.
    for i in eachindex(peaks)
        peak = peaks[i]
        peak.amplitude > 0 || continue
        owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = 0
        update_residual!(residual, fit, peak, 1)
        pair = try_flash_split(residual, owners, peaks, members, fit, peak)
        if pair !== nothing
            peak, added = pair
            peaks[i] = peak
            push!(peaks, added)
            owners[anchor(added.qx, fit), anchor(added.qy, fit)] = length(peaks)
            update_residual!(residual, fit, added, -1)
        end
        owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = i
        update_residual!(residual, fit, peak, -1)
    end
    return nothing
end
