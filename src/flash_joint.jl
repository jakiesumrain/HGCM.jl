# The residual omits the fitted background. Its mean is the optimal shared
# background for the current amplitudes, so each score can eliminate it.
function joint_residual_stats(residual)
    total = 0.0
    n = 0
    for value in residual
        isfinite(value) || continue
        total += value
        n += 1
    end
    return total, n
end

function joint_score(residual, fit, qx, qy, total, n, current=0.0)
    kernel = fit.kernels[phase(qx, fit), phase(qy, fit)].pixels
    left = anchor(qx, fit) - size(kernel, 1)÷2 - 1
    top = anchor(qy, fit) - size(kernel, 2)÷2 - 1
    cols, rows = visible_kernel(residual, kernel, left, top)
    sumk = squares = product = 0.0
    visible = 0
    @inbounds for y in rows, x in cols
        value = residual[left+x, top+y]
        isfinite(value) || continue
        k = kernel[x, y]
        sumk += k
        squares += k*k
        product += k*value
        visible += 1
    end
    norm2 = squares - sumk*sumk/n
    if visible < max(3, cld(length(cols)*length(rows), 2)) || norm2 <= eps(Float64)
        return 0.0, 0.0, sumk
    end
    return joint_amplitude(product, sumk, norm2, total, n, current)
end

@inline function joint_amplitude(product, sumk, norm2, total, n, current)
    # Adding the current flash back increases the centered dot product by
    # current*norm2. This lets amplitude sweeps update the residual only once.
    a = max(0.0, current + (product - sumk*total/n)/norm2)
    gain = a*a*norm2
    return isfinite(gain) ? (a, gain, sumk) : (0.0, 0.0, sumk)
end

@inline function joint_center_allowed(owners, members, peaks, fit, qx, qy)
    n = grid_size(fit)
    return n <= qx <= n*size(owners, 1) && n <= qy <= n*size(owners, 2) &&
           members[anchor(qx, fit), anchor(qy, fit)] &&
           is_separated(owners, peaks, fit, qx, qy)
end

function seed_joint_flashes!(owners, peaks, members, fit, scratch,
                             queue, points, origin, gradient_seeds, clipped)
    seeds = empty!(scratch.seeds)
    n = grid_size(fit)
    if clipped
        seed_clipped_regions!(seeds, scratch.plateau, owners, queue, points, origin, n)
        fill!(owners, 0)
    end
    for hit in gradient_seeds
        qx = round(Int, n*(hit.x-origin[1]))
        qy = round(Int, n*(hit.y-origin[2]))
        push!(seeds, (-hit.weight, qy, qx))
    end
    sort!(seeds)
    for (_, qy, qx) in seeds
        joint_center_allowed(owners, members, peaks, fit, qx, qy) || continue
        push!(peaks, FittedFlash(qx, qy, 0.0))
        owners[anchor(qx, fit), anchor(qy, fit)] = length(peaks)
    end
    return nothing
end

function fit_joint_amplitudes!(residual, owners, peaks, fit, total, n, cache::Nothing)
    isempty(peaks) && return total
    # Coordinate descent for nonnegative least squares on one fixed set of
    # pixels. Revisit neighbors because their templates can share pixels.
    tolerance = 0.001 * fit.min_amplitude
    for _ in 1:32
        largest_change = 0.0
        for (i, peak) in enumerate(peaks)
            x, y = anchor(peak.qx, fit), anchor(peak.qy, fit)
            owners[x, y] == i || continue
            a, _, sumk = joint_score(residual, fit, peak.qx, peak.qy, total, n, peak.amplitude)
            delta = a - peak.amplitude
            if !iszero(delta)
                update_residual!(residual, fit, FittedFlash(peak.qx, peak.qy, delta), -1)
                peaks[i] = FittedFlash(peak.qx, peak.qy, a)
                total -= delta*sumk
                largest_change = max(largest_change, abs(delta))
            end
        end
        largest_change <= tolerance && break
    end
    return total
end

function refine_joint_positions!(residual, owners, peaks, members, fit, total, n, cache)
    changed = false
    aligned = cache !== nothing && fit.compact_joint && grid_size(fit) == 4
    for (i, peak) in enumerate(peaks)
        qx, qy = peak.qx, peak.qy
        if !aligned
            batch = false
            clean = cache !== nothing && clean_joint_trials(residual, fit, peak)
        else
            batch, clean = joint_trial_region(residual, fit, peak)
        end
        a, gain, sumk = score_joint_trial(clean, residual, fit, qx, qy, total, n, peak.amplitude)
        update_residual!(residual, fit, peak, 1)
        total += peak.amplitude*sumk
        owners[anchor(qx, fit), anchor(qy, fit)] = 0
        step = max(1, grid_size(fit)÷2)
        while step > 0
            positions = trial_positions(qx, qy, step)
            if batch
                # Score all eight positions against the same residual, then
                # apply the original eligibility checks and tie order.
                products, sums, squares = joint_trial_sums(residual, fit, qx, qy, step)
                for lane in eachindex(positions)
                    trial_sum = sums[lane].value
                    norm2 = squares[lane].value - trial_sum*trial_sum/n
                    norm2 > eps(Float64) || continue
                    trial_a, trial_gain, _ = joint_amplitude(products[lane].value, trial_sum,
                                                             norm2, total, n, 0.0)
                    trial_gain > gain || continue
                    x, y = positions[lane]
                    joint_center_allowed(owners, members, peaks, fit, x, y) || continue
                    qx, qy, a, gain, sumk = x, y, trial_a, trial_gain, trial_sum
                end
            else
                for (x, y) in positions
                    if clean
                        members[anchor(x, fit), anchor(y, fit)] || continue
                    else
                        joint_center_allowed(owners, members, peaks, fit, x, y) || continue
                    end
                    trial_a, trial_gain, trial_sum = score_joint_trial(clean, residual, fit, x, y, total, n)
                    if trial_gain > gain && (!clean || is_separated(owners, peaks, fit, x, y))
                        qx, qy, a, gain, sumk = x, y, trial_a, trial_gain, trial_sum
                    end
                end
            end
            step ÷= 2
        end
        changed |= qx != peak.qx || qy != peak.qy
        peaks[i] = FittedFlash(qx, qy, a)
        owners[anchor(qx, fit), anchor(qy, fit)] = i
        update_residual!(residual, fit, peaks[i], -1)
        total -= a*sumk
    end
    return total, changed
end

function prune_joint_flashes!(residual, owners, peaks, fit, total, n, cache)
    while true
        pruned = false
        for (i, peak) in enumerate(peaks)
            x, y = anchor(peak.qx, fit), anchor(peak.qy, fit)
            owners[x, y] == i || continue
            if peak.amplitude > 0
                update_residual!(residual, fit, peak, 1)
                # A broad background can inflate a joint amplitude. Require
                # peak signal above a local constant with neighbors removed.
                local_amplitude, _ = fit_flash_at(residual, fit, peak.qx, peak.qy)
                if min(peak.amplitude, local_amplitude) >= fit.min_amplitude
                    update_residual!(residual, fit, peak, -1)
                    continue
                end
                _, _, sumk = joint_score(residual, fit, peak.qx, peak.qy, total, n)
                total += peak.amplitude*sumk
            end
            peaks[i] = FittedFlash(peak.qx, peak.qy, 0.0)
            owners[x, y] = 0
            pruned = true
        end
        pruned || return nothing
        total = fit_joint_amplitudes!(residual, owners, peaks, fit, total, n, cache)
    end
end

function fit_gradient_flashes!(residual, owners, peaks, members, fit, scratch,
                              queue, points, origin, gradient_seeds, clipped, cache)
    seed_joint_flashes!(owners, peaks, members, fit, scratch,
                       queue, points, origin, gradient_seeds, clipped)
    isempty(peaks) && return nothing
    total, n = joint_residual_stats(residual)
    # With fewer than three finite pixels no candidate has a usable profile.
    if n < 3
        empty!(peaks)
        return nothing
    end
    total = fit_joint_amplitudes!(residual, owners, peaks, fit, total, n, cache)
    for _ in 1:fit.passes
        total, changed = refine_joint_positions!(residual, owners, peaks, members, fit, total, n, cache)
        total = fit_joint_amplitudes!(residual, owners, peaks, fit, total, n, cache)
        changed || break
    end
    prune_joint_flashes!(residual, owners, peaks, fit, total, n, cache)
    return nothing
end
