"""
    AdaptiveFlashFit(profile; min_amplitude, scales=0.85:0.05:1.25,
                     split_gain=4.0, bright_amplitude=200.0, radius=6,
                     min_separation=1.5, passes=3, saturation=Inf, subpixels=4,
                     gradient_warm_start=false)

Prepare the experimental fitter for `Settings(; overlap_method=:adaptive_profile, flash_fit)`.
The width bank contains the positive finite scales supplied by the caller and
the nominal scale 1. Both spatial axes are rescaled together. Each residual
flash is fit on the subpixel grid using the width bank before subtraction.

A fitted flash at or above `bright_amplitude` uses a one-versus-two test for
nearby candidates. The fit searches within `radius` pixels and uses the same
visible pixels and a common constant background for each hypothesis. The
square root of the squared-error reduction per visible pixel must reach
`split_gain` ADU to accept a pair. Set `split_gain=Inf`
to use only adaptive widths. Measure isolated and overlapping flashes to
calibrate these settings.
"""
struct AdaptiveFlashFit{F<:FlashFit}
    nominal::F
    variants::Vector{F}
    split_gain::Float64
    bright_amplitude::Float64
    radius::Int
end

adaptive_padding(profile, scale) =
    ceil(Int, max(0.0, scale - 1.0) * ((maximum(size(profile)) - 1) ÷ 2))

function rescale_flash(profile, scale)
    cx, cy = (size(profile) .+ 1) .÷ 2
    pad = adaptive_padding(profile, scale)
    return [begin
        px, py = cx + (x - cx) / scale, cy + (y - cy) / scale
        if 0 < px < size(profile, 1) + 1 && 0 < py < size(profile, 2) + 1
            ix, iy = floor(Int, px), floor(Int, py)
            u, v = px - ix, py - iy
            (1-v) * ((1-u)*profile_pixel(profile, ix, iy) + u*profile_pixel(profile, ix+1, iy)) +
              v * ((1-u)*profile_pixel(profile, ix, iy+1) + u*profile_pixel(profile, ix+1, iy+1))
        else
            0.0
        end
    end for x in (1-pad):(size(profile, 1)+pad), y in (1-pad):(size(profile, 2)+pad)]
end

function AdaptiveFlashFit(profile::AbstractMatrix{<:Real}; min_amplitude,
                          scales=0.85:0.05:1.25, split_gain=4.0, bright_amplitude=200.0,
                          radius::Integer=6, min_separation=1.5, passes::Integer=3,
                          saturation=Inf, subpixels::Integer=4, gradient_warm_start::Bool=false)
    validated_profile_peak(profile)
    candidates = unique(Float64[1.0; collect(scales)])
    all(s -> isfinite(s) && s > 0, candidates) ||
        throw(ArgumentError("width scales must be finite and positive"))
    split_gain > 0 || throw(ArgumentError("split gain must be positive"))
    isfinite(bright_amplitude) && bright_amplitude > 0 ||
        throw(ArgumentError("bright amplitude must be finite and positive"))
    radius >= 2 || throw(ArgumentError("pair search radius must be at least two pixels"))
    # Use equal support for all scales so the fitted background and gains are comparable.
    support = size(profile) .+ 2 * adaptive_padding(profile, maximum(candidates))
    function padded_profile(scale)
        values = rescale_flash(profile, scale)
        padded = zeros(support)
        x, y = (support .- size(values)) .÷ 2
        padded[x .+ axes(values, 1), y .+ axes(values, 2)] .= values
        return padded
    end
    variants = [FlashFit(padded_profile(scale); min_amplitude, min_separation, passes, saturation,
                         subpixels, gradient_warm_start) for scale in candidates]
    return AdaptiveFlashFit(first(variants), variants, Float64(split_gain), Float64(bright_amplitude), Int(radius))
end

function adaptive_refine(residual, owners, peaks, config, qx, qy, warm)
    fit = config.nominal
    n = grid_size(fit)
    best = FittedFlash(qx, qy, 0.0)
    width_index, best_gain = firstindex(config.variants), 0.0
    # Refine the center under the best seed width, then re-evaluate widths
    # around that center. Skip positional trials that conflict with a neighbor.
    start = warm ? ((qx, qy), gradient_trial_position(residual, qx, qy, n)) : ((qx, qy),)
    for (x, y) in start
        n <= x <= n*size(residual, 1) && n <= y <= n*size(residual, 2) || continue
        is_separated(owners, peaks, fit, x, y) || continue
        for (i, variant) in enumerate(config.variants)
            amplitude, gain = fit_flash_at(residual, variant, x, y)
            if gain > best_gain
                best, width_index, best_gain = FittedFlash(x, y, amplitude), i, gain
            end
        end
    end
    best_gain > 0 || return best, width_index
    for step in (max(1, n ÷ 2), 1)
        center = (best.qx, best.qy)
        for (x, y) in trial_positions(center..., step)
            n <= x <= n*size(residual, 1) && n <= y <= n*size(residual, 2) || continue
            is_separated(owners, peaks, fit, x, y) || continue
            amplitude, gain = fit_flash_at(residual, config.variants[width_index], x, y)
            if gain > best_gain
                best, best_gain = FittedFlash(x, y, amplitude), gain
            end
        end
        for (i, variant) in enumerate(config.variants)
            amplitude, gain = fit_flash_at(residual, variant, best.qx, best.qy)
            if gain > best_gain
                best, width_index, best_gain = FittedFlash(best.qx, best.qy, amplitude), i, gain
            end
        end
    end
    return best, width_index
end

function close_to_bright(owners, peaks, config, qx, qy)
    fit, radius = config.nominal, config.radius
    x, y = anchor(qx, fit), anchor(qy, fit)
    radius_squared = (radius * grid_size(fit))^2
    for j in max(1, y-radius):min(size(owners, 2), y+radius),
        i in max(1, x-radius):min(size(owners, 1), x+radius)
        id = owners[i, j]
        id > 0 || continue
        other = peaks[id]
        other.amplitude >= config.bright_amplitude || continue
        split_distance2((qx, qy), (other.qx, other.qy)) <= radius_squared && return true
    end
    return false
end

function add_adaptive_seeds!(residual, owners, peaks, config, width_ids, scratch,
                             queue, points, origin, clipped)
    fit = config.nominal
    n = grid_size(fit)
    for pass in 1:fit.passes
        seeds = empty!(scratch.seeds)
        if pass == 1 && clipped
            seed_clipped_regions!(seeds, scratch.plateau, owners, queue, points, origin, n)
            fill!(owners, 0)
        end
        for index in queue
            x, y = Tuple(points[index] - origin)
            flash_seed(residual, x, y) || continue
            _, gain = fit_flash_at(residual, fit, n*x, n*y)
            gain > 0 && push!(seeds, (-gain, n*y, n*x))
        end
        isempty(seeds) && break
        sort!(seeds)
        for (rank, qy, qx) in seeds
            isfinite(rank) && !flash_seed(residual, qx ÷ n, qy ÷ n) && continue
            isfinite(config.split_gain) && close_to_bright(owners, peaks, config, qx, qy) && continue
            peak, width = adaptive_refine(residual, owners, peaks, config, qx, qy,
                                          fit.gradient_warm_start && isfinite(rank))
            peak.amplitude >= fit.min_amplitude || continue
            isfinite(config.split_gain) && close_to_bright(owners, peaks, config, peak.qx, peak.qy) && continue
            push!(peaks, peak)
            push!(width_ids, width)
            owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = length(peaks)
            update_residual!(residual, config.variants[width], peak, -1)
        end
        refit_adaptive!(residual, owners, peaks, config, width_ids)
    end
    return nothing
end

function refit_adaptive!(residual, owners, peaks, config, width_ids)
    fit = config.nominal
    for i in eachindex(peaks)
        peak = peaks[i]
        peak.amplitude > 0 || continue
        owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = 0
        update_residual!(residual, config.variants[width_ids[i]], peak, 1)
        trial, width = adaptive_refine(residual, owners, peaks, config, peak.qx, peak.qy, false)
        if trial.amplitude >= fit.min_amplitude
            peaks[i] = trial
            width_ids[i] = width
            owners[anchor(trial.qx, fit), anchor(trial.qy, fit)] = i
            update_residual!(residual, config.variants[width], trial, -1)
        else
            peaks[i] = FittedFlash(peak.qx, peak.qy, 0.0)
        end
    end
    return nothing
end

function matching_pair_seeds(residual, owners, peaks, members, config, center)
    fit = config.nominal
    n, radius = grid_size(fit), config.radius
    cx, cy = anchor(center[1], fit), anchor(center[2], fit)
    candidates = Tuple{Float64,Int,Int}[]
    for y in max(1, cy-radius):min(size(residual, 2), cy+radius),
        x in max(1, cx-radius):min(size(residual, 1), cx+radius)
        q = (n*x, n*y)
        members[x, y] && is_separated(owners, peaks, fit, q...) || continue
        (n*fit.min_separation)^2 <= split_distance2(q, center) <= (n*radius)^2 || continue
        amplitude, gain = fit_flash_at(residual, fit, q...)
        amplitude >= fit.min_amplitude / 4 && push!(candidates, (-gain, q...))
    end
    sort!(candidates)
    selected = Tuple{Int,Int}[]
    for (_, qx, qy) in candidates
        q = (qx, qy)
        all(p -> split_distance2(p, q) >= (1.5n)^2, selected) || continue
        push!(selected, q)
        length(selected) == 4 && break
    end
    return selected
end

function adaptive_pair(residual, owners, peaks, members, config, peak, width)
    fit = config.nominal
    n = grid_size(fit)
    nominal_width = firstindex(config.variants)
    p = (peak.qx, peak.qy)
    patch = split_patch(residual, fit, p)
    patch.n >= max(6, cld(length(patch.pixels), 2)) || return nothing
    needed = patch.n * config.split_gain^2

    # Optimize the flexible single on exactly the patch used in the comparison.
    single, single_width = p, width
    amplitude, _, single_gain = split_score(patch, config.variants[width], p)
    function allowed(q)
        x, y = q
        return n <= x <= n*size(residual, 1) && n <= y <= n*size(residual, 2) &&
               is_separated(owners, peaks, fit, x, y)
    end
    for step in (max(1, n ÷ 2), 1)
        for q in (single, trial_positions(single..., step)...)
            allowed(q) && split_distance2(p, q) <= n^2 || continue
            for (i, variant) in enumerate(config.variants)
                a, _, gain = split_score(patch, variant, q)
                if gain > single_gain
                    single, single_width, amplitude, single_gain = q, i, a, gain
                end
            end
        end
    end
    patch.variance - single_gain >= needed || return nothing

    fitted_single = FittedFlash(single..., amplitude)
    update_residual!(residual, config.variants[single_width], fitted_single, -1)
    seeds = matching_pair_seeds(residual, owners, peaks, members, config, single)
    update_residual!(residual, config.variants[single_width], fitted_single, 1)
    # A wider single can flatten the residual where the dim flash belongs.
    # Also make coarse pair proposals even when no residual peak survives.
    for distance in (max(fit.min_separation, config.radius / 2), config.radius * 0.8),
        (dx, dy) in ((1, 0), (1, 1), (0, 1), (-1, 1), (-1, 0), (-1, -1), (0, -1), (1, -1))
        scale = distance * n / hypot(dx, dy)
        q = (single[1] + round(Int, dx * scale), single[2] + round(Int, dy * scale))
        allowed(q) && members[anchor(q[1], fit), anchor(q[2], fit)] || continue
        push!(seeds, q)
    end
    isempty(seeds) && return nothing

    best = (single, first(seeds))
    widths = (single_width, nominal_width)
    a1 = a2 = best_gain = 0.0
    gap_min = (n * fit.min_separation)^2
    gap_max = (n * (config.radius + 0.5))^2
    function score(pair, trial_widths)
        gap_min <= split_distance2(pair...) <= gap_max || return 0.0, 0.0, 0.0
        (anchor(pair[1][1], fit), anchor(pair[1][2], fit)) ==
            (anchor(pair[2][1], fit), anchor(pair[2][2], fit)) && return 0.0, 0.0, 0.0
        v1, v2 = config.variants[trial_widths[1]], config.variants[trial_widths[2]]
        return split_score(patch, v1, pair...; second_fit=v2, amplitude_floor=fit.min_amplitude)
    end
    # Try a narrower bright profile for the initial two-flash model.
    for seed in seeds, w in unique((single_width, nominal_width))
        pair = (single, seed)
        trial_widths = (w, nominal_width)
        b1, b2, gain = score(pair, trial_widths)
        if gain > best_gain
            best, widths, a1, a2, best_gain = pair, trial_widths, b1, b2, gain
        end
    end
    for step in (max(1, n ÷ 2), 1), i in (2, 1)
        for q in trial_positions(best[i]..., step)
            allowed(q) && members[anchor(q[1], fit), anchor(q[2], fit)] || continue
            pair = Base.setindex(best, q, i)
            b1, b2, gain = score(pair, widths)
            if gain > best_gain
                best, a1, a2, best_gain = pair, b1, b2, gain
            end
        end
        for w in eachindex(config.variants)
            trial_widths = Base.setindex(widths, w, i)
            b1, b2, gain = score(best, trial_widths)
            if gain > best_gain
                widths, a1, a2, best_gain = trial_widths, b1, b2, gain
            end
        end
    end
    min(a1, a2) >= fit.min_amplitude && best_gain >= single_gain + needed || return nothing
    return (FittedFlash(best[1]..., a1), FittedFlash(best[2]..., a2)), widths
end

function fit_adaptive_flashes!(residual, owners, peaks, members, config, scratch,
                               queue, points, origin, clipped)
    fit = config.nominal
    widths = empty!(scratch.widths)
    add_adaptive_seeds!(residual, owners, peaks, config, widths, scratch,
                        queue, points, origin, clipped)
    isfinite(config.split_gain) || return nothing

    for i in eachindex(peaks)
        peak = peaks[i]
        peak.amplitude >= config.bright_amplitude || continue
        owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = 0
        update_residual!(residual, config.variants[widths[i]], peak, 1)
        result = adaptive_pair(residual, owners, peaks, members, config, peak, widths[i])
        if result !== nothing
            (peak, neighbor), (widths[i], neighbor_width) = result
            peaks[i] = peak
            push!(peaks, neighbor)
            push!(widths, neighbor_width)
            owners[anchor(neighbor.qx, fit), anchor(neighbor.qy, fit)] = length(peaks)
            update_residual!(residual, config.variants[neighbor_width], neighbor, -1)
        end
        owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = i
        update_residual!(residual, config.variants[widths[i]], peak, -1)
    end
    return nothing
end
