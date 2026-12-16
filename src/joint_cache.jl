# The common 11-pixel profile has one padding column on each side.
const JOINT_FAST_WIDTH = 13

# A window is valid for one fixed-position amplitude solve. Only store the
# kernel index so a reused workspace never keeps the previous calibration alive.
struct JointWindow
    index::Int
    phase_x::Int
    phase_y::Int
    left::Int
    top::Int
    cols::UnitRange{Int}
    rows::UnitRange{Int}
    sumk::Float64
    norm2::Float64
    masked::Bool  # At least one invalid pixel in the box used for products.
    compact::Bool
end

function joint_window(residual, fit, peak, n, index)
    px, py = phase(peak.qx, fit), phase(peak.qy, fit)
    kernel = fit.kernels[px, py].pixels
    left = anchor(peak.qx, fit) - size(kernel, 1) ÷ 2 - 1
    top = anchor(peak.qy, fit) - size(kernel, 2) ÷ 2 - 1
    cols, rows = visible_kernel(residual, kernel, left, top)
    # Count finite pixels with an integer reduction. For a complete
    # unmasked window, the kernel prefix already holds the ordered sums.
    if length(cols) == JOINT_FAST_WIDTH && length(rows) == JOINT_FAST_WIDTH &&
       size(kernel) == (JOINT_FAST_WIDTH, JOINT_FAST_WIDTH)
        visible = 0
        @inbounds for y in 1:JOINT_FAST_WIDTH
            @simd for x in 1:JOINT_FAST_WIDTH
                visible += isfinite(residual[left+x, top+y])
            end
        end
        if visible == length(kernel)
            sumk, squares = fit.kernels[px, py].prefix[end]
            norm2 = squares - sumk*sumk/n
            return JointWindow(index, px, py, left, top, cols, rows, sumk, norm2,
                               false, fit.compact_joint)
        elseif fit.compact_joint
            # Visibility includes the padded border. Only a mask inside
            # the shifted support needs handling on subsequent sweeps.
            x0 = joint_start(px, grid_size(fit))
            y0 = joint_start(py, grid_size(fit))
            sumk = squares = 0.0
            masked = false
            @inbounds for dy in 0:(JOINT_SUPPORT-1), dx in 0:(JOINT_SUPPORT-1)
                x, y = x0+dx, y0+dy
                valid = isfinite(residual[left+x, top+y])
                masked |= !valid
                k = ifelse(valid, kernel[x, y], 0.0)
                sumk += k
                squares += k*k
            end
            norm2 = visible < cld(length(kernel), 2) ? 0.0 : squares - sumk*sumk/n
            return JointWindow(index, px, py, left, top, cols, rows, sumk, norm2, masked, true)
        end
    end
    sumk = squares = 0.0
    visible = 0
    @inbounds for y in rows, x in cols
        isfinite(residual[left+x, top+y]) || continue
        k = kernel[x, y]
        sumk += k
        squares += k*k
        visible += 1
    end
    area = length(cols)*length(rows)
    norm2 = visible < max(3, cld(area, 2)) ? 0.0 : squares - sumk*sumk/n
    return JointWindow(index, px, py, left, top, cols, rows, sumk, norm2, visible < area, false)
end

@inline function cached_joint_score(residual, fit, window, total, n, current)
    window.norm2 <= eps(Float64) && return 0.0, 0.0, window.sumk
    kernel = fit.kernels[window.phase_x, window.phase_y].pixels
    product = 0.0
    # Accumulate in the reference order, including at cropped detector edges.
    if window.compact
        x0 = joint_start(window.phase_x, grid_size(fit))
        y0 = joint_start(window.phase_y, grid_size(fit))
        product = compact_product(residual, kernel, window.left, window.top, x0, y0, window.masked)
    elseif window.masked
        @inbounds for y in window.rows, x in window.cols
            value = residual[window.left+x, window.top+y]
            isfinite(value) || continue
            product += kernel[x, y]*value
        end
    elseif length(window.cols) == JOINT_FAST_WIDTH
        # Constant trip count for the common padded 11-pixel template.
        @inbounds for y in window.rows, dx in 0:(JOINT_FAST_WIDTH-1)
            x = first(window.cols) + dx
            product += kernel[x, y]*residual[window.left+x, window.top+y]
        end
    else
        @inbounds for y in window.rows, x in window.cols
            product += kernel[x, y]*residual[window.left+x, window.top+y]
        end
    end
    return joint_amplitude(product, window.sumk, window.norm2, total, n, current)
end

# Linear offsets just before the first x sample of a compact column.
@inline function joint_offsets(residual, window, x, y)
    return (window.top+y-1)*size(residual, 1) + window.left+x-1, (y-1)*JOINT_FAST_WIDTH + x-1
end

@inline joint_load8(data, offset) = ntuple(i -> VecElement(@inbounds data[offset+i]), Val(8))

@inline function update_joint_residual!(residual, fit, window, delta)
    kernel = fit.kernels[window.phase_x, window.phase_y].pixels
    # Only independent writes are vectorized. Masked pixels stay NaN.
    if window.compact
        # The calibration verified exact zeros outside this shifted box.
        # Use the same pixels for the residual write as for the dot product.
        x0 = joint_start(window.phase_x, grid_size(fit))
        y0 = joint_start(window.phase_y, grid_size(fit))
        scale = ntuple(_ -> VecElement(-delta), Val(8))
        @inbounds for dy in 0:(JOINT_SUPPORT-1)
            r, k = joint_offsets(residual, window, x0, y0+dy)
            change = trial_products(scale, joint_load8(kernel, k))
            updated = add_trials(joint_load8(residual, r), change)
            for i in 1:8
                residual[r+i] = updated[i].value
            end
            for i in 9:JOINT_SUPPORT
                residual[r+i] += (-delta)*kernel[k+i]
            end
        end
        return nothing
    end
    if length(window.cols) == JOINT_FAST_WIDTH
        @inbounds for y in window.rows, dx in 0:(JOINT_FAST_WIDTH-1)
            x = first(window.cols) + dx
            residual[window.left+x, window.top+y] += (-delta)*kernel[x, y]
        end
        return nothing
    end
    @inbounds for y in window.rows
        @simd for x in window.cols
            residual[window.left+x, window.top+y] += (-delta)*kernel[x, y]
        end
    end
    return nothing
end

# Disjoint windows can read the same residual before either amplitude is
# updated. Use the same shape so both dot products keep their pixel order.
@inline function joint_pair_allowed(a, b)
    if a.compact && b.compact
        # The phase can move one box one pixel closer to the other.
        # With strictly more than one box width between anchors, even
        # the closest pair of boxes cannot share a pixel.
        return a.norm2 > eps(Float64) && b.norm2 > eps(Float64) &&
               (abs(a.left-b.left) > JOINT_SUPPORT || abs(a.top-b.top) > JOINT_SUPPORT)
    end
    return length(a.cols) == JOINT_FAST_WIDTH && a.norm2 > eps(Float64) && b.norm2 > eps(Float64) &&
           a.cols == b.cols && a.rows == b.rows &&
           (abs(a.left - b.left) >= length(a.cols) || abs(a.top - b.top) >= length(a.rows))
end

# For the common 11×11 profile, a zero outer ring leaves nine samples
# per axis. Bilinear interpolation can extend them by one sample. Negative
# phases extend left or up, and the other phases extend right or down.
const JOINT_SUPPORT = 10
@inline joint_start(phase, n) = phase <= n ÷ 2 ? 2 : 3

# Check the actual shifted kernels once per calibration. Even one nonzero
# weight outside the proposed box disables this shortcut for the entire fit.
function compact_joint_kernels(kernels)
    size(first(kernels).pixels) == (JOINT_FAST_WIDTH, JOINT_FAST_WIDTH) || return false
    n = size(kernels, 1)
    for py in axes(kernels, 2), px in axes(kernels, 1)
        kernel = kernels[px, py].pixels
        x0, y0 = joint_start(px, n), joint_start(py, n)
        for y in axes(kernel, 2), x in axes(kernel, 1)
            0 <= x-x0 < JOINT_SUPPORT && 0 <= y-y0 < JOINT_SUPPORT && continue
            iszero(kernel[x, y]) || return false
        end
    end
    return true
end

@inline function compact_product(residual, kernel, left, top, x0, y0, masked)
    product = 0.0
    if masked
        @inbounds for dy in 0:(JOINT_SUPPORT-1), dx in 0:(JOINT_SUPPORT-1)
            x, y = x0+dx, y0+dy
            z = residual[left+x, top+y]
            product += kernel[x, y]*ifelse(isfinite(z), z, 0.0)
        end
    else
        @inbounds for dy in 0:(JOINT_SUPPORT-1), dx in 0:(JOINT_SUPPORT-1)
            x, y = x0+dx, y0+dy
            product += kernel[x, y]*residual[left+x, top+y]
        end
    end
    return product
end

@inline function joint_products(residual, fit, a, b)
    if a.compact && b.compact
        n = grid_size(fit)
        ax, ay = joint_start(a.phase_x, n), joint_start(a.phase_y, n)
        bx, by = joint_start(b.phase_x, n), joint_start(b.phase_y, n)
        return paired_products(residual, fit, a, b, ax, ay, bx, by, JOINT_SUPPORT, Val(JOINT_SUPPORT))
    end
    x, y = first(a.cols), first(a.rows)
    return paired_products(residual, fit, a, b, x, y, x, y, length(a.rows), Val(JOINT_FAST_WIDTH))
end

# Only the multiplications are independent. Add each product to the
# running total in pixel order, including the two remaining samples.
@inline function joint_column_product(residual, kernel, window, x, y, total)
    r, k = joint_offsets(residual, window, x, y)
    values = joint_load8(residual, r)
    if window.masked
        values = map(z -> VecElement(ifelse(isfinite(z.value), z.value, 0.0)), values)
    end
    products = trial_products(joint_load8(kernel, k), values)
    @inbounds for i in 1:8
        total += products[i].value
    end
    @inbounds for i in 9:JOINT_SUPPORT
        z = residual[r+i]
        total += kernel[k+i]*ifelse(!window.masked || isfinite(z), z, 0.0)
    end
    return total
end

@inline function paired_products(residual, fit, a, b, ax, ay, bx, by, height, ::Val{N}) where {N}
    ka = fit.kernels[a.phase_x, a.phase_y].pixels
    kb = fit.kernels[b.phase_x, b.phase_y].pixels
    p = q = 0.0
    if N == JOINT_SUPPORT
        for dy in 0:(JOINT_SUPPORT-1)
            p = joint_column_product(residual, ka, a, ax, ay+dy, p)
            q = joint_column_product(residual, kb, b, bx, by+dy, q)
        end
        return p, q
    end
    # Mask each lane separately before multiplication so NaNs cannot spread.
    if a.masked || b.masked
        @inbounds for dy in 0:(height-1), dx in 0:(N-1)
            za = residual[a.left+ax+dx, a.top+ay+dy]
            zb = residual[b.left+bx+dx, b.top+by+dy]
            p += ka[ax+dx, ay+dy]*ifelse(isfinite(za), za, 0.0)
            q += kb[bx+dx, by+dy]*ifelse(isfinite(zb), zb, 0.0)
        end
        return p, q
    end
    @inbounds for dy in 0:(height-1), dx in 0:(N-1)
        p += ka[ax+dx, ay+dy]*residual[a.left+ax+dx, a.top+ay+dy]
        q += kb[bx+dx, by+dy]*residual[b.left+bx+dx, b.top+by+dy]
    end
    return p, q
end

@inline function apply_joint_amplitude!(residual, fit, peaks, w, amplitude, total, largest)
    peak = peaks[w.index]
    delta = amplitude - peak.amplitude
    if !iszero(delta)
        update_joint_residual!(residual, fit, w, delta)
        peaks[w.index] = FittedFlash(peak.qx, peak.qy, amplitude)
        total -= delta*w.sumk
        largest = max(largest, abs(delta))
    end
    return total, largest
end

function fit_joint_amplitudes!(residual, owners, peaks, fit, total, n, cache::Vector{JointWindow})
    isempty(peaks) && return total
    # Pruning leaves holes in peaks. Compact only the windows, preserving
    # peak indices and order. Ownership stays fixed during these sweeps.
    resize!(cache, length(peaks))
    active = 0
    for (i, peak) in enumerate(peaks)
        owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] == i || continue
        active += 1
        cache[active] = joint_window(residual, fit, peak, n, i)
    end
    tolerance = 0.001 * fit.min_amplitude
    for _ in 1:32
        largest = 0.0
        i = 1
        while i <= active
            w = cache[i]
            current = peaks[w.index].amplitude
            if i < active && joint_pair_allowed(w, cache[i+1])
                v = cache[i+1]
                p, q = joint_products(residual, fit, w, v)
                a, _, _ = joint_amplitude(p, w.sumk, w.norm2, total, n, current)
                total, largest = apply_joint_amplitude!(residual, fit, peaks, w, a, total, largest)
                # The second score needs the updated shared background.
                b, _, _ = joint_amplitude(q, v.sumk, v.norm2, total, n, peaks[v.index].amplitude)
                total, largest = apply_joint_amplitude!(residual, fit, peaks, v, b, total, largest)
                i += 2
            else
                a, _, _ = cached_joint_score(residual, fit, w, total, n, current)
                total, largest = apply_joint_amplitude!(residual, fit, peaks, w, a, total, largest)
                i += 1
            end
        end
        largest <= tolerance && break
    end
    return total
end

# Align the eight trial kernels in detector coordinates. With four phases
# and steps 2 and 1, the shifted 10-pixel boxes start at column/row 2 or
# 3 relative to the current 13-pixel window. Their union spans 2:12.
const JOINT_TRIAL_WIDTH = JOINT_SUPPORT + 1
const JOINT_TRIAL_OFFSET = JOINT_FAST_WIDTH^2

function append_joint_trial_weights!(plans)
    for plan in plans
        weights = resize!(plan.weights, JOINT_TRIAL_OFFSET + JOINT_TRIAL_WIDTH^2)
        for y in 1:JOINT_TRIAL_WIDTH, x in 1:JOINT_TRIAL_WIDTH
            weights[JOINT_TRIAL_OFFSET+x+(y-1)*JOINT_TRIAL_WIDTH] = ntuple(Val(8)) do lane
                col = x+1-plan.offset_x[lane]
                row = y+1-plan.offset_y[lane]
                weights[col+(row-1)*JOINT_FAST_WIDTH][lane]
            end
        end
    end
    return nothing
end

# Every possible trial window lies inside this halo. If at most 84 pixels
# are missing, every 13×13 trial has at least 85 visible pixels.
function joint_trial_region(residual, fit, peak)
    x, y = anchor(peak.qx, fit), anchor(peak.qy, fit)
    r = JOINT_FAST_WIDTH÷2 + 1
    if x <= r || y <= r || x+r > size(residual, 1) || y+r > size(residual, 2)
        return false, false
    end
    missing = 0
    @inbounds for j in y-r:y+r
        @simd for i in x-r:x+r
            missing += !isfinite(residual[i, j])
        end
    end
    return missing <= JOINT_FAST_WIDTH^2 ÷ 2, iszero(missing)
end

# Broadcast a single residual pixel across all eight trials. Zero padding
# preserves the reference accumulation order for each shifted kernel.
function joint_trial_sums(residual, fit, qx, qy, step)
    weights = fit.trial_plans[phase(qx, fit), phase(qy, fit), step].weights
    left = anchor(qx, fit) - JOINT_TRIAL_WIDTH÷2 - 1
    top = anchor(qy, fit) - JOINT_TRIAL_WIDTH÷2 - 1
    product = sums = squares = ntuple(_ -> VecElement(0.0), Val(8))
    @inbounds for y in 1:JOINT_TRIAL_WIDTH, x in 1:JOINT_TRIAL_WIDTH
        z = residual[left+x, top+y]
        isfinite(z) || continue
        k = weights[JOINT_TRIAL_OFFSET+x+(y-1)*JOINT_TRIAL_WIDTH]
        sums = add_trials(sums, k)
        squares = add_trials(squares, trial_products(k, k))
        product = add_trials(product, trial_products(k, ntuple(_ -> VecElement(z), Val(8))))
    end
    return product, sums, squares
end

# The sum of all refinement steps is at most one pixel on each axis.
# Check the union of the possible trial windows once, including the halo.
@inline function clean_joint_trials(residual, fit, peak)
    w, h = size(fit.kernels[1].pixels)
    x, y = anchor(peak.qx, fit), anchor(peak.qy, fit)
    rx, ry = w÷2 + 1, h÷2 + 1
    if x <= rx || y <= ry || x+rx > size(residual, 1) || y+ry > size(residual, 2)
        return false
    end
    @inbounds for j in y-ry:y+ry, i in x-rx:x+rx
        isfinite(residual[i, j]) || return false
    end
    return true
end

@inline function score_joint_trial(clean, residual, fit, qx, qy, total, n, current=0.0)
    clean || return joint_score(residual, fit, qx, qy, total, n, current)
    px, py = phase(qx, fit), phase(qy, fit)
    k = fit.kernels[px, py]
    kernel = k.pixels
    w, h = size(kernel)
    left, top = anchor(qx, fit) - w÷2 - 1, anchor(qy, fit) - h÷2 - 1
    product = 0.0
    if fit.compact_joint
        x0, y0 = joint_start(px, grid_size(fit)), joint_start(py, grid_size(fit))
        product = compact_product(residual, kernel, left, top, x0, y0, false)
    else
        @inbounds for y in 1:h, x in 1:w
            product += kernel[x, y]*residual[left+x, top+y]
        end
    end
    # The prefix uses the same pixel order as joint_score. Center with the
    # group's visible count, which may differ from the size of this kernel.
    sumk, squares = k.prefix[end]
    norm2 = squares - sumk*sumk/n
    norm2 <= eps(Float64) && return 0.0, 0.0, sumk
    return joint_amplitude(product, sumk, norm2, total, n, current)
end
