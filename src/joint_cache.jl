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
    masked::Bool
end

function joint_window(residual, fit, peak, n, index)
    px, py = phase(peak.qx, fit), phase(peak.qy, fit)
    kernel = fit.kernels[px, py].pixels
    left = anchor(peak.qx, fit) - size(kernel, 1) ÷ 2 - 1
    top = anchor(peak.qy, fit) - size(kernel, 2) ÷ 2 - 1
    cols, rows = visible_kernel(residual, kernel, left, top)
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
    return JointWindow(index, px, py, left, top, cols, rows, sumk, norm2, visible < area)
end

@inline function cached_joint_score(residual, fit, window, total, n, current)
    window.norm2 <= eps(Float64) && return 0.0, 0.0, window.sumk
    kernel = fit.kernels[window.phase_x, window.phase_y].pixels
    product = 0.0
    # Accumulate in the reference order, including at cropped detector edges.
    if window.masked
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

@inline function update_joint_residual!(residual, fit, window, delta)
    kernel = fit.kernels[window.phase_x, window.phase_y].pixels
    # Only independent writes are vectorized. Masked pixels stay NaN.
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
    return length(a.cols) == JOINT_FAST_WIDTH && a.norm2 > eps(Float64) && b.norm2 > eps(Float64) &&
           a.cols == b.cols && a.rows == b.rows &&
           (abs(a.left - b.left) >= length(a.cols) || abs(a.top - b.top) >= length(a.rows))
end

@inline function joint_products(residual, fit, a, b)
    ka = fit.kernels[a.phase_x, a.phase_y].pixels
    kb = fit.kernels[b.phase_x, b.phase_y].pixels
    p = q = 0.0
    # Mask each lane separately before multiplication so NaNs cannot spread.
    if a.masked || b.masked
        @inbounds for y in a.rows, dx in 0:(JOINT_FAST_WIDTH-1)
            x = first(a.cols) + dx
            za = residual[a.left+x, a.top+y]
            zb = residual[b.left+x, b.top+y]
            p += ka[x, y]*ifelse(isfinite(za), za, 0.0)
            q += kb[x, y]*ifelse(isfinite(zb), zb, 0.0)
        end
        return p, q
    end
    @inbounds for y in a.rows, dx in 0:(JOINT_FAST_WIDTH-1)
        x = first(a.cols) + dx
        p += ka[x, y]*residual[a.left+x, a.top+y]
        q += kb[x, y]*residual[b.left+x, b.top+y]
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
