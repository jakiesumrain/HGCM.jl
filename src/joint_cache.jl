# A window is valid for one fixed-position amplitude solve. Only store the
# kernel index so a reused workspace never keeps the previous calibration alive.
struct JointWindow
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

function joint_window(residual, fit, peak, n)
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
    return JointWindow(px, py, left, top, cols, rows, sumk, norm2, visible < area)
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
    elseif length(window.cols) == 13
        # Constant trip count for the common padded 11-pixel template.
        @inbounds for y in window.rows, dx in 0:12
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
    if length(window.cols) == 13
        @inbounds for y in window.rows, dx in 0:12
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
