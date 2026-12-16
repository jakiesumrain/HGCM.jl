# For small solves, packing the coefficients costs more than it saves.
const ACTIVE_MIN_SITES = 32

# Only the fixed-position solve needs these coefficients. Keep the short
# scan in owner order, including when pruning leaves gaps in the peak list.
struct ActiveCoordinate
    index::Int
    sumk::Float64
    norm2::Float64
    mean::Float64
    invnorm2::Float64
    diagonal::Float64
end

function active_sweeps!(g, peaks, fit, total, n)
    coordinates = g.coordinates
    if coordinates === nothing
        coordinates = ActiveCoordinate[]
        g.coordinates = coordinates
    end
    resize!(coordinates, length(g.active))
    for (j, i) in enumerate(g.active)
        w = g.sites[i].window
        inverse = w.norm2 > eps(Float64) ? inv(w.norm2) : 0.0
        coordinates[j] = ActiveCoordinate(i, w.sumk, w.norm2, w.sumk/n, inverse,
                                          w.norm2 + w.sumk*w.sumk/n)
    end
    tolerance = 0.001 * fit.min_amplitude
    # A conservative fraction of the stopping tolerance. Larger fractions
    # can perturb a subsequent grid search even for very small steps.
    cutoff = tolerance / 4096
    products, rows = g.products, g.rows
    for sweep in 1:32
        largest = 0.0
        threshold = sweep == 1 || sweep % 4 == 0 ? 0.0 : cutoff
        @inbounds for c in coordinates
            i = c.index
            peak = peaks[i]
            gradient = products[i] - c.mean*total
            # The projected coordinate step includes all earlier changes to
            # the shared background. Reconsider every inactive site each pass.
            # Screen only after a change has forced another sweep. The
            # first, every fourth and any converging sweep are complete.
            step = gradient*c.invnorm2
            limit = ifelse(largest > tolerance, threshold, 0.0)
            if iszero(peak.amplitude)
                step <= limit && continue
            elseif abs(step) <= limit && peak.amplitude + step > 0.0 && c.invnorm2 > 0.0
                continue
            end
            candidate = max(0.0, peak.amplitude + step)
            a = c.invnorm2 > 0.0 && isfinite(candidate*candidate*c.norm2) ? candidate : 0.0
            delta = a - peak.amplitude
            iszero(delta) && continue
            peaks[i] = FittedFlash(peak.qx, peak.qy, a)
            total -= delta*c.sumk
            products[i] -= delta*c.diagonal
            for edge in rows[i]
                products[edge.neighbor] -= delta*edge.product
            end
            largest = max(largest, abs(delta))
        end
        largest <= tolerance && break
    end
    return total
end
