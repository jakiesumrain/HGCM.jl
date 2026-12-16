# One sparse, uncentered Gram matrix per worker. Rows use the original
# peak indices so pruning never changes the coordinate descent order.
struct GramEdge
    neighbor::Int
    product::Float64
end

struct GramSite
    qx::Int
    qy::Int
    window::JointWindow
    xs::UnitRange{Int}
    ys::UnitRange{Int}
end

mutable struct JointGram
    built::Int
    sites::Vector{GramSite}
    rows::Vector{Vector{GramEdge}}
    heads::Vector{Int}
    links::Vector{Int}
    moved::Vector{Bool}
    active::Vector{Int}
    initial::Vector{Float64}
    products::Vector{Float64}
end

JointGram() = JointGram(0, GramSite[], Vector{GramEdge}[], Int[], Int[], Bool[],
                        Int[], Float64[], Float64[])

function begin_gram_group!(workspace)
    cache = workspace.joint_windows
    if !(cache isa JointGram)
        cache = JointGram()
        workspace.joint_windows = cache
    end
    # No coefficient can cross a change of mask, component or calibration.
    cache.built = 0
    return cache
end

function gram_site(residual, fit, peak, n, i)
    w = joint_window(residual, fit, peak, n, i)
    if w.compact
        x = w.left + joint_start(w.phase_x, grid_size(fit))
        y = w.top + joint_start(w.phase_y, grid_size(fit))
        xs, ys = x:x+JOINT_SUPPORT-1, y:y+JOINT_SUPPORT-1
    else
        xs = w.left+first(w.cols):w.left+last(w.cols)
        ys = w.top+first(w.rows):w.top+last(w.rows)
    end
    return GramSite(peak.qx, peak.qy, w, xs, ys)
end

# Intersect the two supports in detector coordinates. The fixed mask is
# shared by both windows, so one unmasked box guarantees a clean intersection.
function gram_overlap(residual, fit, a, b)
    xs = max(first(a.xs), first(b.xs)):min(last(a.xs), last(b.xs))
    ys = max(first(a.ys), first(b.ys)):min(last(a.ys), last(b.ys))
    (isempty(xs) || isempty(ys)) && return 0.0
    u, v = a.window, b.window
    ka = fit.kernels[u.phase_x, u.phase_y].pixels
    kb = fit.kernels[v.phase_x, v.phase_y].pixels
    product = 0.0
    @inbounds for y in ys, x in xs
        u.masked && v.masked && !isfinite(residual[x, y]) && continue
        product += ka[x-u.left, y-u.top]*kb[x-v.left, y-v.top]
    end
    return product
end

function gram_projection(residual, fit, site)
    w = site.window
    kernel = fit.kernels[w.phase_x, w.phase_y].pixels
    if w.compact
        return compact_product(residual, kernel, w.left, w.top, first(site.xs)-w.left,
                               first(site.ys)-w.top, w.masked)
    end
    product = 0.0
    @inbounds for y in site.ys, x in site.xs
        z = residual[x, y]
        isfinite(z) || continue
        product += kernel[x-w.left, y-w.top]*z
    end
    return product
end

function build_gram!(g, residual, owners, peaks, fit, n)
    count = length(peaks)
    # A shorter list can invalidate indices in previously retained rows.
    count < g.built && (g.built = 0)
    resize!(g.sites, count)
    resize!(g.links, count)
    resize!(g.moved, count)
    resize!(g.initial, count)
    resize!(g.products, count)
    while length(g.rows) < count
        push!(g.rows, GramEdge[])
    end
    empty!(g.active)
    # A bin is as wide and tall as the largest possible support. Intersecting
    # boxes must start in the same bin or in one of its eight neighbors.
    width, height = size(fit.kernels[1].pixels)
    nx, ny = cld(size(residual, 1), width), cld(size(residual, 2), height)
    fill!(resize!(g.heads, nx*ny), 0)
    for (i, peak) in enumerate(peaks)
        g.moved[i] = true
        if owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] != i
            # A later solve can reoccupy a slot at its old coordinates.
            g.links[i] = -1
            continue
        end
        push!(g.active, i)
        if i > g.built || g.links[i] == -1 ||
           g.sites[i].qx != peak.qx || g.sites[i].qy != peak.qy
            g.sites[i] = gram_site(residual, fit, peak, n, i)
            empty!(g.rows[i])
        else
            g.moved[i] = false
        end
        site = g.sites[i]
        bin = cld(first(site.xs), width) + (cld(first(site.ys), height)-1)*nx
        g.links[i] = g.heads[bin]
        g.heads[bin] = i
        g.initial[i] = peak.amplitude
        g.products[i] = gram_projection(residual, fit, site)
    end
    # Discard stale edges before inserting new ones. Retired slots have
    # moved=true and never appear in the spatial bins.
    for i in g.active
        g.moved[i] && continue
        row = g.rows[i]
        kept = 0
        for edge in row
            g.moved[edge.neighbor] && continue
            kept += 1
            row[kept] = edge
        end
        resize!(row, kept)
    end
    for i in g.active
        g.moved[i] || continue
        a = g.sites[i]
        bx, by = cld(first(a.xs), width), cld(first(a.ys), height)
        for y in max(1, by-1):min(ny, by+1), x in max(1, bx-1):min(nx, bx+1)
            j = g.heads[x+(y-1)*nx]
            while j != 0
                if j < i || !g.moved[j]
                    value = gram_overlap(residual, fit, a, g.sites[j])
                    if !iszero(value)
                        push!(g.rows[i], GramEdge(j, value))
                        push!(g.rows[j], GramEdge(i, value))
                    end
                end
                j = g.links[j]
            end
        end
    end
    g.built = count
    return nothing
end

function gram_sweeps!(g, peaks, fit, total, n)
    tolerance = 0.001 * fit.min_amplitude
    for _ in 1:32
        largest = 0.0
        for i in g.active
            w = g.sites[i].window
            peak = peaks[i]
            a = w.norm2 <= eps(Float64) ? 0.0 :
                first(joint_amplitude(g.products[i], w.sumk, w.norm2, total, n, peak.amplitude))
            delta = a - peak.amplitude
            iszero(delta) && continue
            peaks[i] = FittedFlash(peak.qx, peak.qy, a)
            # Keep K'R uncentered. The scalar residual sum supplies the
            # background correction to every score, even for distant peaks.
            total -= delta*w.sumk
            g.products[i] -= delta*(w.norm2 + w.sumk*w.sumk/n)
            @inbounds for edge in g.rows[i]
                g.products[edge.neighbor] -= delta*edge.product
            end
            largest = max(largest, abs(delta))
        end
        largest <= tolerance && break
    end
    return total
end

function restore_gram_residual!(g, residual, peaks, fit)
    for i in g.active
        delta = peaks[i].amplitude - g.initial[i]
        iszero(delta) || update_joint_residual!(residual, fit, g.sites[i].window, delta)
    end
    return nothing
end

function fit_joint_amplitudes!(residual, owners, peaks, fit, total, n, g::JointGram)
    isempty(peaks) && return total
    build_gram!(g, residual, owners, peaks, fit, n)
    total = gram_sweeps!(g, peaks, fit, total, n)
    restore_gram_residual!(g, residual, peaks, fit)
    return total
end
