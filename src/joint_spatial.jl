# Below this size the two parallel stages can cost more than a serial build.
const MIN_SPATIAL_GRAM = 128

# Fixed positions make the uncentered Gram rows independent. Give each row
# one writer, including both directions of an edge. A row contains at most
# one entry for each neighbor, so its storage order cannot affect a sweep.
function spatial_rows!(g, residual, fit, indices, width, height, nx, ny)
    @inbounds for k in indices
        i = g.active[k]
        a = g.sites[i]
        row = g.rows[i]
        if g.moved[i]
            empty!(row)
        else
            kept = 0
            for edge in row
                g.moved[edge.neighbor] && continue
                kept += 1
                row[kept] = edge
            end
            resize!(row, kept)
        end
        table = a.phase_index == 0 ? nothing : fit.kernels[a.phase_index].correlations
        bx, by = cld(first(a.xs), width), cld(first(a.ys), height)
        for y in max(1, by-1):min(ny, by+1), x in max(1, bx-1):min(nx, bx+1)
            j = g.heads[x+(y-1)*nx]
            while j != 0
                if j != i && (g.moved[i] || g.moved[j])
                    b = g.sites[j]
                    if first(a.xs) <= last(b.xs) && first(b.xs) <= last(a.xs) &&
                       first(a.ys) <= last(b.ys) && first(b.ys) <= last(a.ys)
                        value = gram_overlap(residual, fit, a, b, table)
                        iszero(value) || push!(row, GramEdge(j, value))
                    end
                end
                j = g.links[j]
            end
        end
    end
    return nothing
end

function spatial_gram!(g, residual, owners, peaks, fit, n)
    count = length(peaks)
    width, height, nx, ny = prepare_gram!(g, residual, fit, count)
    for (i, peak) in enumerate(peaks)
        g.moved[i] = true
        if owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] != i
            g.links[i] = -1
            continue
        end
        push!(g.active, i)
        g.initial[i] = peak.amplitude
    end
    jobs = min(g.workers, cld(length(g.active), 32))
    Threads.@threads :dynamic for part in 1:jobs
        for k in strip_rows(length(g.active), jobs, part)
            i = g.active[k]
            peak = peaks[i]
            if i > g.built || g.links[i] == -1 ||
               g.sites[i].qx != peak.qx || g.sites[i].qy != peak.qy
                g.sites[i] = gram_site(residual, fit, peak, n, i)
            else
                g.moved[i] = false
            end
            g.products[i] = gram_projection(residual, fit, g.sites[i])
        end
    end
    for i in g.active
        site = g.sites[i]
        bin = cld(first(site.xs), width) + (cld(first(site.ys), height)-1)*nx
        g.links[i] = g.heads[bin]
        g.heads[bin] = i
    end
    Threads.@threads :dynamic for part in 1:jobs
        spatial_rows!(g, residual, fit, strip_rows(length(g.active), jobs, part),
                      width, height, nx, ny)
    end
    g.built = count
    return nothing
end

function spatial_splits!(plan, active, residual, owners, peaks, members, fit, workers)
    # try_flash_split restricts every trial to two pixels from its input.
    # The warm plan covers this displacement, the full split patch (half
    # kernel + 2), owner reads and the old and both new residual writes.
    # The last pruning solve leaves only retained indices in g.active.
    # Do not serialize live jobs through the discarded candidates.
    plan_refinement!(plan, view(peaks, active), fit, size(residual), true)
    count = length(peaks)
    resize!(peaks, count + length(active))
    run_refinement!(plan, workers) do job
        slot = count + job
        peaks[slot] = FittedFlash(0, 0, 0.0)
        split_one!(residual, owners, peaks, members, fit, compact_split_score, active[job], slot)
    end
    # No vector growth during the parallel pass. Compact in proposal order
    # and translate temporary owner indices before the next amplitude solve.
    last = count
    for i in count+1:length(peaks)
        added = peaks[i]
        added.amplitude > 0 || continue
        last += 1
        peaks[last] = added
        owners[anchor(added.qx, fit), anchor(added.qy, fit)] = last
    end
    resize!(peaks, last)
    return nothing
end
