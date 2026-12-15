# A plan belongs to one component worker. Rebuild it after each pass because
# the fitted centers can move. Small passes use the ordinary serial loop.
const MIN_SPATIAL_JOBS = 32
const REFINEMENT_TILE = 4

struct RefinementPlan
    last_job::Vector{Int}
    pending::Vector{Int}
    successors::Vector{Vector{Int}}
    ready::Vector{Int}
    guard::ReentrantLock
end

RefinementPlan() = RefinementPlan(Int[], Int[], Vector{Int}[], Int[], ReentrantLock())

refinement_center(p::FittedFlash) = (p.qx, p.qy)
refinement_center(seed::Tuple) = (seed[3], seed[2])

function plan_refinement!(plan, jobs, fit, dims, warm)
    # The sum of the halving steps is below one pixel per axis. A gradient
    # start can move one more pixel. Include the old and every trial anchor,
    # the full padded kernel, and the complete owner lookup in is_separated.
    # The smallest padded kernel also covers the gradient stencil (±2).
    move = warm ? 2 : 1
    reach = ceil(Int, min(fit.min_separation, max(dims...))) + 1
    w, h = size(fit.kernels[1].pixels)
    rx, ry = max(w ÷ 2, reach) + move, max(h ÷ 2, reach) + move
    nx, ny = cld.(dims, REFINEMENT_TILE)
    fill!(resize!(plan.last_job, nx * ny), 0)
    fill!(resize!(plan.pending, length(jobs)), 0)
    empty!(plan.ready)
    while length(plan.successors) < length(jobs)
        push!(plan.successors, Int[])
    end
    for i in eachindex(jobs)
        empty!(plan.successors[i])
        qx, qy = refinement_center(jobs[i])
        x, y = anchor(qx, fit), anchor(qy, fit)
        x0, x1 = cld(max(1, x-rx), REFINEMENT_TILE), cld(min(dims[1], x+rx), REFINEMENT_TILE)
        y0, y1 = cld(max(1, y-ry), REFINEMENT_TILE), cld(min(dims[2], y+ry), REFINEMENT_TILE)
        # Chain every access to a tile in serial order. A direct edge to
        # its last user also orders this job after all earlier users.
        for ty in y0:y1, tx in x0:x1
            tile = (ty-1)*nx + tx
            prev = plan.last_job[tile]
            plan.last_job[tile] = i
            iszero(prev) && continue
            dest = plan.successors[prev]
            !isempty(dest) && last(dest) == i && continue
            push!(dest, i)
            plan.pending[i] += 1
        end
        iszero(plan.pending[i]) && push!(plan.ready, i)
    end
    return nothing
end

function run_ready!(action, plan)
    # The lock publishes residual and owner updates to dependent jobs.
    # Leave when no work is ready. The last active task can finish a chain.
    done = 0
    while true
        job = Base.@lock plan.guard begin
            if done != 0
                for i in plan.successors[done]
                    plan.pending[i] -= 1
                    iszero(plan.pending[i]) && push!(plan.ready, i)
                end
            end
            isempty(plan.ready) ? 0 : popfirst!(plan.ready)
        end
        iszero(job) && return nothing
        action(job)
        done = job
    end
end

function run_refinement!(action, plan, workers)
    @sync begin
        for _ in 2:workers
            Threads.@spawn run_ready!(action, plan)
        end
        run_ready!(action, plan)
    end
    return nothing
end

function spatial_seeds!(plan, residual, owners, peaks, fit, seeds, workers)
    plan_refinement!(plan, seeds, fit, size(residual), fit.gradient_warm_start)
    # Assign stable slots before launching tasks. No concurrent vector growth.
    offset = length(peaks)
    resize!(peaks, offset + length(seeds))
    run_refinement!(plan, workers) do i
        peak = refine_seed(residual, owners, peaks, fit, seeds[i])
        peaks[offset+i] = peak
        if peak.amplitude > 0
            owners[anchor(peak.qx, fit), anchor(peak.qy, fit)] = offset+i
            update_residual!(residual, fit, peak, -1)
        end
    end
    # Discard rejected seeds in the original order before the refit pass.
    count = offset
    for i in offset+1:length(peaks)
        p = peaks[i]
        p.amplitude > 0 || continue
        count += 1
        peaks[count] = p
        owners[anchor(p.qx, fit), anchor(p.qy, fit)] = count
    end
    resize!(peaks, count)
    return nothing
end

function refit_pass!(plan, residual, owners, peaks, fit, workers)
    if workers <= 1 || length(peaks) < MIN_SPATIAL_JOBS
        return refit_flashes!(residual, owners, peaks, fit)
    end
    plan_refinement!(plan, peaks, fit, size(residual), false)
    run_refinement!(plan, workers) do i
        refit_one!(residual, owners, peaks, fit, i)
    end
end
