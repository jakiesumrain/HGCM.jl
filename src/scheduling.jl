# Only overlap groups need expensive fits. Keep a stable slot for each such
# group so the order of task completion never changes an emitter's input.
struct ProfileSchedule
    jobs::Vector{Int}
    slot::Vector{Int}
    results::Vector{Vector{Detection}}
    assignments::Vector{Vector{Int}}
    loads::Vector{Int}
    cursor::Threads.Atomic{Int}
end

ProfileSchedule(n) = ProfileSchedule(Int[], Int[], Vector{Detection}[],
                                     [Int[] for _ in 1:n], zeros(Int, n), Threads.Atomic{Int}(1))

function plan_profiles!(plan, parents, components, threshold, balanced)
    jobs = empty!(plan.jobs)
    resize!(plan.slot, length(parents))
    for i in eachindex(parents)
        parents[i] == i && components[i].area >= threshold || continue
        push!(jobs, i)
        plan.slot[i] = length(jobs)
    end
    while length(plan.results) < length(jobs)
        push!(plan.results, Detection[])
    end
    sort!(jobs; by=i -> (-components[i].area, i))
    if balanced
        fill!(plan.loads, 0)
        foreach(empty!, plan.assignments)
        for i in jobs
            worker = argmin(plan.loads)
            push!(plan.assignments[worker], i)
            plan.loads[worker] += components[i].area
        end
    else
        plan.cursor[] = 1
    end
end

function fit_jobs!(plan, worker, scratch, image, fit, cut, background, components,
                   balanced, helpers, spatial, joint_settings)
    assigned = plan.assignments[worker]
    next = 1
    while true
        if balanced
            next > length(assigned) && break
            i = assigned[next]
        else
            job = Threads.atomic_add!(plan.cursor, 1)
            job > length(plan.jobs) && break
            i = plan.jobs[job]
        end
        next == 1 && reset_visited!(scratch, size(image))
        next += 1
        trace_component!(scratch, image, components[i].first_pixel, cut, background)
        hits = empty!(plan.results[plan.slot[i]])
        if joint_settings !== nothing
            gradient_candidates!(scratch, image, background, joint_settings.merge_radius;
                                 saturation=fit.saturation)
        end
        joint = joint_settings === nothing ? nothing : scratch
        fit_component!(hits, scratch.flash_fit_workspace, image, scratch.queue, fit,
                       background; cut, seed_workers=helpers, spatial, joint)
    end
end

function scheduled_profiles!(emitters, workspace, image, settings, cut, background,
                             parents, components, workers, joint_settings=nothing)
    plan = workspace.schedule
    balanced = workspace.scheduling === :balanced
    plan_profiles!(plan, parents, components, settings.overlap_area, balanced)
    spatial = workspace.scheduling === :spatial
    helpers = spatial || workspace.scheduling === :cooperative ?
        min(length(emitters), Threads.nthreads()) : 1
    if !isempty(plan.jobs)
        Threads.@threads :dynamic for w in 1:min(workers, length(plan.jobs))
            fit_jobs!(plan, w, workspace.workers[w], image, settings.flash_fit::FlashFit,
                      cut, background, components, balanced, helpers, spatial, joint_settings)
        end
    end

    # Replay the same label partitions as :static, including moment-only groups.
    Threads.@threads :dynamic for w in 1:workers
        emit = emitters[w]
        for i in strip_rows(length(parents), workers, w)
            parents[i] == i || continue
            c = components[i]
            c.area >= settings.min_area || continue
            if c.area >= settings.overlap_area
                for hit in plan.results[plan.slot[i]]
                    emit(hit)
                end
            else
                emit(Detection(c.mx / c.weight, c.my / c.weight, c.peak, :moment, c.area))
            end
        end
    end
    return nothing
end
