struct PixelRun
    left::Int
    right::Int
    label::Int
end

struct Component
    first_pixel::Int
    area::Int
    weight::Float64
    mx::Float64
    my::Float64
    peak::Float64
end

struct StripWorkspace
    previous::Vector{PixelRun}
    current::Vector{PixelRun}
    top::Vector{PixelRun}
    bottom::Vector{PixelRun}
    parents::Vector{Int}
    components::Vector{Component}
end

StripWorkspace() = StripWorkspace(PixelRun[], PixelRun[], PixelRun[], PixelRun[], Int[], Component[])

struct LabelWorkspace
    tile_limit::Int
    strips::Vector{StripWorkspace}
    offsets::Vector{Int}
    parents::Vector{Int}
    components::Vector{Component}
end

LabelWorkspace(tiles) = LabelWorkspace(tiles, [StripWorkspace()], [0], Int[], Component[])

@inline function root_label!(parents, label)
    @inbounds while parents[label] != label
        parents[label] = parents[parents[label]]
        label = parents[label]
    end
    return label
end

@inline function combine_components(first::Component, second::Component)
    return Component(min(first.first_pixel, second.first_pixel), first.area + second.area,
                     first.weight + second.weight, first.mx + second.mx, first.my + second.my,
                     max(first.peak, second.peak))
end

@inline function join_labels!(parents, components, first, second)
    first == second && return first
    # The earliest label keeps the raster order of the original component seeds.
    left, right = minmax(first, second)
    @inbounds parents[right] = left
    @inbounds components[left] = combine_components(components[left], components[right])
    return left
end

function label_strip!(strip, image, rows, cut, background; seams=false)
    previous, current = strip.previous, strip.current
    parents, components = strip.parents, strip.components
    empty!(previous)
    empty!(current)
    empty!(parents)
    empty!(components)
    empty!(strip.top)
    empty!(strip.bottom)
    width = size(image, 1)
    @inbounds for y in rows
        empty!(current)
        cursor = x = 1
        while x <= width
            while x <= width && !(image[x, y] > cut)
                x += 1
            end
            x > width && break
            left = x
            weight = mx = peak = 0.0
            while x <= width && image[x, y] > cut
                value = Float64(image[x, y]) - background
                weight += value
                mx += value * (x - 1)
                peak = max(peak, value)
                x += 1
            end
            right = x - 1
            # A run can touch a run in the preceding row by an edge or a corner.
            while cursor <= length(previous) && previous[cursor].right < left - 1
                cursor += 1
            end
            label = 0
            neighbor = cursor
            while neighbor <= length(previous) && previous[neighbor].left <= right + 1
                linked = root_label!(parents, previous[neighbor].label)
                label = iszero(label) ? linked : join_labels!(parents, components, label, linked)
                neighbor += 1
            end
            run = Component(left + (y - 1) * width, right - left + 1, weight, mx,
                            weight * (y - 1), peak)
            if iszero(label)
                label = length(parents) + 1
                push!(parents, label)
                push!(components, run)
            else
                components[label] = combine_components(components[label], run)
            end
            push!(current, PixelRun(left, right, label))
        end
        if seams && y == first(rows)
            append!(strip.top, current)
        end
        previous, current = current, previous
    end
    seams && append!(strip.bottom, previous)
    return nothing
end

function join_seam!(parents, components, upper, upper_offset, lower, lower_offset)
    cursor = 1
    @inbounds for run in lower
        while cursor <= length(upper) && upper[cursor].right < run.left - 1
            cursor += 1
        end
        neighbor = cursor
        while neighbor <= length(upper) && upper[neighbor].left <= run.right + 1
            above = root_label!(parents, upper_offset + upper[neighbor].label)
            below = root_label!(parents, lower_offset + run.label)
            join_labels!(parents, components, above, below)
            neighbor += 1
        end
    end
    return nothing
end

strip_rows(height, strips, i) = (fld((i - 1) * height, strips) + 1):fld(i * height, strips)

function label_components!(workspace::LabelWorkspace, image, cut, background)
    height = size(image, 2)
    # Only share an in-memory strided matrix across tile tasks.
    strips = image isa StridedMatrix ? min(height, workspace.tile_limit) : 1
    if strips <= 1
        strip = first(workspace.strips)
        label_strip!(strip, image, axes(image, 2), cut, background)
        return strip.parents, strip.components
    end

    while length(workspace.strips) < strips
        push!(workspace.strips, StripWorkspace())
        push!(workspace.offsets, 0)
    end
    @sync begin
        for i in 2:strips
            let strip = workspace.strips[i], rows = strip_rows(height, strips, i)
                Threads.@spawn label_strip!(strip, image, rows, cut, background; seams=true)
            end
        end
        label_strip!(first(workspace.strips), image, strip_rows(height, strips, 1), cut, background; seams=true)
    end

    parents, components = workspace.parents, workspace.components
    empty!(parents)
    empty!(components)
    for i in 1:strips
        strip = workspace.strips[i]
        offset = length(parents)
        workspace.offsets[i] = offset
        for parent in strip.parents
            push!(parents, offset + parent)
        end
        append!(components, strip.components)
    end
    for i in 2:strips
        join_seam!(parents, components, workspace.strips[i - 1].bottom, workspace.offsets[i - 1],
                   workspace.strips[i].top, workspace.offsets[i])
    end
    return parents, components
end
