# Store candidate indices in per-cell linked lists. Indices stay in insertion
# order in the candidate vector even when a merged center moves to a new cell.
mutable struct CandidateGrid
    heads::Dict{Tuple{Int,Int},Int}
    touched_cells::Vector{Tuple{Int,Int}}
    next::Vector{Int}
    cell_width::Int
    peak_touched_cells::Int
end

CandidateGrid() = CandidateGrid(Dict{Tuple{Int,Int},Int}(), Tuple{Int,Int}[], Int[], 0, 0)

const CANDIDATE_GRID_LIMIT = Float64(typemax(Int) ÷ 4)

function reset_candidate_grid!(grid::CandidateGrid, radius, detector_extent)
    touched = length(grid.touched_cells)
    # Retain the fast bulk clear for dense components. After a dense component,
    # sparse resets should scale with the cells touched, even in a large table.
    if touched >= cld(grid.peak_touched_cells, 4)
        empty!(grid.heads)
        grid.peak_touched_cells = max(grid.peak_touched_cells, touched)
    else
        for cell in grid.touched_cells
            delete!(grid.heads, cell)
        end
    end
    empty!(grid.touched_cells)
    empty!(grid.next)
    grid.cell_width = 0 < radius < min(detector_extent, CANDIDATE_GRID_LIMIT) ? ceil(Int, radius) : 0
    return nothing
end

@inline function candidate_cell(hit, cell_width)
    limit = CANDIDATE_GRID_LIMIT
    -limit <= hit.x <= limit && -limit <= hit.y <= limit || return nothing
    return (fld(floor(Int, hit.x), cell_width), fld(floor(Int, hit.y), cell_width))
end

@inline candidate_distance2(first, second) = (first.x - second.x)^2 + (first.y - second.y)^2

@inline function combined_candidate(first, candidate)
    weight = candidate.weight / (first.weight + candidate.weight)
    return Detection(first.x + weight * (candidate.x - first.x),
                     first.y + weight * (candidate.y - first.y),
                     first.weight + candidate.weight, :gradient, first.area)
end

function merge_candidate!(candidates, candidate, radius)
    closest = 0
    min_distance = radius^2
    if min_distance > 0
        for (i, first) in enumerate(candidates)
            distance = candidate_distance2(candidate, first)
            if distance < min_distance
                min_distance = distance
                closest = i
            end
        end
    end
    if iszero(closest)
        push!(candidates, candidate)
    else
        candidates[closest] = combined_candidate(candidates[closest], candidate)
    end
    return nothing
end

function insert_candidate!(grid, cell, index)
    head = get(grid.heads, cell, 0)
    iszero(head) && push!(grid.touched_cells, cell)
    grid.next[index] = head
    grid.heads[cell] = index
    return nothing
end

function remove_candidate!(grid, cell, index)
    head = grid.heads[cell]
    following = grid.next[index]
    if head == index
        iszero(following) ? delete!(grid.heads, cell) : (grid.heads[cell] = following)
    else
        previous = head
        while grid.next[previous] != index
            previous = grid.next[previous]
        end
        grid.next[previous] = following
    end
    return nothing
end

function merge_candidate!(candidates, grid::CandidateGrid, candidate, radius)
    cell_width = grid.cell_width
    iszero(cell_width) && return merge_candidate!(candidates, candidate, radius)
    cell = candidate_cell(candidate, cell_width)
    if isnothing(cell)
        # Preserve the linear search for the rest of this component if a
        # coordinate cannot be represented by the grid.
        grid.cell_width = 0
        return merge_candidate!(candidates, candidate, radius)
    end

    closest = 0
    min_distance = radius^2
    cx, cy = cell
    # The cell width is at least the radius, so only adjacent cells can merge.
    for y in (cy-1):(cy+1), x in (cx-1):(cx+1)
        index = get(grid.heads, (x, y), 0)
        while !iszero(index)
            distance = candidate_distance2(candidate, candidates[index])
            # Match the strict radius and first-inserted tie rule of the scan.
            if distance < min_distance || (distance == min_distance && 0 < index < closest)
                min_distance = distance
                closest = index
            end
            index = grid.next[index]
        end
    end

    if iszero(closest)
        push!(candidates, candidate)
        push!(grid.next, 0)
        insert_candidate!(grid, cell, length(candidates))
    else
        first = candidates[closest]
        merged = combined_candidate(first, candidate)
        candidates[closest] = merged
        old_cell = candidate_cell(first, cell_width)
        new_cell = candidate_cell(merged, cell_width)
        if isnothing(new_cell)
            grid.cell_width = 0
        elseif old_cell != new_cell
            remove_candidate!(grid, old_cell, closest)
            insert_candidate!(grid, new_cell, closest)
        end
    end
    return nothing
end
