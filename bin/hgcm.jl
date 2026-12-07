using HGCM

const USAGE = """
Usage: julia --project=. bin/hgcm.jl INPUT OUTPUT --threshold ADU --overlap-area PX [options]
  INPUT                 Andor .h5 file or directory of .h5 files
  OUTPUT                New HDF5 file for counts and zero-based positions
  --min-area PX         Minimum connected area (default 3)
  --merge-radius PX     Merge nearby gradient candidates (default 1.5)
  --background MODE     sigma-clip (default) or none
  --labeling MODE       runs (default), tiled, or stock
  --tiles N             Maximum strips for tiled labeling (default Julia thread count)
  --batch-size N        Maximum frames per HDF5 read (default 32)
  --warmup              Time a separate warm-up before recording frame timings
"""

function main(args)
    if isempty(args) || args == ["--help"]
        print(USAGE)
        return
    end
    length(args) >= 2 || throw(ArgumentError(USAGE))
    input, output = args[1:2]
    options = Dict{String,String}()
    allowed = ("--threshold", "--overlap-area", "--min-area", "--merge-radius", "--background",
               "--batch-size", "--labeling", "--tiles")
    warmup = false
    i = 3
    while i <= length(args)
        option = args[i]
        if option == "--warmup"
            warmup = true
            i += 1
            continue
        end
        option in allowed || throw(ArgumentError("unknown option $option"))
        haskey(options, option) && throw(ArgumentError("repeated option $option"))
        i < length(args) || throw(ArgumentError("missing value for $option"))
        options[option] = args[i + 1]
        i += 2
    end
    all(haskey(options, key) for key in ("--threshold", "--overlap-area")) ||
        throw(ArgumentError("--threshold and --overlap-area are required"))
    settings = Settings(threshold=parse(Float64, options["--threshold"]),
                        min_area=parse(Int, get(options, "--min-area", "3")),
                        overlap_area=parse(Int, options["--overlap-area"]),
                        merge_radius=parse(Float64, get(options, "--merge-radius", "1.5")))
    background = Symbol(replace(get(options, "--background", "sigma-clip"), '-' => '_'))
    batch_size = parse(Int, get(options, "--batch-size", "32"))
    labeling = Symbol(get(options, "--labeling", "runs"))
    tiles = haskey(options, "--tiles") ? parse(Int, options["--tiles"]) : Threads.nthreads()
    result = run_andor(input, output, settings; background, batch_size, warmup, labeling, tiles)
    println("Frames: ", result.frames, "  Detections: ", result.events)
    for key in (:warmup_s, :read_s, :background_s, :detect_s, :write_s)
        println(key, " = ", round(getproperty(result, key); digits=4))
    end
end

try
    main(ARGS)
catch e
    if e isa ArgumentError
        showerror(stderr, e)
        println(stderr)
        exit(2)
    end
    rethrow()
end
