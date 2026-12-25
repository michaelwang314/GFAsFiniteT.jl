"""
    println(args...)
    println(io::IO, args...)

Print arguments followed by a newline and immediately flush the
output stream. Defaults to `stdout` if no stream is specified.

Useful for monitoring the progress of simulations running on
computing clusters without waiting for buffered output.
"""
@inline println(args...) = println(stdout, args...)
@inline function println(io::IO, args...)
    Base.println(io, args...)
    flush(io)
end

"""
    @use_threads multithreaded for ... end

Execute a `for` loop using `Threads.@threads` if `multithreaded`
is `true`, or serially otherwise.

The flag is evaluated once before entering the loop. The caller
is responsible for ensuring thread safety.
"""
macro use_threads(multithreaded, expr)
    if !(expr isa Expr && expr.head == :for)
        throw(ArgumentError("@use_threads requires a for loop"))
    end

    return esc(quote
        if $multithreaded
            Base.Threads.@threads $expr
        else
            $expr
        end
    end)
end

"""
    wrap(x::Float64, L::Float64)

Wrap a coordinate `x` into the periodic interval `[0, L)`,
where `L` is the positive box length.
"""
@inline function wrap(x::T, L::T) where T <: Real
    return zero(T) <= x < L ? x : mod(x, L)
end

"""
    wrap!(position, box)

Wrap each component of `position` into its corresponding periodic
interval `[0, box[i])`, modifying `position` in place.

See also: [`wrap`](@ref).
"""
@inline function wrap!(position::MVector{dim, Float64}, box::SVector{dim, Float64}) where dim
    position .= wrap.(position, box)
end

"""
    wrap_displacement(x, L)

Return the minimum-image displacement corresponding to the signed
displacement `x` in a periodic domain of length `L`.

Assumes that at most one box-length correction is required
(i.e., abs(x) ≤ 3L/2).
"""
@inline function wrap_displacement(x::Float64, L::Float64)
    return abs(x) > L / 2 ? x - copysign(L, x) : x
end

"""
    format_duration(time::Real)

Format a nonnegative duration in seconds as an HH:MM:SS string.
Fractional seconds are discarded, and hours may exceed 24.
"""
@inline function hr_min_sec(time::Real)
    total_seconds = trunc(Int64, time)
    hours, remainder = divrem(total_seconds, 3600)
    minutes, seconds = divrem(remainder, 60)

    return string(lpad(hours, 2, '0'), ":",
                  lpad(minutes, 2, '0'), ":",
                  lpad(seconds, 2, '0'))
end

function save_data(filename::AbstractString; overwrite::Bool = false, kwargs...)
    if isfile(filename) && !overwrite
        @warn "File '$filename' already exists. To overwrite it, set overwrite = true."
        return
    end

    JLD2.jldsave(filename; kwargs...)
end

function load_data(filename::AbstractString)
    return JLD2.load(filename)
end