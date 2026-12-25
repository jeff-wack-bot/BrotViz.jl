# Pictures of the certified constructions of Mandelbrot.jl (the `directory` work): hyperbolic
# components drawn through their multiplier map, the Koebe disks that the ball-arithmetic
# certificates prove to lie inside a component, the chain of such disks from a parameter to
# the center of its component, the Krawczyk boxes around Misiurewicz points and points of
# given multiplier, parameter rays traced with the precision they need, orbit portraits, and
# the centers converging to the point of an infinite address.
#
# Everything is drawn in Float64. The certificates themselves are BigFloat/Arb; their radii
# are often far below Float64 resolution at the scale of the component, which is what
# `certificatezoom` is for: it draws the same certificate at a ladder of scales, in
# coordinates relative to the certified point, down to the scale of the error bound.

using Mandelbrot: KoebeCertificate, Certificates, chain_to_center, polish_cycle,
                  find_attracting_cycle, interior_point, nucleus, koebe_certify,
                  certify_multiplier_point, Location, Identification, ParameterRay,
                  AngledInternalAddress, OrbitPortrait, characteristicarc
using .KoebeCertificate: KoebeResult

# ============================================================================
# Hyperbolic components through the multiplier map
# ============================================================================

"""
    HyperbolicImage

A Float64 picture of a patch of the parameter plane. For each pixel: `escape[i, j]`, the escape
time (0 if the orbit did not escape), `period[i, j]`, the period of the attracting cycle found
(0 if none), and `rho[i, j]`, its multiplier (`NaN` if none). `x`, `y` are the pixel
coordinates (`c = x[i] + y[j] im`).
"""
struct HyperbolicImage
    x::Vector{Float64}
    y::Vector{Float64}
    escape::Matrix{Int}
    period::Matrix{Int}
    rho::Matrix{ComplexF64}
end

# Newton's method for a cycle of exact period p of f_c from z: its multiplier if it is
# attracting, else `nothing` (also when Newton converges to a cycle of a period d | p, d < p)
function _attractingcycle(z::ComplexF64, c::ComplexF64, p::Int)
    w = z
    for _ in 1:40
        F = w; dF = one(c)
        for _ in 1:p
            dF *= 2F
            F = F * F + c
        end
        δ = (F - w) / (dF - 1)
        isfinite(δ) || return nothing
        w -= δ
        abs(δ) < 1e-13 * max(1.0, abs(w)) && break
    end
    u = w
    for d in 1:(p - 1)
        u = u * u + c
        p % d == 0 && abs(u - w) < 1e-9 * max(1.0, abs(w)) && return nothing
    end
    ρ = one(c); u = w
    for _ in 1:p
        ρ *= 2u
        u = u * u + c
    end
    return abs(ρ) < 1 ? ρ : nothing
end

# escape time, or the period and multiplier of the attracting cycle the critical orbit has
# converged to (period 0: undecided)
function _hyperbolicpixel(c::ComplexF64, maxiter::Int, pmax::Int)
    z = zero(c)
    for n in 1:maxiter
        z = z * z + c
        abs2(z) > 1e8 && return (n, 0, complex(NaN, NaN))
    end
    # the smallest p with f^p(z) ≈ z is a candidate; near the boundary, where convergence is
    # slow, a multiple of the true period can pass this test first (near multiplier -1 the orbit
    # alternates around the fixed point), so the cycle is confirmed for each divisor of p
    tol = 1e-9 * max(1.0, abs(z))
    w = z
    for p in 1:pmax
        w = w * w + c
        if abs(w - z) < tol
            for d in 1:p
                p % d == 0 || continue
                ρ = _attractingcycle(z, c, d)
                ρ === nothing || return (0, d, ρ)
            end
            break
        end
    end
    # not converged yet: Newton's method from the current orbit point for small periods
    for p in 1:min(pmax, 16)
        ρ = _attractingcycle(z, c, p)
        ρ === nothing || return (0, p, ρ)
    end
    return (0, 0, complex(NaN, NaN))
end

"""
    hyperbolicimage(center, halfwidth; resolution=(600, 600), maxiter=2000, pmax=64)

Compute a [`HyperbolicImage`](@ref) of the square of half-side `halfwidth` around `center`.
"""
function hyperbolicimage(center::Number, halfwidth::Real; resolution = (600, 600),
                         maxiter::Int = 2000, pmax::Int = 64)
    c0 = ComplexF64(center); h = Float64(halfwidth)
    nx, ny = resolution
    x = collect(LinRange(real(c0) - h, real(c0) + h, nx))
    y = collect(LinRange(imag(c0) - h * ny / nx, imag(c0) + h * ny / nx, ny))
    esc = zeros(Int, nx, ny); per = zeros(Int, nx, ny); rho = fill(complex(NaN, NaN), nx, ny)
    Threads.@threads for j in 1:ny
        for i in 1:nx
            esc[i, j], per[i, j], rho[i, j] = _hyperbolicpixel(complex(x[i], y[j]), maxiter, pmax)
        end
    end
    return HyperbolicImage(x, y, esc, per, rho)
end

const PERIOD_COLORS = [colorant"#4e79a7", colorant"#f28e2b", colorant"#59a14f", colorant"#e15759",
                       colorant"#b07aa1", colorant"#76b7b2", colorant"#edc948", colorant"#9c755f",
                       colorant"#ff9da7", colorant"#86bcb6"]

# colour of an interior pixel: hue from the period, lightness from the internal radius |ρ|,
# so that each component shows its multiplier map as concentric shading around its center
function _interiorcolor(p::Int, ρ::ComplexF64)
    base = PERIOD_COLORS[mod1(p, length(PERIOD_COLORS))]
    t = clamp(abs(ρ), 0, 1)
    return RGBf(weighted_color_mean(0.35 + 0.65t, base, colorant"white"))
end

function _exteriorcolor(n::Int)
    n == 0 && return RGBf(0.12, 0.12, 0.12)          # no cycle found: near the boundary
    v = 1 - 0.55 * exp(-0.05 * n)                    # light grey far out, darker near M
    return RGBf(0.35 + 0.6v, 0.35 + 0.6v, 0.37 + 0.6v)
end

"""
    hyperbolicplot!(ax, center, halfwidth; rings=(0.25, 0.5, 0.75), angles=0, kwargs...)
    hyperbolicplot!(ax, img::HyperbolicImage; rings, angles)

Draw hyperbolic components in the parameter plane through their multiplier map ``ρ``: the
interior of a component of period p gets the colour of p, light at the center (``ρ = 0``) and
saturated at the boundary (``|ρ| = 1``); `rings` are the internal radii drawn as contours and
`angles` > 0 draws that many internal rays (contours of arg ρ). The exterior is grey by escape
time; pixels where no cycle was found (slow convergence, near the boundary) are dark.
Keyword arguments go to [`hyperbolicimage`](@ref). Returns the image.
"""
function hyperbolicplot!(ax, center::Number, halfwidth::Real; rings = (0.25, 0.5, 0.75), angles::Int = 0,
                         kwargs...)
    img = hyperbolicimage(center, halfwidth; kwargs...)
    hyperbolicplot!(ax, img; rings, angles)
    return img
end

function hyperbolicplot!(ax, img::HyperbolicImage; rings = (0.25, 0.5, 0.75), angles::Int = 0)
    colors = [p > 0 ? _interiorcolor(p, ρ) : _exteriorcolor(n)
              for (n, p, ρ) in zip(img.escape, img.period, img.rho)]
    image!(ax, (img.x[1], img.x[end]), (img.y[1], img.y[end]), colors; interpolate = false)
    if !isempty(rings)
        r = [p > 0 ? abs(ρ) : NaN for (p, ρ) in zip(img.period, img.rho)]
        contour!(ax, img.x, img.y, r; levels = collect(rings), color = (:black, 0.35), linewidth = 0.7)
    end
    if angles > 0
        # rays of internal angle k/angles: contours of arg ρ, which jumps at arg = ±π, so the
        # contour levels avoid ±π and the jump is masked
        a = [p > 0 && abs(ρ) > 0.02 ? angle(ρ) / 2π : NaN for (p, ρ) in zip(img.period, img.rho)]
        levels = [k / angles - 0.5 for k in 1:(angles - 1)]
        contour!(ax, img.x, img.y, a; levels = levels, color = (:black, 0.25), linewidth = 0.5)
    end
    return ax
end

"""
    hyperbolicplot(center, halfwidth; kwargs...)

A figure with [`hyperbolicplot!`](@ref). Returns `(fig, ax)`.
"""
function hyperbolicplot(center::Number, halfwidth::Real; kwargs...)
    fig = Figure(size = (700, 700))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "Re c", ylabel = "Im c")
    hyperbolicplot!(ax, center, halfwidth; kwargs...)
    return fig, ax
end

# ============================================================================
# Geometry helpers
# ============================================================================

_circle(c, r; n = 128) = [Point2d(real(c) + r * cospi(2t), imag(c) + r * sinpi(2t)) for t in LinRange(0, 1, n)]

_square(c, r) = [Point2d(real(c) - r, imag(c) - r), Point2d(real(c) + r, imag(c) - r),
                 Point2d(real(c) + r, imag(c) + r), Point2d(real(c) - r, imag(c) + r),
                 Point2d(real(c) - r, imag(c) - r)]

# points of the parameter plane in coordinates relative to `origin`, in units of `scale`:
# u = (c - origin)/scale, computed in BigFloat so that offsets far below Float64 resolution of
# c itself are still drawn correctly
_local(c, origin, scale) = setprecision(BigFloat, max(256, precision(BigFloat))) do
    ComplexF64((Complex{BigFloat}(c) - Complex{BigFloat}(origin)) / BigFloat(scale))
end
_localpoint(c, origin, scale) = (u = _local(c, origin, scale); Point2d(real(u), imag(u)))

_f64(x) = Float64(x)

# ============================================================================
# Koebe disks
# ============================================================================

"""
    koebedisk(c0, p, ρ=0; prec=128)

The Koebe certificate at the point of internal coordinate (multiplier) `ρ` of the hyperbolic
component of period `p` with center (approximately) `c0`. Returns the
`KoebeCertificate.KoebeResult` (or `nothing` if the point could not be found): when `ok`, the
disk of radius `inradius` around `c` lies inside the component, and the center of the
component lies within `err` of `c`.
"""
function koebedisk(c0::Number, p::Integer, ρ::Number = 0; prec::Int = 128)
    c0b = setprecision(() -> Complex{BigFloat}(c0), BigFloat, prec)
    iszero(ρ) && return koebe_certify(c0b, p; prec = prec)
    c, z, ok = interior_point(c0b, p, ρ; prec = prec)
    ok || return nothing
    return koebe_certify(c, p; prec = prec, center = z)
end

"""
    koebecover(c0, p; radii=(0, 0.4, 0.65, 0.8, 0.9, 0.95), nangles=10, prec=128)

Koebe certificates at the points of internal radius `radii` and `nangles` internal angles of the
component of period `p` with center `c0`: the certified disks fill out the component. Returns a
vector of named tuples `(rho, result)`.
"""
function koebecover(c0::Number, p::Integer; radii = (0, 0.4, 0.65, 0.8, 0.9, 0.95), nangles::Int = 10,
                    prec::Int = 128)
    out = NamedTuple{(:rho, :result),Tuple{ComplexF64,KoebeResult}}[]
    for r in radii
        for k in (iszero(r) ? (0:0) : (0:(nangles - 1)))
            ρ = r * cispi(2k / nangles + (isodd(round(Int, 20r)) ? 1 / nangles : 0))
            res = koebedisk(c0, p, ρ; prec = prec)
            res === nothing || push!(out, (rho = ComplexF64(ρ), result = res))
        end
    end
    return out
end

"""
    koebediskplot!(ax, results; origin=0, scale=1, color=:white, showerr=:center, showcenter=true)

Draw Koebe certificates (`KoebeResult`s, or the output of [`koebecover`](@ref)): the certified
disk inside the component, filled, and the disk of radius `err` around the same point, dashed,
which is certified to contain the center of the component: for every certificate with
`showerr = true`, only for those made at a center (internal coordinate 0, where `err` is tiny)
with `showerr = :center`, or for none with `false`. Away from the center the error disks are
large: they all contain the center, which is what the Koebe chain uses. Points are drawn as
`(c - origin)/scale` (see [`certificatezoom`](@ref)); the defaults draw them in place.
Certificates that failed are drawn as red crosses.
"""
function koebediskplot!(ax, results; origin = 0, scale = 1, color = :white, showerr = :center,
                        showcenter::Bool = true, linewidth = 1.2)
    for item in results
        k = item isa KoebeResult ? item : item.result
        u = _local(k.c, origin, scale)
        if !k.ok
            scatter!(ax, [Point2d(real(u), imag(u))]; marker = :xcross, color = :red, markersize = 9)
            continue
        end
        r = _f64(k.inradius / BigFloat(scale))
        r < 1e6 && poly!(ax, _circle(u, r); color = (color, 0.35), strokecolor = (:black, 0.8), strokewidth = linewidth)
        atcenter = item isa KoebeResult ? k.err < k.inradius : iszero(item.rho)
        if showerr === true || (showerr === :center && atcenter)
            e = _f64(k.err / BigFloat(scale))
            e < 1e6 && lines!(ax, _circle(u, e); color = (:black, 0.7), linestyle = :dash, linewidth = 0.8 * linewidth)
        end
        showcenter && scatter!(ax, [Point2d(real(u), imag(u))]; color = :black, markersize = 4)
    end
    return ax
end

"""
    koebecoverplot(c0, p; halfwidth=nothing, kwargs...)

A component of period `p` with center `c0`, drawn by [`hyperbolicplot!`](@ref), with the Koebe
disks of [`koebecover`](@ref) on top: every filled disk is proved to lie inside the component.
With `showerr = true` the error disks of all certificates are drawn dashed: each is proved to
contain the center. Returns `(fig, ax, cover)`.
"""
function koebecoverplot(c0::Number, p::Integer; halfwidth = nothing, radii = (0, 0.4, 0.65, 0.8, 0.9, 0.95),
                        nangles::Int = 10, prec::Int = 128, showerr = :center, resolution = (700, 700),
                        maxiter::Int = 4000, title = "Koebe disks in the period-$p component at $(ComplexF64(c0))")
    cover = koebecover(c0, p; radii, nangles, prec)
    h = something(halfwidth, 2.2 * maximum(_f64(abs(Complex{BigFloat}(x.result.c) - Complex{BigFloat}(c0)) +
                                                  x.result.inradius) for x in cover if x.result.ok; init = 1e-3))
    fig = Figure(size = (760, 760))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), title = title, xlabel = "Re c", ylabel = "Im c")
    hyperbolicplot!(ax, c0, h; resolution, maxiter, pmax = max(64, p))
    koebediskplot!(ax, cover; showerr)
    limits!(ax, real(ComplexF64(c0)) - h, real(ComplexF64(c0)) + h, imag(ComplexF64(c0)) - h, imag(ComplexF64(c0)) + h)
    return fig, ax, cover
end

# ============================================================================
# The Koebe chain from a parameter to the center of its component
# ============================================================================

"""
    koebechain(c; pmax=256, prec=nothing)

Follow the internal ray of the hyperbolic component containing `c` to its center with a chain
of certified Koebe disks, as `parameter_address` does, and keep the chain. Returns a named
tuple `(ok, reason, period, chain)`; `chain` is the vector of `KoebeResult`s from the one at `c`
to the one at the center (whose `err` bounds the distance to the true center). Returns
`nothing` if no attracting cycle was found.
"""
function koebechain(c::Number; pmax::Int = 256, maxiter::Int = 1_000_000, prec = nothing)
    cyc = find_attracting_cycle(c; pmax = pmax, maxiter = maxiter)
    cyc === nothing && return nothing
    p, z, ρ = cyc
    cprec = c isa Complex{BigFloat} ? precision(real(c)) : 53
    prec = something(prec, max(128, cprec + 64, 3p + 64))
    chain = KoebeResult[]
    ok, why, _, _ = chain_to_center(c, z, ρ, p; prec = prec, record = chain)
    return (ok = ok, reason = why, period = p, chain = chain)
end

"""
    koebechainplot!(ax, chain; origin=0, scale=1, color=:white)

Draw a Koebe chain (from [`koebechain`](@ref)): each certified disk, the path through the points
where the certificates were made, and the final error disk around the center.
"""
function koebechainplot!(ax, chain::AbstractVector; origin = 0, scale = 1, color = :white, linewidth = 1.2)
    isempty(chain) && return ax
    pts = [_localpoint(k.c, origin, scale) for k in chain]
    koebediskplot!(ax, chain[1:(end - 1)]; origin, scale, color, showerr = false, showcenter = false, linewidth)
    koebediskplot!(ax, chain[end:end]; origin, scale, color = :gold, showerr = true, linewidth)
    lines!(ax, pts; color = :black, linewidth = linewidth)
    scatter!(ax, pts; color = :black, markersize = 5)
    scatter!(ax, pts[1:1]; color = :red, markersize = 10, marker = :diamond)
    return ax
end

"""
    koebechainplot(c; halfwidth=nothing, kwargs...)

The component containing `c` with the certified Koebe chain from `c` (red diamond) to the
center (gold disk, with its error bound dashed). Returns `(fig, ax, result)`.
"""
function koebechainplot(c::Number; halfwidth = nothing, pmax::Int = 256, prec = nothing, resolution = (700, 700),
                        maxiter::Int = 4000)
    res = koebechain(c; pmax, prec)
    res === nothing && error("no attracting cycle found at c = $c (period ≤ $pmax)")
    chain = res.chain
    isempty(chain) && error("the Koebe certificate at c failed: $(res.reason)")
    cc = ComplexF64(c); c0 = ComplexF64(chain[end].c)
    h = something(halfwidth, 1.6 * max(abs(cc - c0), maximum(_f64(k.inradius) for k in chain if k.ok)))
    mid = (cc + c0) / 2
    fig = Figure(size = (760, 760))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "Re c", ylabel = "Im c",
              title = "Koebe chain, period $(res.period): $(length(chain)) certified disks" *
                      (res.ok ? "" : " ($(res.reason))"))
    hyperbolicplot!(ax, mid, h; resolution, maxiter, pmax = max(64, res.period))
    koebechainplot!(ax, chain)
    limits!(ax, real(mid) - h, real(mid) + h, imag(mid) - h, imag(mid) + h)
    return fig, ax, res
end

# ============================================================================
# The certificate of a Location (centers, Misiurewicz points, roots, interior points)
# ============================================================================

"""
    certificateplot!(ax, L::Location; origin=0, scale=1, label=true)

Draw what `locate` certified about `L`: for a center, the Koebe disk inside the component
(recomputed with `koebe_certify`) and the disk of radius `L.radius` that contains the true
center; for a Misiurewicz point, a root or an interior point, the Krawczyk box of half-side
`L.radius` that contains exactly one such point. Uncertified locations are drawn as an open
circle of the estimated radius.
"""
function certificateplot!(ax, L::Location; origin = 0, scale = 1, label::Bool = true, color = :white,
                          koebe = nothing)
    L.kind == :failed && return ax
    u = _local(L.c, origin, scale)
    r = isfinite(L.radius) ? _f64(L.radius / BigFloat(scale)) : NaN
    if L.kind == :center && L.certified
        k = something(koebe, koebe_certify(L.c, L.period; prec = max(128, precision(real(L.c)))))
        if k.ok
            poly!(ax, _circle(u, _f64(k.inradius / BigFloat(scale))); color = (color, 0.35),
                  strokecolor = :black, strokewidth = 1.2)
        end
        isfinite(r) && lines!(ax, _circle(u, r); color = :black, linestyle = :dash)
    elseif L.kind in (:misiurewicz, :root, :interior) && L.certified
        isfinite(r) && r < 1e6 && poly!(ax, _square(u, r); color = (:orange, 0.25), strokecolor = :darkorange3, strokewidth = 1.5)
    elseif isfinite(r)
        r < 1e6 && lines!(ax, _circle(u, r); color = :red, linestyle = :dot)
    end
    marker = L.kind == :misiurewicz ? :diamond : L.kind == :root ? :utriangle : :circle
    scatter!(ax, [Point2d(real(u), imag(u))]; color = :black, marker, markersize = 8)
    if label
        text!(ax, Point2d(real(u), imag(u)); text = _locationlabel(L), fontsize = 11, offset = (6, 6),
              align = (:left, :bottom))
    end
    return ax
end

function _locationlabel(L::Location)
    s = string(L.kind)
    L.kind == :misiurewicz && (s *= " ($(L.preperiod), $(L.period))")
    L.kind in (:center, :root, :interior) && L.period > 0 && (s *= ", period $(L.period)")
    isempty(L.angles) || (s *= "\n" * join(string.(L.angles), ", "))
    s *= "\n" * (L.certified ? "certified" : "not certified") * ", r ≤ " * @sprintf("%.2g", Float64(L.radius))
    return s
end

"""
    locationplot(Ls; halfwidth=nothing, rays=true, kwargs...)

Hyperbolic components around one or more `Location`s (from `locate`, `root`, ...), with their
certificates ([`certificateplot!`](@ref)) and, with `rays`, the parameter rays of their
external angles. Returns `(fig, ax)`.
"""
function locationplot(Ls; halfwidth = nothing, center = nothing, rays::Bool = true, raylevels::Int = 150,
                      resolution = (700, 700), maxiter::Int = 4000, pmax::Int = 64, title = "")
    Ls = Ls isa Location ? [Ls] : collect(Ls)
    Ls = filter(L -> L.kind != :failed, Ls)
    isempty(Ls) && error("no location to draw")
    cs = [ComplexF64(L.c) for L in Ls]
    mid = something(center, sum(cs) / length(cs))
    spread = maximum(abs.(cs .- mid))
    h = something(halfwidth, spread > 0 ? 1.5 * spread : 0.05)
    fig = Figure(size = (760, 760))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "Re c", ylabel = "Im c", title = title)
    hyperbolicplot!(ax, mid, h; resolution, maxiter, pmax)
    if rays
        for L in Ls, θ in L.angles
            θ isa Rational || continue
            parameterrayplot!(ax, θ; levels = raylevels, colorbyprecision = false, color = (:black, 0.7))
        end
    end
    for L in Ls
        certificateplot!(ax, L)
    end
    limits!(ax, real(mid) - h, real(mid) + h, imag(mid) - h, imag(mid) + h)
    return fig, ax
end

# ============================================================================
# The zoom ladder: a certificate at every scale down to its error bound
# ============================================================================

"""
    certificatezoom(x; levels=4, outer=nothing, inner=nothing, resolution=(360, 360))

Draw a certificate at a ladder of `levels` scales, from the scale of the component (`outer`,
by default from the Koebe radius) to the scale of the error bound (`inner`): down to it for a
certificate at a center, whose error bound is tiny, and out to it for one made away from the
center, whose error disk is larger than its Koebe disk and contains the center. Each panel
is centered at the certified point c̃ and drawn in coordinates (c - c̃)/s for its scale s, so
the error disk, often 10⁻³⁰ across, is drawn as precisely as the component. The fractal
background is drawn where Float64 can still resolve it.

`x` is a `KoebeResult` (e.g. from [`koebedisk`](@ref)) or a certified `Location`. Returns the
figure.
"""
function certificatezoom(x; levels::Int = 4, outer = nothing, inner = nothing, resolution = (360, 360),
                         maxiter::Int = 4000)
    k, L = x isa KoebeResult ? (x, nothing) : (nothing, x)
    if L !== nothing && L.kind == :center && L.certified
        k = koebe_certify(L.c, L.period; prec = max(128, precision(real(L.c))))
    end
    c̃ = k !== nothing ? k.c : L.c
    p = k !== nothing ? k.period : L.period
    errbound = k !== nothing ? k.err : L.radius
    outer = BigFloat(something(outer, k !== nothing && k.ok ? 6 * k.inradius : max(1e3 * errbound, big(0.05))))
    inner = BigFloat(something(inner, 3 * errbound))
    scales = levels == 1 ? [outer] :
             [outer * (inner / outer)^(BigFloat(i) / (levels - 1)) for i in 0:(levels - 1)]
    ncol = min(levels, 4)
    fig = Figure(size = (ncol * resolution[1] + 40, cld(levels, ncol) * (resolution[2] + 50)))
    for (i, s) in enumerate(scales)
        ax = Axis(fig[cld(i, ncol), mod1(i, ncol)]; aspect = DataAspect(),
                  title = "scale s = " * @sprintf("%.1e", Float64(s)),
                  xlabel = "Re(c - c̃)/s", ylabel = "Im(c - c̃)/s", titlesize = 12)
        # the background where Float64 resolves pixels of size s/resolution around c̃
        if Float64(s) / resolution[1] > 4 * eps(max(1.0, abs(ComplexF64(c̃))))
            img = hyperbolicimage(ComplexF64(c̃), Float64(s); resolution, maxiter, pmax = max(64, p))
            img = HyperbolicImage((img.x .- real(ComplexF64(c̃))) ./ Float64(s),
                                  (img.y .- imag(ComplexF64(c̃))) ./ Float64(s), img.escape, img.period, img.rho)
            hyperbolicplot!(ax, img; rings = (0.25, 0.5, 0.75))
        else
            ax.backgroundcolor = RGBf(0.93, 0.93, 0.9)
            text!(ax, Point2d(-0.95, -0.95); text = "below Float64 resolution", fontsize = 10,
                  align = (:left, :bottom), color = :gray40)
        end
        notes = String[]
        if k !== nothing
            koebediskplot!(ax, [k]; origin = c̃, scale = s, showerr = true)
            if k.ok && k.inradius / s > 1.5
                push!(notes, "the whole view lies in the\nKoebe disk, so inside W")
                k.inradius / s >= 1e6 && (ax.backgroundcolor = RGBf(0.86, 0.93, 0.86))
            end
            e = Float64(k.err / s)
            e < 0.02 && push!(notes, "the center of W is within\n" * @sprintf("%.1e", e) * " view widths of c̃")
            e >= 0.02 && e < 1 && push!(notes, "the center of W lies\nin the dashed disk")
        end
        if L !== nothing && L.kind != :center
            certificateplot!(ax, L; origin = c̃, scale = s, label = false)
            r = Float64(L.radius / s)
            L.certified && r > 1.5 && push!(notes, "the whole view lies in the\nKrawczyk box")
            L.certified && r >= 1e6 && (ax.backgroundcolor = RGBf(0.98, 0.9, 0.8))
            L.certified && r < 0.02 && push!(notes, "the point is within\n" * @sprintf("%.1e", r) * " view widths of c̃")
        end
        isempty(notes) || text!(ax, Point2d(-0.95, 0.95); text = join(notes, "\n"), fontsize = 10,
                                align = (:left, :top), color = :black)
        limits!(ax, -1, 1, -1, 1)
    end
    what = k !== nothing ? "Koebe certificate, period $p: inradius " * @sprintf("%.3g", Float64(k.inradius)) *
                           ", center within " * @sprintf("%.3g", Float64(k.err)) :
                           "$(L.kind) certificate: r = " * @sprintf("%.3g", Float64(L.radius))
    Label(fig[0, :], what; fontsize = 14)
    return fig
end

# ============================================================================
# The certificate in the dynamical plane: the trapping disk of the Koebe certificate
# ============================================================================

"""
    trappingdiskplot(k::KoebeResult; halfwidth=2, resolution=(600, 600))

The dynamical plane of f(z) = z² + c̃ for a Koebe certificate `k`: the filled Julia set,
coloured by the attracting basin, the critical orbit (the attracting cycle) and the disk of
radius `k.box_radius` around f^p(0) that the certificate proved f^p maps into itself with
|(f^p)'| < 1. This is where the box is for a certificate made at a center (`koebedisk(c0, p)`);
one made away from the center (`koebedisk(c0, p, ρ)`) puts it around a point of the cycle
instead, which is not drawn. Returns `(fig, ax)`.
"""
function trappingdiskplot(k::KoebeResult; halfwidth = 2.0, center = 0.0, resolution = (600, 600), maxiter::Int = 500)
    c = ComplexF64(k.c); p = k.period
    nx, ny = resolution
    xs = LinRange(real(center) - halfwidth, real(center) + halfwidth, nx)
    ys = LinRange(imag(center) - halfwidth, imag(center) + halfwidth, ny)
    # the cycle the critical orbit is attracted to: f^1(0), …, f^p(0)
    zs = ComplexF64[]; z = 0.0im
    for _ in 1:p
        z = z * z + c
        push!(zs, z)
    end
    zp = zs[end]       # f^p(0): the box of the certificate is centered here
    # colour each point of the filled Julia set by the point of the cycle that f^{kp} of it
    # approaches (the immediate basins and their preimages), the rest by escape
    basin = [RGBf(weighted_color_mean(0.45, PERIOD_COLORS[mod1(i, length(PERIOD_COLORS))], colorant"white"))
             for i in 1:p]
    pic = Matrix{RGBf}(undef, nx, ny)
    N = p * cld(maxiter, p)
    Threads.@threads for j in 1:ny
        for i in 1:nx
            w = complex(xs[i], ys[j]); n = 0      # (not `z`: that would be shared by the threads)
            while n < N && abs2(w) < 1e8
                w = w * w + c; n += 1
            end
            pic[i, j] = n < N ? RGBf(0.97, 0.97, 0.97 - 0.1 * exp(-0.1n)) : basin[argmin(abs.(zs .- w))]
        end
    end
    fig = Figure(size = (700, 700))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "Re z", ylabel = "Im z",
              title = "f(z) = z² + c̃, period $p: trapping disk of the Koebe certificate")
    image!(ax, (xs[1], xs[end]), (ys[1], ys[end]), pic; interpolate = false)
    lines!(ax, _circle(zp, Float64(k.box_radius)); color = :darkorange3, linewidth = 2)
    scatter!(ax, Point2d.(real.(zs), imag.(zs)); color = :black, markersize = 6)
    scatter!(ax, [Point2d(0, 0)]; color = :red, marker = :xcross, markersize = 10)
    text!(ax, Point2d(real(zp), imag(zp)); text = " r = " * @sprintf("%.2g", Float64(k.box_radius)),
          fontsize = 11, align = (:left, :bottom))
    return fig, ax
end

# ============================================================================
# Parameter rays traced by Mandelbrot.ParameterRay, coloured by working precision
# ============================================================================

"""
    parameterraypoints(θ; levels=60, prec=128)

The points of the parameter ray of angle `θ` (a `Rational` or a lazy binary expansion) traced
inwards with `Mandelbrot.ParameterRay`, one point per level, and the working precision (bits)
at each: the ray raises its precision as it goes deeper. Returns `(points, precisions)`.
"""
function parameterraypoints(θ; levels::Int = 60, prec::Int = 128, sharpness::Int = 8)
    R = ParameterRay(θ; prec = prec, sharpness = sharpness)
    pts = ComplexF64[ComplexF64(R.c)]; precs = Int[R.prec]
    for _ in 1:levels
        try
            Mandelbrot.advance!(R, 1)
        catch e
            @warn "parameter ray stopped" θ level = R.level exception = e
            break
        end
        push!(pts, ComplexF64(R.c)); push!(precs, R.prec)
    end
    return pts, precs
end

"""
    parameterrayplot!(ax, θ; levels=60, colorbyprecision=true, color=:black)

Draw the parameter ray of angle `θ` traced by `Mandelbrot.ParameterRay`; with
`colorbyprecision` the ray is coloured by the working precision at each level, log₂ of the bits on the
`:plasma` colormap from 64 (6) to 8192 (13) bits.
"""
function parameterrayplot!(ax, θ; levels::Int = 60, prec::Int = 128, colorbyprecision::Bool = true,
                           color = :black, linewidth = 1.5)
    pts, precs = parameterraypoints(θ; levels, prec)
    P = Point2d.(real.(pts), imag.(pts))
    if colorbyprecision
        lines!(ax, P; color = log2.(precs), colormap = :plasma, colorrange = (6, 13), linewidth = linewidth)
    else
        lines!(ax, P; color = color, linewidth = linewidth)
    end
    return ax
end

# ============================================================================
# identify(c): what a parameter is, drawn
# ============================================================================

"""
    identifyplot(c; halfwidth=nothing, kwargs...)

Run `identify(c)` and draw the answer: for an interior point the certified Koebe chain to the
center of its component; for an exterior point the parameter ray through c (traced inwards
from the external angle that was read off); for a Misiurewicz point or a boundary point the
certificate of the point found. The text of the `Identification` is shown beside the
picture. Returns `(fig, ax, I)`.
"""
function identifyplot(c::Number; halfwidth = nothing, resolution = (700, 700), maxiter::Int = 4000,
                      pmax::Int = 256, kwargs...)
    I = identify(c; pmax = pmax, kwargs...)
    cc = ComplexF64(c)
    fig = Figure(size = (1150, 760))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "Re c", ylabel = "Im c", title = "identify($cc)")
    chain = nothing
    mid = cc
    h = something(halfwidth, 0.05)
    if I.kind == :interior
        res = koebechain(c; pmax)
        if res !== nothing && !isempty(res.chain)
            chain = res.chain
            c0 = ComplexF64(chain[end].c)
            mid = (cc + c0) / 2
            halfwidth === nothing && (h = 1.6 * max(abs(cc - c0), maximum(_f64(k.inradius) for k in chain if k.ok)))
        end
    elseif I.kind == :exterior && I.distance !== nothing
        halfwidth === nothing && (h = clamp(40 * Float64(I.distance), 1e-10, 0.5))
    elseif I.location isa Location
        halfwidth === nothing && (h = 0.05)
    end
    hyperbolicplot!(ax, mid, h; resolution, maxiter, pmax = min(pmax, 128))
    if chain !== nothing
        koebechainplot!(ax, chain)
    elseif I.kind == :exterior
        # the external angle is known to as many binary digits b₁…b_N as the escape time N:
        # down to level N the ray of the dyadic angle 0.b₁…b_N runs with the ray through c
        bits = Mandelbrot.exray_out(cc)
        if bits !== nothing
            θ = sum(big(b) // big(2)^i for (i, b) in enumerate(bits))
            pts, _ = parameterraypoints(θ; levels = length(bits))
            lines!(ax, Point2d.(real.(pts), imag.(pts)); color = :black, linewidth = 1.5)
        end
    end
    I.location isa Location && certificateplot!(ax, I.location)
    scatter!(ax, [Point2d(real(cc), imag(cc))]; color = :red, marker = :diamond, markersize = 11)
    limits!(ax, real(mid) - h, real(mid) + h, imag(mid) - h, imag(mid) + h)
    Label(fig[1, 2], _hardwrap(sprint(show, I), 50); tellheight = false, justification = :left,
          halign = :left, valign = :top, fontsize = 11)
    colsize!(fig.layout, 2, Fixed(400))
    return fig, ax, I
end

# break every line into pieces of at most n characters (the text of an infinite address has no
# spaces to wrap at)
_hardwrap(text, n) = join((join((join(ch) for ch in Iterators.partition(collect(l), n)), "\n")
                           for l in split(text, '\n')), "\n")

# ============================================================================
# Orbit portraits
# ============================================================================

"""
    orbitportraitplot!(ax, P::OrbitPortrait; labels=true)

Milnor's orbit portrait `P` on the circle: the angles of each set A_j joined by chords (the
boundary of the gap they span), one colour per point of the orbit, with the characteristic arc
of A_1 drawn thick.
"""
function orbitportraitplot!(ax, P::OrbitPortrait; labels::Bool = true)
    lines!(ax, _circle(0, 1; n = 256); color = :gray50)
    for j in 1:P.period
        A = sort(Float64.(P[j]))
        col = PERIOD_COLORS[mod1(j, length(PERIOD_COLORS))]
        pts = [Point2d(cospi(2t), sinpi(2t)) for t in A]
        length(pts) >= 2 && lines!(ax, vcat(pts, pts[1:1]); color = col, linewidth = 2)
        scatter!(ax, pts; color = col, markersize = 8)
        if labels
            for (t, q) in zip(P[j], pts)
                text!(ax, 1.12 * q; text = string(t), fontsize = 10, align = (:center, :center), color = col)
            end
        end
    end
    if P.valence >= 2
        a, b = Float64.(characteristicarc(P))
        b < a && (b += 1)
        lines!(ax, [Point2d(cospi(2t), sinpi(2t)) for t in LinRange(a, b, 64)]; color = :black, linewidth = 4)
    end
    return ax
end

"""
    orbitportraitplot(θ::Rational)

The orbit portrait of the periodic angle `θ` (`OrbitPortrait(θ)`). Returns `(fig, ax, P)`.
"""
function orbitportraitplot(θ::Rational)
    P = OrbitPortrait(θ)
    fig = Figure(size = (560, 600))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), title = "orbit portrait of $θ: period $(P.period), valence $(P.valence)")
    hidedecorations!(ax); hidespines!(ax)
    orbitportraitplot!(ax, P)
    limits!(ax, -1.35, 1.35, -1.35, 1.35)
    return fig, ax, P
end

# ============================================================================
# Infinite addresses: centers of the truncations converging
# ============================================================================

"""
    addresslimit(A; terms=8, digits=20)

The centers of the hyperbolic components of the truncations of the (infinite) angled internal
address `A` with 2, 3, …, `terms` entries, located with `locate`. Returns the vector of
`Location`s; their centers converge to the point of `A` (what `locate(A)` extrapolates).
"""
function addresslimit(A; terms::Int = 8, digits::Int = 20)
    Ls = Location[]
    for n in 2:terms
        B = try
            Mandelbrot.truncate(A, n)
        catch e
            e isa Mandelbrot.NotDetermined && break
            rethrow()
        end
        L = locate(B; digits = digits, check = false)
        L.kind == :failed && break
        push!(Ls, L)
    end
    return Ls
end

"""
    addresslimitplot(A; terms=8, halfwidth=nothing)

The centers of the truncations of the address `A` ([`addresslimit`](@ref)), joined in order,
over the hyperbolic components around them, with the point `locate(A)` estimates. Returns
`(fig, ax, locations)`.
"""
function addresslimitplot(A; terms::Int = 8, halfwidth = nothing, resolution = (700, 700), maxiter::Int = 6000,
                          pmax::Int = 128, limit::Bool = true)
    Ls = addresslimit(A; terms)
    isempty(Ls) && error("could not locate any truncation of the address")
    cs = [ComplexF64(L.c) for L in Ls]
    Lim = limit ? locate(A; digits = 20) : nothing
    mid = Lim !== nothing && Lim.kind != :failed ? ComplexF64(Lim.c) : cs[end]
    h = something(halfwidth, 1.2 * maximum(abs.(cs .- mid)))
    fig = Figure(size = (760, 760))
    ax = Axis(fig[1, 1]; aspect = DataAspect(), xlabel = "Re c", ylabel = "Im c",
              title = "centers of the truncations of the address")
    hyperbolicplot!(ax, mid, h; resolution, maxiter, pmax)
    lines!(ax, Point2d.(real.(cs), imag.(cs)); color = :black)
    scatter!(ax, Point2d.(real.(cs), imag.(cs)); color = :black, markersize = 6)
    last = complex(Inf, Inf)
    for L in Ls
        cL = ComplexF64(L.c)
        abs(cL - last) < 0.06h && continue       # skip labels that would overlap
        text!(ax, Point2d(real(cL), imag(cL)); text = string(L.period), fontsize = 10, offset = (4, 4))
        last = cL
    end
    if Lim !== nothing && Lim.kind != :failed
        scatter!(ax, [Point2d(real(mid), imag(mid))]; color = :red, marker = :star5, markersize = 14)
    end
    limits!(ax, real(mid) - h, real(mid) + h, imag(mid) - h, imag(mid) + h)
    return fig, ax, Ls
end
