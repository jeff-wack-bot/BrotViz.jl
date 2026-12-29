function plot_leaf!(ax, leaf::Leaf, color = "black")
    a = leaf.a
    b = leaf.b
    θ = (a + b) / 2
    return if abs2(a - b) < 0.25
        δ = (b - a) / 2
        r = sec(2 * π * δ)
        center = r * exp(2 * π * 1im * θ)
        radius = abs(exp(2 * π * 1im * a) - center)
        #arc!(Point2f(real(center),imag(center)),radius,-π,π, color = color)
        arc!(Point2f(real(center), imag(center)), radius, 2 * π * (θ + 0.25 + δ), 2 * π * (θ + 0.75 - δ), color = color)
    elseif abs2(a - b) > 0.25
        δ = (a - b) / 2
        r = sec(2 * π * δ)
        center = r * exp(2 * π * 1im * θ)
        radius = abs(exp(2 * π * 1im * a) - center)
        arc!(Point2f(real(center), imag(center)), radius, 2 * π * (θ - δ - 0.25), 2 * π * (θ + δ + 0.25), color = color)
    else
        lines!([real(exp(2 * π * 1im * a)), real(exp(2 * π * 1im * b))], [imag(exp(2 * π * 1im * a)), imag(exp(2 * π * 1im * b))], color = color)
    end
end

# Proposition II.4.5, page 69
function saturation(alpha)
    leaves = [[Leaf(alpha / 2, alpha / 2 + 1 // 2)]]
    for j in 1:9
        children = copy(leaves[end])
        parents = vcat([pre_images(leaf, alpha) for leaf in children]...)
        push!(leaves, parents)
    end
    return leaves
end

function show_lamination(alpha)
    f = Figure()
    ax = Axis(f[1, 1], aspect = 1)
    r = 2
    xlims!(ax, -r, r)
    ylims!(ax, -r, r)
    hidedecorations!(ax)

    arc!(Point2f(0.0, 0.0), 1.0, 0.0, 2 * π, color = :black)
    L = saturation(alpha)
    C = colorschemes[:southwest].colors
    for G in enumerate(L)
        color = C[G[1]]
        for leaf in G[2]
            plot_leaf!(ax, leaf, color)
        end
    end
    return f
end

function periodiclamination(alpha::Rational)
    beta = conjugate(alpha)

    m = Leaf(alpha, beta)

    c1 = critical_leaf(alpha)
    c2 = critical_leaf(beta)

    orb = orbit(m)

    f = Figure()
    ax = Axis(f[1, 1], aspect = 1)
    r = 1.5
    xlims!(ax, -r, r)
    ylims!(ax, -r, r)
    hidedecorations!(ax)
    arc!(Point2f(0.0, 0.0), 1.0, 0.0, 2 * π, color = :black)

    n = period(orb)

    for (j, leaf) in enumerate(orb.items)
        plot_leaf!(ax, leaf, get(ColorSchemes.rainbow, float(j) / float(n)))
    end

    plot_leaf!(ax, c1)
    plot_leaf!(ax, c2)

    return f
end

