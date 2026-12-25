# Gallery of the certified constructions of Mandelbrot.jl (directory branch), drawn with BrotViz.
# Run with an environment that has BrotViz, Mandelbrot and CairoMakie:
#     julia --project=<env> -t auto sandbox/certificates/gallery.jl [outdir]
using BrotViz, Mandelbrot, CairoMakie
using Mandelbrot: AngledInternalAddress

outdir = get(ARGS, 1, joinpath(@__DIR__, "output"))
mkpath(outdir)
out(name) = joinpath(outdir, name)
step(msg) = (println(msg); flush(stdout))

# 1. Koebe disks covering a component: the period-3 component of 1/7 (the rabbit's)
step("koebe cover")
L3 = locate(1 // 7; digits = 30)
fig, ax, cover = koebecoverplot(L3.c, 3)
save(out("01_koebe_cover_p3.png"), fig)
# the same with every error bound: each dashed circle is proved to contain the center
fig, ax, _ = koebecoverplot(L3.c, 3; radii = (0, 0.5, 0.8), nangles = 6, showerr = true)
save(out("01b_koebe_cover_p3_errors.png"), fig)

# the main cardioid, period 1, and the 2/5-limb's period-5 component
fig, ax, _ = koebecoverplot(0.0, 1; radii = (0, 0.5, 0.75, 0.9, 0.97), nangles = 12)
save(out("02_koebe_cover_cardioid.png"), fig)
L5 = locate(9 // 31; digits = 30)
fig, ax, _ = koebecoverplot(L5.c, 5)
save(out("03_koebe_cover_p5.png"), fig)

# 2. the Koebe chain from a parameter to the center of its component
step("koebe chain")
c = interior_point(Complex{BigFloat}(L3.c), 3, 0.93 * cispi(2 * 0.3); prec = 128)[1]
fig, ax, res = koebechainplot(ComplexF64(c))
save(out("04_koebe_chain_p3.png"), fig)
fig, ax, res = koebechainplot(-1.76 + 0.0im)          # in the period-3 airplane component (-7/4 is its root)
save(out("05_koebe_chain_airplane.png"), fig)

# 3. the zoom ladder: the certificate at the center from the component down to the error bound
step("zoom")
save(out("06_zoom_center_p3.png"), certificatezoom(L3; levels = 4))
k = koebedisk(L3.c, 3, 0.8 * cispi(0.4))
save(out("07_zoom_interior_p3.png"), certificatezoom(k; levels = 4))

# 4. Krawczyk boxes: a Misiurewicz point, a root and an interior point with their certificates
step("locations")
Lm = locate(1 // 6; digits = 30)          # Misiurewicz point c = i, preperiod 1, period 2
fig, ax = locationplot(Lm; halfwidth = 0.25, title = "locate(1//6)")
save(out("08_misiurewicz.png"), fig)
save(out("09_zoom_misiurewicz.png"), certificatezoom(Lm; levels = 4))
A = AngledInternalAddress(1 // 7)
Lr = root(A; digits = 30)
Li = locate(A, 0.6 * cispi(0.5); digits = 30)
fig, ax = locationplot([L3, Lr, Li]; title = "center, root and interior point of 1 —1/3→ 3")
save(out("10_center_root_interior.png"), fig)
save(out("11_zoom_root.png"), certificatezoom(Lr; levels = 4))

# 5. the trapping disk of the Koebe certificate in the dynamical plane
step("trapping disk")
fig, ax = trappingdiskplot(koebedisk(L3.c, 3); halfwidth = 1.6)
save(out("12_trapping_disk_p3.png"), fig)

# 6. parameter rays coloured by working precision
step("rays")
fig = Figure(size = (760, 760))
ax = Axis(fig[1, 1]; aspect = DataAspect(), title = "parameter rays, coloured by working precision")
hyperbolicplot!(ax, -0.4 + 0.3im, 1.6; maxiter = 1000)
for θ in (1 // 7, 2 // 7, 1 // 3, 2 // 3, 9 // 31, 10 // 31, 1 // 6, 5 // 12, 1 // 4)
    parameterrayplot!(ax, θ; levels = 200, prec = 64)
end
limits!(ax, -2, 1.2, -1.3, 1.9)
Colorbar(fig[1, 2]; colormap = :plasma, limits = (6, 13), label = "log₂ working precision (bits)")
save(out("13_rays.png"), fig)

# 7. identify: an interior point, an exterior point and a Misiurewicz point
step("identify")
fig, ax, I = identifyplot(-0.12 + 0.75im)
save(out("14_identify_interior.png"), fig)
fig, ax, I = identifyplot(-0.75 + 0.1im)
save(out("15_identify_exterior.png"), fig)
fig, ax, I = identifyplot(complex(0.0, 1.0); halfwidth = 0.2)
save(out("16_identify_misiurewicz.png"), fig)

# 8. orbit portraits
step("portraits")
for (i, θ) in enumerate((1 // 7, 3 // 7, 9 // 31, 4 // 9))
    fig, ax, P = orbitportraitplot(θ)
    save(out("17_portrait_$(i).png"), fig)
end

# 9. an infinite address: the period-doubling cascade 1 → 2 → 4 → 8 → …, whose centers
# converge to the Feigenbaum point
step("address limit")
F = InfiniteAngledInternalAddress(k -> (2^(k - 1), 1 // 2))
fig, ax, Ls = addresslimitplot(F; terms = 7, halfwidth = 0.35)
save(out("18_feigenbaum.png"), fig)
step("done")
