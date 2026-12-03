using Pkg
if dirname(Pkg.project().path) != @__DIR__
    Pkg.activate(@__DIR__)
end

using CFDAirfoils
using Test

const DATA = joinpath(pkgdir(CFDAirfoils), "data")

@testset "CFDAirfoils.jl" begin
    @testset "naca4" begin
        c = naca4("0012"; n = 80)
        @test length(c) == 161
        @test all(isapprox.(c[1], (1.0, 0.0); atol = 1e-12))
        @test all(isapprox.(c[end], c[1]; atol = 1e-12))
        @test minimum(first.(c)) ≈ 0 atol = 1e-12            # LE at x/c = 0
        @test signed_area(c) > 0                              # upper surface first
        @test isempty(self_intersections(c))
        ys = last.(c)
        @test maximum(ys) ≈ 0.06 atol = 0.001
        @test minimum(ys) ≈ -maximum(ys)
        # cambered profile: the camber line lies above the chord
        c4 = naca4("4412")
        @test signed_area(c4) > 0
        @test isempty(self_intersections(c4))
        @test maximum(last.(c4)) > -minimum(last.(c4))
    end

    @testset "self_intersections" begin
        square = [(0.0, 0.0), (1.0, 0.0), (1.0, 1.0), (0.0, 1.0), (0.0, 0.0)]
        @test signed_area(square) ≈ 1
        @test isempty(self_intersections(square))
        bowtie = [(0.0, 0.0), (1.0, 1.0), (1.0, 0.0), (0.0, 1.0), (0.0, 0.0)]
        @test !isempty(self_intersections(bowtie))
    end

    @testset "dat and svg files" begin
        mktempdir() do dir
            dat, svg = export_naca4("0012"; outdir = dir)
            @test basename(dat) == "NACA0012.dat" && basename(svg) == "NACA0012.svg"
            coords = naca4("0012")
            back = read_dat(dat)
            @test length(back) == length(coords)
            @test all(isapprox.(first.(back), first.(coords); atol = 1e-10))
            @test all(isapprox.(last.(back), last.(coords); atol = 1e-10))
            text = read(svg, String)
            @test occursin("Airfoil: NACA0012.dat", text)
            @test occursin("161 points", text)
            # a header line, as in many published .dat files, is skipped
            file = joinpath(dir, "with_header.dat")
            write(file, "NACA 0012\n" * read(dat, String))
            @test read_dat(file) == back
        end
        # the stored validation profile is the one naca4 generates
        stored = read_dat(joinpath(DATA, "NACA0012.dat"))
        @test length(stored) == 161
        @test all(isapprox.(first.(stored), first.(naca4("0012")); atol = 1e-10))
    end
end
