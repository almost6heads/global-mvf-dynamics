#
# ch3d_model.jl
#
# The three-mode Galerkin approximation (2) of the Cahn-Hilliard equation
# used in Section 2.1 of the paper: parameters, vector field, Jacobian,
# energy, equilibria, and the attracting box.
#
# The Cahn-Hilliard equation
#
#     u_t = -Δ( Δu + λ f(u) ),   f(u) = u - u^3,
#
# on Ω = (0,a) x (0,b) with homogeneous Neumann boundary conditions
# conserves the mass μ (the spatial average of u). We write
#
#     u = μ + α1 φ1 + α2 φ2 + α3 φ3,
#     φ1 = cos(πx/a),  φ2 = cos(πy/b),  φ3 = cos(πx/a) cos(πy/b),
#
# with -Δφk = κk φk, κ1 = (π/a)^2, κ2 = (π/b)^2, κ3 = κ1 + κ2. Projecting
# onto span{φ1, φ2, φ3} and using f(μ+v) = f(μ) + f'(μ) v - 3μ v^2 - v^3
# gives, with f'(μ) = 1 - 3μ^2,
#
#     α1' = κ1 [ (λ f'(μ) - κ1) α1 - λ ( 3μ α2 α3
#                + 3/4 α1^3 + 3/2 α1 α2^2 + 9/8 α1 α3^2 ) ]
#     α2' = κ2 [ (λ f'(μ) - κ2) α2 - λ ( 3μ α1 α3
#                + 3/4 α2^3 + 3/2 α1^2 α2 + 9/8 α2 α3^2 ) ]
#     α3' = κ3 [ (λ f'(μ) - κ3) α3 - λ ( 6μ α1 α2
#                + 9/16 α3^3 + 9/4 α1^2 α3 + 9/4 α2^2 α3 ) ]
#
# The formula was checked against numerical quadrature of the
# projections to about 1e-11, also for μ ≠ 0.
#
# The paper uses a = 1, b = 0.9, μ = 0.1, λ = 36.
#

using LinearAlgebra
using Printf

"""
    CHParams(; lambda=36.0, mu=0.1, a=1.0, b=0.9)

Parameters of the Galerkin system. The defaults are the values used in
the paper.
"""
struct CHParams
    lambda::Float64
    mu::Float64
    a::Float64
    b::Float64
end

CHParams(; lambda=36.0, mu=0.1, a=1.0, b=0.9) = CHParams(lambda, mu, a, b)

"""
    ch_kappas(p::CHParams)

Eigenvalues `(κ1, κ2, κ3)` of `-Δ` with Neumann boundary conditions
for the three modes.
"""
function ch_kappas(p::CHParams)
    k1 = (pi / p.a)^2
    k2 = (pi / p.b)^2
    return (k1, k2, k1 + k2)
end

"""
    ch3d_vf(z, p::CHParams)

The Galerkin vector field at `z = [α1, α2, α3]`.
"""
function ch3d_vf(z::AbstractVector{<:Real}, p::CHParams)
    a1, a2, a3 = z
    k1, k2, k3 = ch_kappas(p)
    lam = p.lambda
    mu  = p.mu
    fp  = 1.0 - 3.0 * mu^2
    y1 = k1 * ((lam*fp - k1)*a1 - lam*(3.0*mu*a2*a3 + 0.75*a1^3 +
                                       1.5*a1*a2^2 + 1.125*a1*a3^2))
    y2 = k2 * ((lam*fp - k2)*a2 - lam*(3.0*mu*a1*a3 + 0.75*a2^3 +
                                       1.5*a1^2*a2 + 1.125*a2*a3^2))
    y3 = k3 * ((lam*fp - k3)*a3 - lam*(6.0*mu*a1*a2 + 0.5625*a3^3 +
                                       2.25*a1^2*a3 + 2.25*a2^2*a3))
    return [y1, y2, y3]
end

"""
    ch3d_jacobian(z, p::CHParams)

Jacobian matrix of `ch3d_vf` at `z`.
"""
function ch3d_jacobian(z::AbstractVector{<:Real}, p::CHParams)
    a1, a2, a3 = z
    k1, k2, k3 = ch_kappas(p)
    lam = p.lambda
    mu  = p.mu
    fp  = 1.0 - 3.0 * mu^2
    J = zeros(3, 3)
    J[1,1] = k1 * (lam*fp - k1 - lam*(2.25*a1^2 + 1.5*a2^2 + 1.125*a3^2))
    J[1,2] = -k1 * lam * (3.0*mu*a3 + 3.0*a1*a2)
    J[1,3] = -k1 * lam * (3.0*mu*a2 + 2.25*a1*a3)
    J[2,1] = -k2 * lam * (3.0*mu*a3 + 3.0*a1*a2)
    J[2,2] = k2 * (lam*fp - k2 - lam*(2.25*a2^2 + 1.5*a1^2 + 1.125*a3^2))
    J[2,3] = -k2 * lam * (3.0*mu*a1 + 2.25*a2*a3)
    J[3,1] = -k3 * lam * (6.0*mu*a2 + 4.5*a1*a3)
    J[3,2] = -k3 * lam * (6.0*mu*a1 + 4.5*a2*a3)
    J[3,3] = k3 * (lam*fp - k3 - lam*(1.6875*a3^2 + 2.25*a1^2 + 2.25*a2^2))
    return J
end

"""
    ch3d_energy(z, p::CHParams)

Projected free energy, up to a positive factor and an additive constant.
The system is the weighted gradient flow `αk' = -(κk/wk) ∂E/∂αk` with
`w = (1/2, 1/2, 1/4)`, so `E` decreases strictly along nonconstant
solutions, and there are no periodic orbits. Used to sort equilibria.
"""
function ch3d_energy(z::AbstractVector{<:Real}, p::CHParams)
    a1, a2, a3 = z
    k1, k2, k3 = ch_kappas(p)
    lam = p.lambda
    mu  = p.mu
    fp  = 1.0 - 3.0 * mu^2
    # Spatial averages of v^2, v^3, v^4 for v = u - μ
    m2 = a1^2/2 + a2^2/2 + a3^2/4
    m3 = 1.5 * a1 * a2 * a3
    m4 = 3/8*a1^4 + 3/8*a2^4 + 9/64*a3^4 + 3/2*a1^2*a2^2 +
         9/8*a1^2*a3^2 + 9/8*a2^2*a3^2
    grad = k1*a1^2/2 + k2*a2^2/2 + k3*a3^2/4
    pot = -(fp*m2/2 - mu*m3 - m4/4)
    return grad/2 + lam*pot
end

"""
    ch3d_equilibria(p; R=(2.0, 2.0, 2.2), ngrid=35, tol=1e-12)

All equilibria found by Newton's method started from an `ngrid^3` grid
in the box `[-R1,R1] x [-R2,R2] x [-R3,R3]`, sorted by energy. Returns
a vector of named tuples `(x, index, eigs)`, where `index` is the
number of eigenvalues with positive real part (the Morse index).
The default grid is fine enough to find all 15 equilibria for the paper
parameters (checked against coarser and finer grids).
"""
function ch3d_equilibria(p::CHParams; R=(2.0, 2.0, 2.2), ngrid::Int=35,
                         tol::Float64=1e-12)
    #
    # Find the equilibria by Newton's method
    #

    sols = Vector{Vector{Float64}}()
    g = range(-1.0, 1.0; length=ngrid)
    for s1 in g, s2 in g, s3 in g
        x = [s1 * R[1], s2 * R[2], s3 * R[3]]
        ok = false
        for _ in 1:100
            F = ch3d_vf(x, p)
            J = ch3d_jacobian(x, p)
            dx = try
                J \ F
            catch
                break
            end
            x = x - dx
            if norm(dx) < tol
                ok = true
                break
            end
            norm(x) > 10.0 && break
        end
        if ok && norm(ch3d_vf(x, p)) < 1e-8
            if all(norm(x - y) > 1e-6 for y in sols)
                push!(sols, x)
            end
        end
    end

    # Compute the Morse indices, and sort by energy

    res = map(sols) do x
        ev = eigvals(ch3d_jacobian(x, p))
        (x=x, index=count(e -> real(e) > 0, ev), eigs=ev)
    end
    sort!(res; by=r -> (ch3d_energy(r.x, p)))
    return res
end

"""
    print_equilibria(io, eqs, p)

Print the equilibria with coordinates, Morse index, energy, and the
smallest modulus of the real parts of the eigenvalues (hyperbolicity).
"""
function print_equilibria(io::IO, eqs, p::CHParams)
    @printf(io, "%4s  %10s %10s %10s  %5s  %12s  %8s\n", "#", "alpha1",
            "alpha2", "alpha3", "index", "energy", "min|Re|")
    for (k, e) in enumerate(eqs)
        @printf(io, "%4d  %10.6f %10.6f %10.6f  %5d  %12.6f  %8.2f\n", k,
                e.x..., e.index, ch3d_energy(e.x, p),
                minimum(abs.(real.(e.eigs))))
    end
end

"""
    ch3d_box(p::CHParams; margin=1.15)

Half side lengths `R` of the attracting box used in the paper.

On the face `αk = Rk` the k-th component of the vector field equals
`κk Rk (λ f'(μ) - κk - λ ck Rk^2) - κk λ (cross + Rk q)`, where
`c = (3/4, 3/4, 9/16)`, `q ≥ 0` collects the two remaining cubic terms,
and `cross` is `3μ α2 α3`, `3μ α1 α3`, or `6μ α1 α2`, respectively. By the
arithmetic-geometric mean inequality `|cross| ≤ Rk q` as soon as
`R1, R2 ≥ 2|μ|/√3` and `R3 ≥ 4|μ|/3`. Then the flow points strictly
inward if `Rk^2 > (f'(μ) - κk/λ) / ck`, and the same holds on the
opposite faces. We multiply the square root of this bound by `margin`,
add 0.05, and enforce the lower bounds. For the paper parameters this
gives R ≈ (1.158, 1.105, 0.967).
"""
function ch3d_box(p::CHParams; margin::Float64=1.15)
    k = ch_kappas(p)
    c = (0.75, 0.75, 0.5625)
    fp = 1.0 - 3.0 * p.mu^2
    lower = (2 / sqrt(3), 2 / sqrt(3), 4 / 3) .* abs(p.mu)
    return Tuple(max(margin * sqrt(max(fp - k[m] / p.lambda, 0.0) / c[m]) + 0.05,
                     1.05 * lower[m]) for m in 1:3)
end

"""
    check_box_inflow(p, R; n=81)

Sample the six faces of the box on an `n x n` grid and return the largest
outward normal component of the vector field. A negative value means
strict inflow at all sample points (a numerical check of `ch3d_box`).
"""
function check_box_inflow(p::CHParams, R; n::Int=81)
    worst = -Inf
    g = range(-1.0, 1.0; length=n)
    for m in 1:3, s in (-1.0, 1.0)
        o = setdiff(1:3, m)
        for t1 in g, t2 in g
            z = zeros(3)
            z[m] = s * R[m]
            z[o[1]] = t1 * R[o[1]]
            z[o[2]] = t2 * R[o[2]]
            worst = max(worst, s * ch3d_vf(z, p)[m])
        end
    end
    return worst
end
