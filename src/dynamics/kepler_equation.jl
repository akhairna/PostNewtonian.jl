using NonlinearSolve
import NonlinearSolve as NLS

function kepler_initial_guess(_𝑙::Real, 𝑒̄ₜ::Real)
    0 < 𝑒̄ₜ < 1 || throw(DomainError(e, "eccentricity must be in the range (0, 1)"))
    # 𝑙 must be in the range [-pi, pi], see 𝑙arkley (1995), page 2.
    𝑙 = rem2pi(_𝑙, RoundNearest)
    T = float(promote_type(typeof(𝑙), typeof(𝑒̄ₜ)))
    if iszero(𝑙) || iszero(𝑒̄ₜ)
        return T(𝑙)
    end

    # equation (20)
    α = (3π^2 + 1.6π * (π - abs(𝑙)) / (1 + 𝑒̄ₜ)) / (π^2 - 6)
    # equation (5)
    d = 3(1 - 𝑒̄ₜ) + α * 𝑒̄ₜ
    # equation (9)
    q = 2α * d * (1 - 𝑒̄ₜ) - 𝑙^2
    # equation (10)
    r = 3α * d * (d - 1 + 𝑒̄ₜ) * 𝑙 + 𝑙^3
    # equation (14)
    w = cbrt(abs2(abs(r) + sqrt(q^3 + r^2)))
    # equation (15)
    𝑢1 = (2r * w / @evalpoly(w, q^2, q, 1) + 𝑙) / d
    # equation (26) & equation (27)
    f2, f3 = 𝑒̄ₜ .* sincos(𝑢1)
    # equation (21)
    f0 = 𝑢1 - f2 - 𝑙
    # equation (25)
    f1 = 1 - f3
    # equation (22)
    δ3 = -f0 / (f1 - f0 * f2 / (2 * f1))
    # equation (23)
    δ4 = -f0 / @evalpoly(δ3, f1, f2 / 2, f3 / 6)
    # equations (24) and (28)
    δ5 = -f0 / @evalpoly(δ4, f1, f2 / 2, f3 / 6, - f2 / 24)
    return 𝑢1 + δ5 # equation 29
end

function mean_anomaly_to_eccentric_anomaly(𝑢, 𝑒̄ₜ)
    𝑢 - 𝑒̄ₜ * sin(𝑢)
end

function kepler_equation(𝑢, 𝑝)
    𝑙, 𝑒̄ₜ = 𝑝
    return 𝑙 - mean_anomaly_to_eccentric_anomaly(𝑢, 𝑒̄ₜ)
end

function kepler_solver(𝑙, 𝑒̄ₜ)
    𝑢₀ = kepler_initial_guess(𝑙, 𝑒̄ₜ)
    𝑝 = 𝑙, 𝑒̄ₜ
    prob = NonlinearProblem(kepler_equation, 𝑢₀, 𝑝)
    sol = NLS.solve(prob)
    return sol.u
end
