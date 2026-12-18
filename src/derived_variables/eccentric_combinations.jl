"""
    ξ(pnsystem)

"""
ξ(s::VecOrPNSystem) = ξ(M(s), 𝑛̄(s))
ξ(M, 𝑛̄) = M * 𝑛̄

"""
    𝑗(pnsystem)

Dimensionless angular momentum variable 𝑗.
"""
𝑗(s::VecOrPNSystem) = 𝑗(ξ(s), 𝑒̄ₜ(s))
𝑗(ξ, 𝑒̄ₜ) = (1 - 𝑒̄ₜ^2)^(1//2) / ξ^(1//3)

"""
eccentricity_enhancement
"""
𝑓(s::VecOrPNSystem) = 𝑓(𝑒̄ₜ(s))
𝑓(𝑒̄ₜ) = (1 + (73/24)𝑒̄ₜ^2 + (37/96)𝑒̄ₜ^4) * (1 - 𝑒̄ₜ^2)^(-7//2)

"""
𝑓ₜ
"""
𝑓ₜ(s::VecOrPNSystem) = 𝑓ₜ(ξ(s), ν(s), 𝑒̄ₜ(s))
𝑓ₜ(ξ, ν, 𝑒̄ₜ) = - ξ^(4//3)/(8 * (1 - 𝑒̄ₜ^2)^2) * (1 - 3ν) * ν * 𝑒̄ₜ^2

"""
𝑔ₜ
"""
𝑔ₜ(s::VecOrPNSystem) = 𝑔ₜ(ξ(s), ν(s), 𝑒̄ₜ(s))
𝑔ₜ(ξ, ν, 𝑒̄ₜ) = - 3*ξ^(4//3)/(32 * (1 - 𝑒̄ₜ^2)^2) * ν^2 * 𝑒̄ₜ^2

"""
    ar(pnsystem) : add higher order terms.

Dimensionless angular momentum variable 𝑗.
"""
𝑎ᵣ(s::VecOrPNSystem) = 𝑎ᵣ(M(s), 𝑛̄(s))
𝑎ᵣ(M, 𝑛̄) = (M / 𝑛̄^2)^(1//3)

"""
angular eccentricity
"""
𝑒ᵩ(s::VecOrPNSystem) = 𝑒ᵩ(ξ(s), 𝑒̄ₜ(s), ν(s))
𝑒ᵩ(ξ, 𝑒̄ₜ, ν) = 𝑒̄ₜ * (1 + ξ^(2//3) * (4 - ν) + ξ^(4//3)/(96*(1 - 𝑒̄ₜ^2)^(3//2)) * ((-(1152 - 656ν + 41ν^2) * 𝑒̄ₜ^2 + 1968 - 1088ν - 4ν^2) * √(1 - 𝑒̄ₜ^2) + (720 - 288ν) * (1 - 𝑒̄ₜ^2)))

"""
true anomaly
"""
𝑣(𝑒ᵩ, 𝑢) = 2 * atan(((1 - 𝑒ᵩ)/(1 + 𝑒ᵩ))^(1//2) * tan(𝑢/2))


"""
eccentric_anomaly_to_mean_anomaly or kepler_equation
"""
function kepler_equation(𝑢, 𝑒̄ₜ, ξ, ν)
    𝑒ᵩ_val = 𝑒ᵩ(ξ, 𝑒̄ₜ, ν)
    𝑓ₜ_val = 𝑓ₜ(ξ, ν, 𝑒̄ₜ)
    𝑔ₜ_val = 𝑔ₜ(ξ, ν, 𝑒̄ₜ)
    𝑣_val = 𝑣(𝑒ᵩ_val, 𝑢)

    return 𝑢 - 𝑒̄ₜ * sin(𝑢) + 𝑓ₜ_val * sin(𝑣_val) + 𝑔ₜ_val * (𝑣_val - 𝑢)
end

# """
#     χ(pnsystem)

# Averaged angle 𝜆 of the pnsystem.
# """
# function χ(::T) where {T<:PNSystem}
#     return (1 - 𝑒̄ₜ) * cos(𝑢)
# end