using Statistics

include("metodos.jl")

function solucao_exata(t::Float64, e::Float64; a::Float64 = 1.0)
    M = 2.0 * π * t

    E = M
    for _ in 1:50
        delta = (E - e * sin(E) - M) / (1.0 - e * cos(E))
        E -= delta
        abs(delta) < 1e-15 && break
    end

    voltas = floor((E + π) / (2.0 * π))
    f_exato = 2.0 * atan(sqrt((1.0 + e) / (1.0 - e)) * tan(E / 2.0)) + 2.0 * π * voltas

    r_exato = calcular_r(f_exato, e; a = a)
    return f_exato, r_exato
end

function RK4_sync(vec_t::Vector{Float64}, f_inicial::Float64, e::Float64)
    n = length(vec_t) - 1
    C::Float64 = 2.0 * π * (1.0 - e^2)^(-3/2)

    vec_f = Vector{Float64}(undef, n + 1)
    vec_r = Vector{Float64}(undef, n + 1)

    vec_f[1] = f_inicial
    vec_r[1] = calcular_r(f_inicial, e)

    for i in 1:n
        f_atual = vec_f[i]
        h = vec_t[i + 1] - vec_t[i]

        k1 = edo_kepler(f_atual, C, e)
        k2 = edo_kepler(f_atual + (h / 2.0) * k1, C, e)
        k3 = edo_kepler(f_atual + (h / 2.0) * k2, C, e)
        k4 = edo_kepler(f_atual + h * k3, C, e)

        f_proximo = f_atual + (h / 6.0) * (k1 + 2.0 * k2 + 2.0 * k3 + k4)

        vec_f[i + 1] = f_proximo
        vec_r[i + 1] = calcular_r(f_proximo, e)
    end

    return vec_f, vec_t, vec_r
end


function analisar_erro(ns::Vector{Int}, e::Float64)::NamedTuple
    N = length(ns)
    
    err_f_trap, err_f_simp, err_f_rk4, err_r_trap, err_r_simp, err_r_rk4  = [zeros(N) for _ in 1:6]
    
    avaliar_exata(tempos, e) = (sol = solucao_exata.(tempos, e); (first.(sol), last.(sol)))
    
    erro_angular(f_num, f_exato) = maximum(abs.(rem2pi.(f_num .- f_exato, RoundNearest)))
    erro_radial(r_num, r_exato) = maximum(abs.(r_num .- r_exato))
    
    ordem_convergencia(ns, errs) = cov(log10.(ns), log10.(errs)) / var(log10.(ns))
    
    for (i, n) in enumerate(ns)
        f_trap, _, _, t_trap, r_trap = trapezio_composto(0.0, 2.0 * π, n, e)
        f_simp, _, _, t_simp, r_simp = simpson(0.0, 2.0 * π, n, e)

        idx = 1:2:(n + 1)
        t_comum_trap = t_trap[idx]
        t_comum_simp = t_simp[idx]
        
        f_rk4, t_rk4, r_rk4 = RK4_sync(t_comum_simp, 0.0, e)
        
        t_comum_rk4 = t_rk4

        f_exato_trap, r_exato_trap = avaliar_exata(t_comum_trap, e)
        f_exato_simp, r_exato_simp = avaliar_exata(t_comum_simp, e)
        f_exato_rk4,  r_exato_rk4  = avaliar_exata(t_comum_rk4, e)

        err_f_trap[i] = erro_angular(f_trap[idx], f_exato_trap)
        err_f_simp[i] = erro_angular(f_simp[idx], f_exato_simp)
        err_f_rk4[i]  = erro_angular(f_rk4, f_exato_rk4)

        err_r_trap[i] = erro_radial(r_trap[idx], r_exato_trap)
        err_r_simp[i] = erro_radial(r_simp[idx], r_exato_simp)
        err_r_rk4[i]  = erro_radial(r_rk4, r_exato_rk4)

    end

    ordem_f_trap = ordem_convergencia(ns, err_f_trap)
    ordem_f_simp = ordem_convergencia(ns, err_f_simp)
    ordem_f_rk4  = ordem_convergencia(ns, err_f_rk4)

    ordem_r_trap = ordem_convergencia(ns, err_r_trap)
    ordem_r_simp = ordem_convergencia(ns, err_r_simp)
    ordem_r_rk4  = ordem_convergencia(ns, err_r_rk4)

    return (;
        err_f_trap, err_f_simp, err_f_rk4,
        err_r_trap, err_r_simp, err_r_rk4,
        ordem_f_trap, ordem_f_simp, ordem_f_rk4,
        ordem_r_trap, ordem_r_simp, ordem_r_rk4
    )
end

