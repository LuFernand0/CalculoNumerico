integrando(f, e) = 1 / (1 + e * cos(f))^2
calcular_r(f, e; a = 1.0) = a * (1 - e^2) / (1 + e * cos(f))
edo_kepler(f, C, e) = C * (1 + e * cos(f))^2

function trapezio_composto(
    fa::Float64,
    fb::Float64,
    n::Int,
    e::Float64
)::Tuple{Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{Float64}}
    n >= 1 || throw(ArgumentError("n deve ser >= 1, recebido: $n"))

    C::Float64 = 2.0 * π * (1.0 - e^2)^(-3/2)
    h::Float64 = (fb - fa) / n

    vec_f = Vector{Float64}(undef, n + 1)
    vec_g = Vector{Float64}(undef, n + 1)
    vec_dt = zeros(Float64, n + 1)
    vec_t = zeros(Float64, n + 1)
    vec_r = Vector{Float64}(undef, n + 1)

    g_inicial::Float64 = integrando(fa, e)
    vec_f[1] = fa
    vec_g[1] = g_inicial
    vec_r[1] = calcular_r(fa, e)

    soma::Float64 = 0.0

    for i in 1:n
        f_atual::Float64 = (i == n) ? fb : (fa + i * h)
        g_atual::Float64 = (i == n) ? integrando(fb, e) : integrando(f_atual, e)

        aprox::Float64 = (h / 2.0) * (g_inicial + 2.0 * soma + g_atual)
        t_atual::Float64 = aprox / C

        vec_f[i + 1] = f_atual
        vec_g[i + 1] = g_atual
        vec_dt[i + 1] = t_atual - vec_t[i]
        vec_t[i + 1] = t_atual
        vec_r[i + 1] = calcular_r(f_atual, e)

        if i < n
            soma += g_atual
        end
    end

    return vec_f, vec_g, vec_dt, vec_t, vec_r
end

function simpson(
    fa::Float64,
    fb::Float64,
    n::Int,
    e::Float64
)::Tuple{Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{Float64}}
    (iseven(n) && n >= 2) || throw(ArgumentError("n deve ser >= 2 e par, recebido: $n"))

    C::Float64 = 2.0 * π * (1.0 - e^2)^(-3/2)
    h::Float64 = (fb - fa) / n

    soma_impar::Float64 = 0.0
    soma_par::Float64 = 0.0

    vec_f = Vector{Float64}(undef, n + 1)
    vec_g = Vector{Float64}(undef, n + 1)
    vec_dt = zeros(Float64, n + 1)
    vec_t = zeros(Float64, n + 1)
    vec_r = Vector{Float64}(undef, n + 1)

    g_inicial = integrando(fa, e)
    vec_f[1] = fa
    vec_g[1] = g_inicial
    vec_r[1] = calcular_r(fa, e)

    for i in 1:n
        f_atual::Float64 = (i == n) ? fb : (fa + i * h)
        g_atual::Float64 = (i == n) ? integrando(fb, e) : integrando(f_atual, e)

        vec_f[i + 1] = f_atual
        vec_g[i + 1] = g_atual
        vec_r[i + 1] = calcular_r(f_atual, e)

        if isodd(i)
            soma_impar += g_atual
        else
            aprox::Float64 = (h / 3.0) * (g_inicial + 4.0 * soma_impar + 2.0 * soma_par + g_atual)
            t_atual::Float64 = aprox / C
            vec_t[i + 1] = t_atual
            vec_dt[i + 1] = t_atual - vec_t[i - 1]

            if i < (n - 1)
                soma_par += g_atual
            end
        end
    end

    return vec_f, vec_g, vec_dt, vec_t, vec_r
end

function RK4(
    t_inicial::Float64,
    t_final::Float64,
    f_inicial::Float64,
    n::Int,
    e::Float64
)::Tuple{Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{NTuple{4, Float64}}}

    n >= 1 || throw(ArgumentError("n deve ser >= 1, recebido: $n"))

    C::Float64 = 2.0 * π * (1.0 - e^2)^(-3/2)
    h = (t_final - t_inicial) / n
    
    vec_f = Vector{Float64}(undef, n + 1)
    vec_t = zeros(Float64, n + 1)
    vec_r = Vector{Float64}(undef, n + 1)
    ks = Vector{NTuple{4, Float64}}(undef, n)
    
    vec_f[1] = f_inicial
    vec_t[1] = t_inicial
    vec_r[1] = calcular_r(f_inicial, e)
    
    
    for i in 1:n
        f_atual::Float64 = vec_f[i]
        t_atual::Float64 = vec_t[i]
        
        k1::Float64 = edo_kepler(f_atual, C, e)
        k2::Float64 = edo_kepler(f_atual + (h / 2) * k1, C, e)
        k3::Float64 = edo_kepler(f_atual + (h / 2) * k2, C, e)
        k4::Float64 = edo_kepler(f_atual + h * k3, C, e)
        
        ks[i] = (k1, k2, k3, k4)
        
        f_proximo = f_atual + (h / 6) * (k1 + 2 * k2 + 2 * k3 + k4)
        t_proximo = (i == n) ? t_final : (t_atual + h)
        
        vec_f[i + 1] = f_proximo
        vec_t[i + 1] = t_proximo
        vec_r[i + 1] = calcular_r(f_proximo, e)
    end

    return vec_f, vec_t, vec_r, ks
end

RK4(0.0, 1.0, 0.0, 12, 0.0167)