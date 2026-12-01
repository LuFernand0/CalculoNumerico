using Plots
using Printf

include("metodos.jl")      
include("analise_erro.jl")

default(
    fontfamily = "Computer Modern",
    linewidth = 2,
    markersize = 4,
    grid = true,
    gridalpha = 0.3,
    dpi = 300
)

function gerar_graficos_trajetoria(e::Float64, sufixo::String, pasta::String)
    f_trap, _, _, t_trap, r_trap = trapezio_composto(0.0, 2.0 * π, 10, e)
    f_simp, _, _, t_simp, r_simp = simpson(0.0, 2.0 * π, 10, e)
    f_rk4,  t_rk4,  r_rk4,  _    = RK4(0.0, 1.0, 0.0, 12, e)

    t_ex = range(0.0, 1.0, length=200)
    sol_ex = solucao_exata.(t_ex, e)
    f_ex, r_ex = first.(sol_ex), last.(sol_ex)


    p1 = plot(t_ex, f_ex, label="Exata", color=:black, linestyle=:dash)
    scatter!(p1, t_trap, f_trap, label="Trapézio", markershape=:circle)
    scatter!(p1, t_simp[1:2:end], f_simp[1:2:end], label="Simpson", markershape=:diamond)
    scatter!(p1, t_rk4, f_rk4, label="RK4", markershape=:utriangle)
    xlabel!(p1, "Tempo t (anos)")
    ylabel!(p1, "Anomalia Verdadeira f (rad)")
    title!(p1, "f(t) × t (e = $e)")

    p2 = plot(t_ex, r_ex, label="Exata", color=:black, linestyle=:dash)
    scatter!(p2, t_trap, r_trap, label="Trapézio", markershape=:circle)
    scatter!(p2, t_simp[1:2:end], r_simp[1:2:end], label="Simpson", markershape=:diamond)
    scatter!(p2, t_rk4, r_rk4, label="RK4", markershape=:utriangle)
    xlabel!(p2, "Tempo t (anos)")
    ylabel!(p2, "Raio Orbital r (UA)")
    title!(p2, "r(t) × t (e = $e)")

    p3 = plot(r_ex .* cos.(f_ex), r_ex .* sin.(f_ex), label="Órbita Exata", color=:black, aspect_ratio=:equal)
    scatter!(p3, r_trap .* cos.(f_trap), r_trap .* sin.(f_trap), label="Trapézio", markershape=:circle)
    scatter!(p3, r_simp .* cos.(f_simp), r_simp .* sin.(f_simp), label="Simpson", markershape=:diamond)
    scatter!(p3, r_rk4 .* cos.(f_rk4), r_rk4 .* sin.(f_rk4), label="RK4", markershape=:utriangle)
    scatter!(p3, [0.0], [0.0], label="Sol", color=:orange, markersize=10, markershape=:star5)
    xlabel!(p3, "x (UA)")
    ylabel!(p3, "y (UA)")
    title!(p3, "Órbita Planetária r(f) (e = $e)")

    painel = plot(
        p1, p2, p3,
        layout = (1, 3),
        size = (1500, 450),
        plot_title = "Simulação Orbital (e = $e)",
        margin = 5Plots.mm
    )

    savefig(painel, "$(pasta)/painel_trajetoria_$(sufixo).png")
    return painel
end

function gerar_graficos_convergencia(ns::Vector{Int}, res, e::Float64, sufixo::String, pasta::String)
    p_f = plot(
        ns, res.err_f_trap,
        label = @sprintf("Trapézio (p = %.2f)", res.ordem_f_trap),
        xaxis = :log10, yaxis = :log10, markershape = :circle
    )
    plot!(p_f, ns, res.err_f_simp, label = @sprintf("Simpson (p = %.2f)", res.ordem_f_simp), markershape = :diamond)
    plot!(p_f, ns, res.err_f_rk4,  label = @sprintf("RK4 (p = %.2f)", res.ordem_f_rk4),  markershape = :utriangle)
    xlabel!(p_f, "Número de subdivisões (n)")
    ylabel!(p_f, "Erro Máximo |Δf| (rad)")
    title!(p_f, "Convergência de f(t)")

    p_r = plot(
        ns, res.err_r_trap,
        label = @sprintf("Trapézio (p = %.2f)", res.ordem_r_trap),
        xaxis = :log10, yaxis = :log10, markershape = :circle
    )
    plot!(p_r, ns, res.err_r_simp, label = @sprintf("Simpson (p = %.2f)", res.ordem_r_simp), markershape = :diamond)
    plot!(p_r, ns, res.err_r_rk4,  label = @sprintf("RK4 (p = %.2f)", res.ordem_r_rk4),  markershape = :utriangle)
    xlabel!(p_r, "Número de subdivisões (n)")
    ylabel!(p_r, "Erro Máximo |Δr| (UA)")
    title!(p_r, "Convergência de r(t)")


    painel = plot(
        p_f, p_r,
        layout = (1, 2),
        size = (1200, 480),
        plot_title = "Análise de Convergência Global (e = $e)",
        margin = 5Plots.mm
    )

    savefig(painel, "$(pasta)/painel_convergencia_$(sufixo).png")
    return painel
end

function gerar_gif_orbita(e::Float64, sufixo::String, pasta::String; n_frames::Int = 120)
    # Calcula a órbita com passo uniforme no tempo (RK4) para que a velocidade visual seja fiel à física!
    f_rk4, t_rk4, r_rk4, _ = RK4(0.0, 1.0, 0.0, n_frames, e)

    x = r_rk4 .* cos.(f_rk4)
    y = r_rk4 .* sin.(f_rk4)

    # Limites fixos dos eixos para a câmera não tremer durante a animação
    limite = (1.0 + e) * 1.15

    anim = @animate for i in 1:length(t_rk4)
        # 1. Desenha a elipse completa pontilhada ao fundo
        p = plot(
            x, y,
            label = "Órbita (e = $e)",
            color = :gray, linestyle = :dash, linewidth = 1.2,
            aspect_ratio = :equal,
            xlims = (-limite, limite),
            ylims = (-limite, limite),
            xlabel = "x (UA)",
            ylabel = "y (UA)",
            title = @sprintf("Movimento Kepleriano | t = %.2f anos", t_rk4[i]),
            size = (550, 500)
        )

        # 2. Linha do vetor raio (Sol -> Planeta) ilustrando a área varrida
        plot!(p, [0.0, x[i]], [0.0, y[i]], label = "", color = :dodgerblue, alpha = 0.4, linewidth = 1.5)

        # 3. Rastro recente do planeta (últimos 15 pontos)
        inicio_rastro = max(1, i - 15)
        plot!(p, x[inicio_rastro:i], y[inicio_rastro:i], label = "", color = :dodgerblue, linewidth = 2.5)

        # 4. Sol no foco (0, 0) e Planeta na posição atual
        scatter!(p, [0.0], [0.0], label = "Sol", color = :orange, markersize = 11, markershape = :star5)
        scatter!(p, [x[i]], [y[i]], label = "Planeta", color = :dodgerblue, markersize = 7)
    end

    caminho_gif = joinpath(pasta, "orbita_$(sufixo).gif")
    gif(anim, caminho_gif, fps = 30)
    return caminho_gif
end

