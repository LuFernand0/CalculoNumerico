using Printf
using DelimitedFiles

include("metodos.jl")        
include("analise_erro.jl")   
include("visualizacao.jl") 


function salvar_csv(caminho::String, cabecalho::Vector{String}, colunas...)
    dados = hcat(colunas...)
    open(caminho, "w") do io

        write(io, '\ufeff')
        println(io, join(cabecalho, ";"))
        
        for i in axes(dados, 1)
            linha = [
                x isa AbstractFloat ? replace(string(x), '.' => ',') : string(x)
                for x in dados[i, :]
            ]
            println(io, join(linha, ";"))
        end
    end
end


function executar_cenario(e::Float64, ns::Vector{Int}, sufixo::String, pasta_saida::String)
    println("\n" * "█"^85)
    @printf(" CENÁRIO ORBITAL: %-15s | EXCENTRICIDADE e = %.4f\n", uppercase(sufixo), e)
    println("█"^85)

    
    f_trap, _, _, t_trap, r_trap = trapezio_composto(0.0, 2.0 * π, 10, e)
    _, _, _, t_simp, r_simp = simpson(0.0, 2.0 * π, 10, e)
    f_rk4,  t_rk4,  r_rk4,  _    = RK4(0.0, 1.0, 0.0, 12, e)

    println("\n>>> Tabela 1: Método Runge-Kutta 4ª Ordem (h = 1/12, n = 12)")
    @printf("%-10s | %-15s | %-15s\n", "t (anos)", "f(t) (rad)", "r(t) (UA)")
    println("-"^46)
    for i in eachindex(t_rk4)
        @printf("%-10.4f | %-15.8f | %-15.8f\n", t_rk4[i], f_rk4[i], r_rk4[i])
    end


    println("\n>>> Tabela 2: Integração Numérica (Δf = π/5, n = 10)")
    @printf("%-12s | %-14s | %-14s | %-14s | %-12s\n",
            "f (rad)", "t_trap (anos)", "t_simp (anos)", "r(f) (UA)", "|t_trap - t_simp|")
    println("-"^78)
    for i in 1:11
        if isodd(i) 
            @printf("%-12.6f | %-14.8f | %-14.8f | %-14.8f | %-12.3e\n",
                    f_trap[i], t_trap[i], t_simp[i], r_trap[i], abs(t_trap[i] - t_simp[i]))
        else       
            @printf("%-12.6f | %-14.8f | %-14s | %-14.8f | %-12s\n",
                    f_trap[i], t_trap[i], "---", r_trap[i], "---")
        end
    end

    col_simp = [isodd(i) ? t_simp[i] : "" for i in 1:11]

    salvar_csv(
        joinpath(pasta_saida, "trajetoria_rk4_$(sufixo).csv"),
        ["t_anos", "f_rad", "r_ua"],
        t_rk4, f_rk4, r_rk4
    )

    salvar_csv(
        joinpath(pasta_saida, "trajetoria_int_$(sufixo).csv"),
        ["f_rad", "t_trap_anos", "t_simp_anos", "r_ua"],
        f_trap, t_trap, col_simp, r_trap
    )

    res = analisar_erro(ns, e)

    salvar_csv(
        joinpath(pasta_saida, "convergencia_$(sufixo).csv"),
        ["n", "err_f_trap", "err_f_simp", "err_f_rk4", "err_r_trap", "err_r_simp", "err_r_rk4"],
        ns, res.err_f_trap, res.err_f_simp, res.err_f_rk4, res.err_r_trap, res.err_r_simp, res.err_r_rk4
    )

    salvar_csv(
        joinpath(pasta_saida, "ordens_convergencia_$(sufixo).csv"),
        ["metodo", "inclinacao_f", "inclinacao_r", "ordem_teorica"],
        ["Trapezio", "Simpson", "RK4"],
        [res.ordem_f_trap, res.ordem_f_simp, res.ordem_f_rk4],
        [res.ordem_r_trap, res.ordem_r_simp, res.ordem_r_rk4],
        [2, 4, 4]
    )

    gerar_graficos_trajetoria(e, sufixo, pasta_saida)
    gerar_graficos_convergencia(ns, res, e, sufixo, pasta_saida)
    gerar_gif_orbita(e, sufixo, pasta_saida)


    println("\n✔ Concluído! Todos os CSVs e gráficos de '$(sufixo)' foram salvos em '$(pasta_saida)/'.")
end


function main()
    pasta_saida = "resultados"
    mkpath(pasta_saida)

    ns = collect(10:10:200)

    cenarios = [
        (e = 0.0167, sufixo = "terra"),
        (e = 0.4,    sufixo = "ficticio")
    ]

    for c in cenarios
        executar_cenario(c.e, ns, c.sufixo, pasta_saida)
    end

    println("\n" * "="^85)
    println(" EXECUÇÃO FINALIZADA COM SUCESSO! Verifique a pasta '$(pasta_saida)/'.")
    println("="^85)
end

main()
