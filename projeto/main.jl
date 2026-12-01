using Printf
using DelimitedFiles

# ==============================================================================
# 1. IMPORTAÇÃO DOS MÓDULOS DO PROJETO
# ==============================================================================
include("metodos.jl")        # trapezio_composto, simpson, RK4, solucao_exata
include("analise_erro.jl")   # analisar_erro
include("visualizacao.jl") # plotar_painel_trajetoria, plotar_painel_convergencia

# ==============================================================================
# 2. FUNÇÃO AUXILIAR PARA EXPORTAÇÃO EM CSV (PADRÃO EXCEL PT-BR)
# ==============================================================================
function salvar_csv(caminho::String, cabecalho::Vector{String}, colunas...)
    dados = hcat(colunas...)
    open(caminho, "w") do io
        # UTF-8 BOM garante que o Excel reconheça acentos no cabeçalho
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



# ==============================================================================
# 3. ORQUESTRADOR DE EXECUÇÃO POR CENÁRIO ORBITAL
# ==============================================================================
function executar_cenario(e::Float64, ns::Vector{Int}, sufixo::String, pasta_saida::String)
    println("\n" * "█"^85)
    @printf(" CENÁRIO ORBITAL: %-15s | EXCENTRICIDADE e = %.4f\n", uppercase(sufixo), e)
    println("█"^85)

    # --------------------------------------------------------------------------
    # A) Simulações do Roteiro Base (Δf = π/5 -> n = 10 | h = 1/12 -> n = 12)
    # --------------------------------------------------------------------------
    f_trap, _, _, t_trap, r_trap = trapezio_composto(0.0, 2.0 * π, 10, e)
    f_simp, _, _, t_simp, r_simp = simpson(0.0, 2.0 * π, 10, e)
    f_rk4,  t_rk4,  r_rk4,  _    = RK4(0.0, 1.0, 0.0, 12, e)

    # Tabela 1: Runge-Kutta de 4ª Ordem (h = 1/12)
    println("\n>>> Tabela 1: Método Runge-Kutta 4ª Ordem (h = 1/12, n = 12)")
    @printf("%-10s | %-15s | %-15s\n", "t (anos)", "f(t) (rad)", "r(t) (UA)")
    println("-"^46)
    for i in eachindex(t_rk4)
        @printf("%-10.4f | %-15.8f | %-15.8f\n", t_rk4[i], f_rk4[i], r_rk4[i])
    end

    # Tabela 2: Integração Numérica (Δf = π/5 -> índices ímpares 1:2:11)
    idx_base = 1:2:11
    println("\n>>> Tabela 2: Integração Numérica (Δf = π/5, n = 10)")
    @printf("%-12s | %-14s | %-14s | %-14s | %-12s\n",
            "f (rad)", "t_trap (anos)", "t_simp (anos)", "r(f) (UA)", "|t_trap - t_simp|")
    println("-"^78)
    for i in idx_base
        @printf("%-12.6f | %-14.8f | %-14.8f | %-14.8f | %-12.3e\n",
                f_trap[i], t_trap[i], t_simp[i], r_trap[i], abs(t_trap[i] - t_simp[i]))
    end

    # Salva CSVs das trajetórias base
    salvar_csv(
        joinpath(pasta_saida, "trajetoria_rk4_$(sufixo).csv"),
        ["t_anos", "f_rad", "r_ua"],
        t_rk4, f_rk4, r_rk4
    )

    salvar_csv(
        joinpath(pasta_saida, "trajetoria_int_$(sufixo).csv"),
        ["f_rad", "t_trap_anos", "t_simp_anos", "r_ua"],
        f_trap[idx_base], t_trap[idx_base], t_simp[idx_base], r_trap[idx_base]
    )

    # --------------------------------------------------------------------------
    # B) Análise de Convergência Global (Erro × n) e Coeficientes de Inclinação
    # --------------------------------------------------------------------------
    res = analisar_erro(ns, e)

    # Salva CSV dos erros máximos por subdivisão n
    salvar_csv(
        joinpath(pasta_saida, "convergencia_$(sufixo).csv"),
        ["n", "err_f_trap", "err_f_simp", "err_f_rk4", "err_r_trap", "err_r_simp", "err_r_rk4"],
        ns, res.err_f_trap, res.err_f_simp, res.err_f_rk4, res.err_r_trap, res.err_r_simp, res.err_r_rk4
    )

    # Salva CSV resumo com as ordens experimentais de convergência (inclinação p)
    salvar_csv(
        joinpath(pasta_saida, "ordens_convergencia_$(sufixo).csv"),
        ["metodo", "inclinacao_f", "inclinacao_r", "ordem_teorica"],
        ["Trapezio", "Simpson", "RK4"],
        [res.ordem_f_trap, res.ordem_f_simp, res.ordem_f_rk4],
        [res.ordem_r_trap, res.ordem_r_simp, res.ordem_r_rk4],
        [2, 4, 4]
    )

    # --------------------------------------------------------------------------
    # C) Geração dos Painéis Gráficos na pasta resultados/
    # --------------------------------------------------------------------------
    gerar_graficos_trajetoria(e, sufixo, pasta_saida)
    gerar_graficos_convergencia(ns, res, e, sufixo, pasta_saida)
    gerar_gif_orbita(e, sufixo, pasta_saida)


    println("\n✔ Concluído! Todos os CSVs e gráficos de '$(sufixo)' foram salvos em '$(pasta_saida)/'.")
end

# ==============================================================================
# 4. CONFIGURAÇÃO INICIAL E EXECUÇÃO PRINCIPAL
# ==============================================================================
function main()
    pasta_saida = "resultados"
    mkpath(pasta_saida) # Cria a pasta automaticamente se não existir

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
