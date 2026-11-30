"""Avalia as associações entre a intensidade de maré e os parâmetros dos ciclos 1–24.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Médias mensais por fase e ciclo; Pearson e Spearman; 999 deslocamentos circulares distintos, afastamento mínimo de 264 meses e semente 20261013; comparação por paridade e com o ciclo seguinte; sem correção por comparações múltiplas.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
from scipy import stats
import argparse
import configuracao as cfg
TIFF=True


PASTA = cfg.pasta_saida("Correlações maré e ciclos")
DADOS = cfg.DADOS
ARQ_CICLOS = DADOS / "SOM e Ciclos.xlsx"
ARQ_SERIES = cfg.INTEGRACAO_SOM
OUT_TABELAS = PASTA
OUT_GRAFICOS = PASTA

N_SIM = 999
SEMENTE = 20261013
MIN_DESLOCAMENTO_MESES = 22 * 12

FASES = [
    ("MinPre", "Data de Inicio", "Ano 20% Asc"),
    ("Ascensão", "Ano 20% Asc", "Ano 80% Asc"),
    ("Máximo", "Ano 80% Asc", "Ano 80% Dec"),
    ("Declínio", "Ano 80% Dec", "Ano 20% Dec"),
    ("MinPos", "Ano 20% Dec", "Data de Fim"),
    ("Ciclo", "Data de Inicio", "Data de Fim"),
]

PARAMETROS = [
    ("Amplitude", "NMS Max.", "NMS"),
    ("Duração do ciclo", "Duracao CS", "anos"),
    ("Duração do mínimo", "Duracao Min.", "anos"),
    ("Duração de MinPre", "MinPre", "anos"),
    ("Duração da ascensão", "Duracao Asc.", "anos"),
    ("Duração do máximo", "Duracao max.", "anos"),
    ("Duração do declínio", "Duracao Dec.", "anos"),
    ("Duração de MinPos", "MinPos", "anos"),
    ("Velocidade de ascensão", "Velocidade Asc.", "NMS/ano"),
    ("Velocidade de declínio", "Velocidade Dec.", "NMS/ano"),
]

COMPONENTES = {
    "am_rms_5a35": {
        "nome": "Intensidade total",
        "simbolo": r"$\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}(t)$",
        "cor": "#303030",
    },
    "ar_rms_5a35": {
        "nome": "Componente radial",
        "simbolo": r"$\|a_{r,\mathrm{maré}}\|_{\mathrm{RMS}}(t)$",
        "cor": "#805b36",
    },
    "al_rms_5a35": {
        "nome": "Componente latitudinal",
        "simbolo": r"$\|a_\lambda\|_{\mathrm{RMS}}(t)$",
        "cor": "#54278f",
    },
    "at_rms_5a35": {
        "nome": "Componente tangencial",
        "simbolo": r"$\|a_t\|_{\mathrm{RMS}}(t)$",
        "cor": "#1b7837",
    },
    "al_equador_assinada_5a35": {
        "nome": "Componente latitudinal assinada para o equador",
        "simbolo": r"$a_\lambda(t)$",
        "cor": "#d95f02",
    },
}

plt.rcParams.update(
    {
        "font.family": "serif",
        "font.serif": ["Times New Roman", "DejaVu Serif"],
        "font.size": 10.0,
        "axes.titlesize": 10.5,
        "axes.labelsize": 10.0,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#dedede",
        "grid.linewidth": 0.55,
        "grid.alpha": 0.75,
    }
)


def carregar_ciclos():
    if not ARQ_CICLOS.exists():
        raise FileNotFoundError(f"Planilha de ciclos não encontrada: {ARQ_CICLOS}")
    wb = openpyxl.load_workbook(ARQ_CICLOS, read_only=True, data_only=True)
    ws = wb["Delimitadores atualizados"]
    cabecalho = [celula.value for celula in next(ws.iter_rows())]
    indice = {nome: i for i, nome in enumerate(cabecalho)}
    ciclos = []
    for linha in ws.iter_rows(min_row=2, values_only=True):
        numero = linha[indice["N. Ciclo"]]
        if isinstance(numero, (int, float)) and 1 <= int(numero) <= 24:
            ciclos.append({nome: linha[i] for nome, i in indice.items()})
    wb.close()
    ciclos.sort(key=lambda c: int(c["N. Ciclo"]))
    if len(ciclos) != 24:
        raise ValueError(f"Esperavam-se 24 ciclos; foram encontrados {len(ciclos)}.")
    return ciclos


def carregar_series():
    if not ARQ_SERIES.exists():
        raise FileNotFoundError(
            f"Séries não encontradas: {ARQ_SERIES}\n"
            'Execute antes: python Códigos de análise/preparacao_dados.py'
        )
    z = np.load(ARQ_SERIES)
    tempo = np.asarray(z["ano"], float)
    selecao = tempo >= 1750.0
    return tempo[selecao], {
        chave: np.asarray(z[chave], float)[selecao]
        for chave in COMPONENTES
    }


def parametros_ciclos(ciclos):
    saida = {}
    for nome, coluna, _ in PARAMETROS:
        valores = []
        for ciclo in ciclos:
            valor = ciclo.get(coluna)
            valores.append(float(valor) if isinstance(valor, (int, float)) else np.nan)
        saida[nome] = np.asarray(valores, float)
    return saida


def limites_fases(tempo: np.ndarray, ciclos):
    limites = {}
    for fase, campo_inicio, campo_fim in FASES:
        inicio = np.array([float(c[campo_inicio]) for c in ciclos])
        fim = np.array([float(c[campo_fim]) for c in ciclos])
        ia = np.searchsorted(tempo, inicio, side="left")
        ib = np.maximum(np.searchsorted(tempo, fim, side="left"), ia + 1)
        limites[fase] = (ia, ib)
    return limites


def medias_janelas(serie: np.ndarray, limites) -> np.ndarray:
    ia, ib = limites
    acumulada = np.r_[0.0, np.cumsum(serie)]
    return (acumulada[ib] - acumulada[ia]) / (ib - ia)


def medias_deslocadas(serie, limites, deslocamentos):
    return np.array(
        [medias_janelas(np.roll(serie, int(k)), limites) for k in deslocamentos]
    )


def pearson(x, y) -> float:
    mascara = np.isfinite(x) & np.isfinite(y)
    return float(stats.pearsonr(np.asarray(x)[mascara], np.asarray(y)[mascara]).statistic)


def spearman(x, y) -> float:
    mascara = np.isfinite(x) & np.isfinite(y)
    return float(stats.spearmanr(np.asarray(x)[mascara], np.asarray(y)[mascara]).statistic)


def pearson_linhas(matriz, y):
    """Pearson entre cada linha da matriz e y, sem laço em Python."""
    matriz = np.asarray(matriz, float)
    y = np.asarray(y, float)
    xc = matriz - matriz.mean(axis=1, keepdims=True)
    yc = y - y.mean()
    denominador = np.sqrt(np.sum(xc * xc, axis=1) * np.sum(yc * yc))
    return (xc @ yc) / denominador


def spearman_linhas(matriz, y):
    """Spearman entre cada linha da matriz e y, por postos vetorizados."""
    postos_matriz = stats.rankdata(np.asarray(matriz, float), axis=1)
    postos_y = stats.rankdata(np.asarray(y, float))
    return pearson_linhas(postos_matriz, postos_y)


def p_empirico(observado, simulados) -> float:
    simulados = np.asarray(simulados, float)
    return float((1 + np.count_nonzero(np.abs(simulados) >= abs(observado))) / (len(simulados) + 1))


def estatisticas_correlacao(x, y, x_simulados):
    r = pearson(x, y)
    rho = spearman(x, y)
    return {
        "r_Pearson": r,
        "p_Pearson_deslocamento_MC999": p_empirico(
            r, pearson_linhas(x_simulados, y)
        ),
        "rho_Spearman": rho,
        "p_Spearman_deslocamento_MC999": p_empirico(
            rho, spearman_linhas(x_simulados, y)
        ),
    }


def padronizar(v):
    v = np.asarray(v, float)
    return (v - np.nanmean(v)) / np.nanstd(v, ddof=1)


def coef_interacao(x, y, par):
    xz, yz = padronizar(x), padronizar(y)
    grupo = np.asarray(par, float)
    desenho = np.column_stack([np.ones(len(xz)), xz, grupo, xz * grupo])
    return float(np.linalg.lstsq(desenho, yz, rcond=None)[0][3])


def teste_paridade(x, y, x_simulados, pares):
    r_par = pearson(x[pares], y[pares])
    r_impar = pearson(x[~pares], y[~pares])
    delta = r_par - r_impar
    beta = coef_interacao(x, y, pares)
    delta_sim = pearson_linhas(x_simulados[:, pares], y[pares]) - pearson_linhas(
        x_simulados[:, ~pares], y[~pares]
    )
    beta_sim = np.array([coef_interacao(xs, y, pares) for xs in x_simulados])
    return {
        "r_par": r_par,
        "r_impar": r_impar,
        "diferenca_r": delta,
        "p_diferenca_MC999": p_empirico(delta, delta_sim),
        "interacao_padronizada": beta,
        "p_interacao_MC999": p_empirico(beta, beta_sim),
    }


def salvar_csv(caminho: Path, linhas) -> None:
    caminho.parent.mkdir(parents=True, exist_ok=True)
    if not linhas:
        return
    campos = list(linhas[0])
    with caminho.open("w", encoding="utf-8-sig", newline="") as arquivo:
        escritor = csv.DictWriter(arquivo, fieldnames=campos, delimiter=";")
        escritor.writeheader()
        for linha in linhas:
            saida = {}
            for campo, valor in linha.items():
                if isinstance(valor, (float, np.floating)):
                    saida[campo] = "" if not np.isfinite(valor) else f"{valor:.15g}".replace(".", ",")
                else:
                    saida[campo] = valor
            escritor.writerow(saida)


def salvar_xlsx(caminho: Path, tabelas) -> None:
    wb = openpyxl.Workbook()
    wb.remove(wb.active)
    for nome, linhas in tabelas.items():
        ws = wb.create_sheet(nome[:31])
        if not linhas:
            continue
        campos = list(linhas[0])
        ws.append(campos)
        for linha in linhas:
            ws.append([linha.get(campo) for campo in campos])
        ws.freeze_panes = "A2"
        ws.auto_filter.ref = ws.dimensions
        for celula in ws[1]:
            celula.font = openpyxl.styles.Font(bold=True)
            celula.fill = openpyxl.styles.PatternFill("solid", fgColor="D9D9D9")
            celula.alignment = openpyxl.styles.Alignment(horizontal="center", vertical="center")
        for coluna in ws.columns:
            largura = min(42, max(len(str(c.value or "")) for c in coluna) + 2)
            ws.column_dimensions[coluna[0].column_letter].width = largura
    wb.save(caminho)


def anotar_pontos(ax, x, y, rotulos):
    for xi, yi, rotulo in zip(x, y, rotulos):
        ax.annotate(str(rotulo), (xi, yi), xytext=(4, 4), textcoords="offset points", fontsize=7.2, color="#555555")


def formatar_resultado(est):
    return (
        rf'$r={est["r_Pearson"]:+.2f}$; '
        rf'$\rho={est["rho_Spearman"]:+.2f}$; '
        rf'$p_{{\mathrm{{desl}}}}={est["p_Pearson_deslocamento_MC999"]:.3f}$; '
        rf'$n={est.get("n", 24)}$'
    ).replace(".", ",")


def figura_dispersao_e_evolucao(arquivo, titulo, xlabel, ylabel, x, y, numeros, est):
    x10 = np.asarray(x) * 1e10
    fig, (ax0, ax1) = plt.subplots(1, 2, figsize=(13.2, 5.25))
    ax0.scatter(x10, y, s=52, color="#666666", edgecolor="#222222", linewidth=0.5, zorder=3)
    xx = np.linspace(x10.min(), x10.max(), 200)
    ax0.plot(xx, np.polyval(np.polyfit(x10, y, 1), xx), color="#111111", linewidth=1.5)
    anotar_pontos(ax0, x10, y, numeros)
    ax0.set_title("(a) " + titulo + "\n" + formatar_resultado(est))
    ax0.set_xlabel(xlabel)
    ax0.set_ylabel(ylabel)

    ax1.plot(numeros, padronizar(x), "o-", color="#303030", lw=1.25, ms=4.2, label="Intensidade da maré (z)")
    ax1.plot(numeros, padronizar(y), "s--", color="#858585", lw=1.15, ms=4.0, label=ylabel + " (z)")
    ax1.axhline(0, color="#999999", linewidth=0.65)
    ax1.set_title("(b) Evolução ciclo a ciclo")
    ax1.set_xlabel("Ciclo solar")
    ax1.set_ylabel("Valor padronizado (z)")
    ax1.set_xticks(numeros)
    ax1.tick_params(axis="x", labelsize=7.5)
    ax1.legend(loc="upper right", fontsize=8.0, framealpha=0.95)
    fig.tight_layout(w_pad=3.0)
    cfg.salvar_grafico(fig, OUT_GRAFICOS / f"{arquivo}", mixed=True, tiff=TIFF)
    plt.close(fig)


def figura_decl_n_n1(chave, x, resultados, parametros, numeros_n1):
    meta = COMPONENTES[chave]
    alvos = ["Amplitude", "Duração do ciclo", "Velocidade de ascensão"]
    unidades = {nome: unidade for nome, _, unidade in PARAMETROS}
    fig, eixos = plt.subplots(3, 2, figsize=(13.2, 14.8))
    for linha, alvo in enumerate(alvos):
        y = parametros[alvo][1:]
        est = resultados[(chave, alvo)]
        ax = eixos[linha, 0]
        x10 = x * 1e10
        ax.scatter(x10, y, s=48, color=meta["cor"], edgecolor="#222222", linewidth=0.45, zorder=3)
        xx = np.linspace(x10.min(), x10.max(), 200)
        ax.plot(xx, np.polyval(np.polyfit(x10, y, 1), xx), color="#111111", linewidth=1.45)
        anotar_pontos(ax, x10, y, numeros_n1)
        ax.set_title(f"({chr(97 + 2*linha)}) Declínio de n × {alvo.lower()} de n+1\n" + formatar_resultado(est))
        ax.set_xlabel(meta["simbolo"] + r" médio no declínio de n ($10^{-10}$ m s$^{-2}$)")
        ax.set_ylabel(f"{alvo} de n+1 ({unidades[alvo]})")

        ax = eixos[linha, 1]
        ax.plot(numeros_n1, padronizar(x), "o-", color="#303030", lw=1.2, ms=4.0, label=f"{meta['nome']} no declínio de n (z)")
        ax.plot(numeros_n1, padronizar(y), "s--", color="#858585", lw=1.1, ms=3.8, label=f"{alvo} de n+1 (z)")
        ax.axhline(0, color="#999999", lw=0.65)
        ax.set_title(f"({chr(98 + 2*linha)}) Evolução ciclo a ciclo")
        ax.set_xlabel("Ciclo-alvo n+1")
        ax.set_ylabel("Valor padronizado (z)")
        ax.set_xticks(numeros_n1)
        ax.tick_params(axis="x", labelsize=7.0)
        ax.legend(loc="upper right", fontsize=7.2, framealpha=0.95)
    fig.suptitle(
        f"{meta['nome']} no declínio do ciclo n e parâmetros do ciclo n+1\n"
        + r"$5^\circ\leq|\lambda|\leq35^\circ$; $R=0{,}70\,R_\odot$",
        fontweight="bold",
        y=0.995,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.965), h_pad=2.8, w_pad=2.8)
    slug = chave.replace("_5a35", "")
    cfg.salvar_grafico(fig, OUT_GRAFICOS / f"F04_{slug}_declinio_n_parametros_n1", mixed=True, tiff=TIFF)
    plt.close(fig)


def figura_paridade(medias, resultados, parametros, numeros):
    ordem = ["am_rms_5a35", "ar_rms_5a35", "al_rms_5a35", "at_rms_5a35"]
    pares = numeros % 2 == 0
    y = parametros["Velocidade de declínio"]
    fig, eixos = plt.subplots(2, 2, figsize=(11.2, 8.3), sharey=True)
    for letra, ax, chave in zip("abcd", eixos.ravel(), ordem):
        x = medias[chave]["Máximo"] * 1e10
        est = resultados[chave]
        for mascara, cor, rotulo in [(pares, "#2166ac", "ciclos pares"), (~pares, "#c62828", "ciclos ímpares")]:
            ax.scatter(x[mascara], y[mascara], s=44, color=cor, edgecolor="#333333", linewidth=0.45, label=f"{rotulo}: r={pearson(x[mascara], y[mascara]):+.2f}".replace(".", ","), zorder=3)
            xx = np.linspace(x[mascara].min(), x[mascara].max(), 100)
            ax.plot(xx, np.polyval(np.polyfit(x[mascara], y[mascara], 1), xx), color=cor, lw=1.45)
        ax.set_title(
            f"({letra}) {COMPONENTES[chave]['nome']}\n"
            + (
                rf'$p_{{\Delta r}}={est["p_diferenca_MC999"]:.3f}$; '
                rf'$p_{{\mathrm{{interação}}}}={est["p_interacao_MC999"]:.3f}$'
            ).replace(".", ",")
        )
        ax.set_xlabel(COMPONENTES[chave]["simbolo"] + r" médio no máximo ($10^{-10}$ m s$^{-2}$)")
        ax.legend(loc="upper right", fontsize=7.6, framealpha=0.95)
    eixos[0, 0].set_ylabel("Velocidade de declínio do ciclo (NMS/ano)")
    eixos[1, 0].set_ylabel("Velocidade de declínio do ciclo (NMS/ano)")
    fig.suptitle(
        "Paridade da aceleração de maré no máximo e velocidade de declínio do ciclo\n"
        + r"$5^\circ\leq|\lambda|\leq35^\circ$; $R=0{,}70\,R_\odot$; 999 deslocamentos circulares",
        fontweight="bold",
        y=0.995,
    )
    fig.tight_layout(rect=(0, 0, 1, 0.95), h_pad=2.1, w_pad=2.0)
    cfg.salvar_grafico(fig, OUT_GRAFICOS / "F05_paridade_maximo_velocidade_declinio", mixed=True, tiff=TIFF)
    plt.close(fig)


def executar():
    OUT_TABELAS.mkdir(parents=True, exist_ok=True)
    OUT_GRAFICOS.mkdir(parents=True, exist_ok=True)
    ciclos = carregar_ciclos()
    tempo, series = carregar_series()
    parametros = parametros_ciclos(ciclos)
    limites = limites_fases(tempo, ciclos)
    numeros = np.array([int(c["N. Ciclo"]) for c in ciclos])

    admissiveis = np.arange(
        MIN_DESLOCAMENTO_MESES,
        len(tempo) - MIN_DESLOCAMENTO_MESES + 1,
    )
    if len(admissiveis) < N_SIM:
        raise ValueError("Série curta demais para 999 deslocamentos independentes.")
    rng = np.random.default_rng(SEMENTE)
    deslocamentos = np.sort(rng.choice(admissiveis, size=N_SIM, replace=False))

    medias = {}
    simuladas = {}
    linhas_medias = []
    for chave, serie in series.items():
        medias[chave], simuladas[chave] = {}, {}
        for fase, _, _ in FASES:
            medias[chave][fase] = medias_janelas(serie, limites[fase])
            simuladas[chave][fase] = medias_deslocadas(serie, limites[fase], deslocamentos)
            for ciclo, valor in zip(numeros, medias[chave][fase]):
                linhas_medias.append(
                    {
                        "ciclo": int(ciclo),
                        "grandeza": chave,
                        "fase": fase,
                        "media_m_s-2": float(valor),
                        "media_1e-10_m_s-2": float(valor * 1e10),
                    }
                )

    # 1) Médias no ciclo completo × parâmetros globais do mesmo ciclo.
    linhas_globais = []
    resultados_globais = {}
    for chave in COMPONENTES:
        x, xsim = medias[chave]["Ciclo"], simuladas[chave]["Ciclo"]
        for parametro, _, _ in PARAMETROS:
            y = parametros[parametro]
            if np.any(~np.isfinite(y)):
                continue
            est = estatisticas_correlacao(x, y, xsim)
            est["n"] = len(x)
            resultados_globais[(chave, parametro)] = est
            linhas_globais.append({"grandeza": chave, "janela": "Ciclo completo", "parâmetro": parametro, "n": len(x), **est})

    # 2) Todas as fases × parâmetros do mesmo ciclo.
    linhas_mesmo_ciclo = []
    resultados_mesmo_ciclo = {}
    for chave in COMPONENTES:
        for fase, _, _ in FASES:
            x, xsim = medias[chave][fase], simuladas[chave][fase]
            for parametro, _, _ in PARAMETROS:
                y = parametros[parametro]
                if np.any(~np.isfinite(y)):
                    continue
                est = estatisticas_correlacao(x, y, xsim)
                est["n"] = len(x)
                resultados_mesmo_ciclo[(chave, fase, parametro)] = est
                linhas_mesmo_ciclo.append({"grandeza": chave, "fase": fase, "parâmetro": parametro, "n": len(x), **est})

    # 3) Declínio de n × três parâmetros globais de n+1.
    alvos_n1 = ["Amplitude", "Duração do ciclo", "Velocidade de ascensão"]
    linhas_n1 = []
    resultados_n1 = {}
    for chave in COMPONENTES:
        x = medias[chave]["Declínio"][:-1]
        xsim = simuladas[chave]["Declínio"][:, :-1]
        for parametro in alvos_n1:
            y = parametros[parametro][1:]
            est = estatisticas_correlacao(x, y, xsim)
            est["n"] = len(x)
            resultados_n1[(chave, parametro)] = est
            linhas_n1.append({"grandeza": chave, "janela em n": "Declínio", "parâmetro em n+1": parametro, "n": len(x), **est})

    # 4) Paridade: máximo × velocidade de declínio do mesmo ciclo.
    pares = numeros % 2 == 0
    y_paridade = parametros["Velocidade de declínio"]
    linhas_paridade = []
    resultados_paridade = {}
    for chave in COMPONENTES:
        x = medias[chave]["Máximo"]
        xsim = simuladas[chave]["Máximo"]
        est = teste_paridade(x, y_paridade, xsim, pares)
        resultados_paridade[chave] = est
        linhas_paridade.append(
            {
                "grandeza no máximo": chave,
                "parâmetro do mesmo ciclo": "Velocidade de declínio",
                "n_pares": int(pares.sum()),
                "n_ímpares": int((~pares).sum()),
                **est,
            }
        )

    # Tabela-resumo limitada aos resultados efetivamente citados no texto.
    linhas_resumo = []
    for chave in ["am_rms_5a35", "ar_rms_5a35", "al_rms_5a35", "at_rms_5a35"]:
        for parametro in ["Amplitude", "Duração do ciclo"]:
            linhas_resumo.append({"bloco": "Média no ciclo", "grandeza": chave, "relação": parametro, **resultados_globais[(chave, parametro)]})
    linhas_resumo.append({"bloco": "Mesmo ciclo", "grandeza": "am_rms_5a35", "relação": "Ascensão × duração do ciclo", **resultados_mesmo_ciclo[("am_rms_5a35", "Ascensão", "Duração do ciclo")]})
    for chave in ["am_rms_5a35", "ar_rms_5a35", "al_rms_5a35", "at_rms_5a35"]:
        for parametro in alvos_n1:
            linhas_resumo.append({"bloco": "Declínio n → n+1", "grandeza": chave, "relação": parametro, **resultados_n1[(chave, parametro)]})

    tabelas = {
        "T01_medias": linhas_medias,
        "T02_globais": linhas_globais,
        "T03_fases_mesmo_ciclo": linhas_mesmo_ciclo,
        "T04_declinio_n_n1": linhas_n1,
        "T05_paridade": linhas_paridade,
        "T06_resumo": linhas_resumo,
    }
    for nome, linhas in tabelas.items():
        salvar_csv(OUT_TABELAS / f"{nome}.csv", linhas)
    salvar_csv(
        OUT_TABELAS / "deslocamentos_MC999.csv",
        [{"ordem": i + 1, "deslocamento_meses": int(k), "deslocamento_anos": float(k / 12)} for i, k in enumerate(deslocamentos)],
    )
    salvar_xlsx(OUT_TABELAS / "Resultados_correlacoes_mare.xlsx", tabelas)

    xlabel_total_ciclo = (
        r"$\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}(t)$ média no ciclo, "
        r"$5^\circ\leq|\lambda|\leq35^\circ$ ($10^{-10}$ m s$^{-2}$)"
    )
    figura_dispersao_e_evolucao(
        "F01_mare_total_media_ciclo_amplitude",
        "Intensidade total média da maré × amplitude do ciclo",
        xlabel_total_ciclo,
        "Amplitude do ciclo (NMS)",
        medias["am_rms_5a35"]["Ciclo"],
        parametros["Amplitude"],
        numeros,
        resultados_globais[("am_rms_5a35", "Amplitude")],
    )
    figura_dispersao_e_evolucao(
        "F02_mare_total_media_ciclo_duracao",
        "Intensidade total média da maré × duração do ciclo",
        xlabel_total_ciclo,
        "Duração do ciclo (anos)",
        medias["am_rms_5a35"]["Ciclo"],
        parametros["Duração do ciclo"],
        numeros,
        resultados_globais[("am_rms_5a35", "Duração do ciclo")],
    )
    figura_dispersao_e_evolucao(
        "F03_mare_total_ascensao_duracao",
        "Intensidade total média da maré na ascensão × duração do ciclo",
        r"$\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}(t)$ média na ascensão, "
        r"$5^\circ\leq|\lambda|\leq35^\circ$ ($10^{-10}$ m s$^{-2}$)",
        "Duração do ciclo (anos)",
        medias["am_rms_5a35"]["Ascensão"],
        parametros["Duração do ciclo"],
        numeros,
        resultados_mesmo_ciclo[("am_rms_5a35", "Ascensão", "Duração do ciclo")],
    )
    numeros_n1 = numeros[1:]
    for chave in ["am_rms_5a35", "ar_rms_5a35", "al_rms_5a35", "at_rms_5a35"]:
        figura_decl_n_n1(chave, medias[chave]["Declínio"][:-1], resultados_n1, parametros, numeros_n1)
    figura_paridade(medias, resultados_paridade, parametros, numeros)

    print(f'Tabelas e gráficos: {PASTA}',flush=True)


def main():
    global TIFF
    parser=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--sem-tiff',action='store_true')
    args=parser.parse_args()
    TIFF=not args.sem_tiff
    cfg.configurar_graficos()
    executar()


if __name__=='__main__':
    main()
