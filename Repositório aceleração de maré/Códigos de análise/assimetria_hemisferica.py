"""Avalia a assimetria residual da maré em relação às manchas hemisféricas.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Paralelos de ±15° da tacoclina; assimetria normalizada (N−S)/(N+S); SHE; séries mensais e passa-baixa ideal de 2 anos; Pearson com 999 deslocamentos circulares, mínimo de 132 meses e semente 20261020.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import openpyxl
import pandas as pd
import configuracao as cfg


def argumentos() -> argparse.Namespace:
    raiz = cfg.MAPAS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dados", type=Path, default=cfg.DADOS)
    parser.add_argument("--mapas", type=Path, default=cfg.MAPA_MENSAL)
    parser.add_argument("--saida", type=Path, default=cfg.pasta_saida("Assimetria hemisférica da maré"))
    parser.add_argument("--raio", choices=("tac", "foto"), default="tac")
    parser.add_argument("--latitude", type=float, default=15.0)
    parser.add_argument("--n-simulacoes", type=int, default=999)
    parser.add_argument("--deslocamento-minimo", type=int, default=132, help="meses")
    parser.add_argument("--semente", type=int, default=20261020)
    parser.add_argument("--sem-tiff", action="store_true")
    return parser.parse_args()


def numero(valor: object) -> float:
    return float(str(valor).strip().replace(",", "."))


def ler_hemisferica(caminho: Path) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    if not caminho.exists():
        raise FileNotFoundError(f"Serie hemisferica nao encontrada: {caminho}")
    wb = openpyxl.load_workbook(caminho, read_only=True, data_only=True)
    linhas = []
    for celulas in wb.worksheets[0].iter_rows(min_row=2, values_only=True):
        if len(celulas) < 3 or celulas[0] is None or celulas[1] is None or celulas[2] is None:
            continue
        try:
            t, norte, sul = map(numero, celulas[:3])
        except (TypeError, ValueError):
            continue
        if norte >= 0 and sul >= 0:
            linhas.append((t, norte, sul))
    a = np.asarray(linhas, dtype=float)
    if a.size == 0:
        raise ValueError("A planilha hemisferica nao possui dados reconheciveis nas tres primeiras colunas.")
    return a[:, 0], a[:, 1], a[:, 2]


def indice_mes(tempo: np.ndarray) -> np.ndarray:
    return np.rint((np.asarray(tempo) - 0.5 / 12.0) * 12.0).astype(int)


def passa_baixa_ideal(serie: np.ndarray, periodo_corte_anos: float = 2.0, dt_anos: float = 1 / 12) -> np.ndarray:
    x = np.asarray(serie, dtype=float)
    n = len(x)
    estendida = np.r_[x[::-1], x, x[::-1]]
    espectro = np.fft.rfft(estendida - estendida.mean())
    frequencias = np.fft.rfftfreq(len(estendida), dt_anos)
    espectro[frequencias > 1.0 / periodo_corte_anos] = 0.0
    filtrada = np.fft.irfft(espectro, len(estendida)) + estendida.mean()
    return filtrada[n : 2 * n]


def correlacao_deslocamento(
    x: np.ndarray,
    y: np.ndarray,
    n_simulacoes: int,
    deslocamento_minimo: int,
    rng: np.random.Generator,
) -> tuple[float, float, int]:
    validos = np.isfinite(x) & np.isfinite(y)
    x, y = np.asarray(x)[validos], np.asarray(y)[validos]
    n = len(x)
    if n <= 2 * deslocamento_minimo:
        raise ValueError("Serie curta demais para o deslocamento minimo escolhido.")
    r_obs = float(np.corrcoef(x, y)[0, 1])
    deslocamentos = rng.integers(deslocamento_minimo, n - deslocamento_minimo, n_simulacoes)
    r_nulo = np.array([np.corrcoef(x, np.roll(y, int(k)))[0, 1] for k in deslocamentos])
    p = float((1 + np.sum(np.abs(r_nulo) >= abs(r_obs))) / (n_simulacoes + 1))
    return r_obs, p, n


def main() -> None:
    args = argumentos()
    cfg.configurar_graficos()
    args.saida.mkdir(parents=True, exist_ok=True)
    graficos = args.saida
    tabelas = args.saida
    graficos.mkdir(parents=True, exist_ok=True)
    tabelas.mkdir(parents=True, exist_ok=True)

    if not args.mapas.exists():
        raise FileNotFoundError(f"Execute primeiro mapas_mare.py. Arquivo ausente: {args.mapas}")
    z = np.load(args.mapas)
    tempo_mare, latitudes = z["ano"], z["lat"]
    i_n = int(np.argmin(np.abs(latitudes - args.latitude)))
    i_s = int(np.argmin(np.abs(latitudes + args.latitude)))
    if abs(latitudes[i_n] - args.latitude) > 0.051 or abs(latitudes[i_s] + args.latitude) > 0.051:
        raise ValueError("A grade do mapa nao contem os paralelos solicitados.")

    tempo_sol, norte, sul = ler_hemisferica(args.dados / "SHE.xlsx")
    mapa_mes = {int(m): i for i, m in enumerate(indice_mes(tempo_mare))}
    selecao = np.array([mapa_mes.get(int(m), -1) for m in indice_mes(tempo_sol)])
    validos = selecao >= 0
    tempo_sol, norte, sul, selecao = tempo_sol[validos], norte[validos], sul[validos], selecao[validos]

    total = norte + sul
    d = np.full_like(total, np.nan, dtype=float)
    ia = np.full_like(total, np.nan, dtype=float)
    np.divide(norte - sul, total, out=d, where=total > 0)
    np.divide(norte - sul, np.sqrt(np.where(total > 0, total, 1.0)), out=ia, where=total > 0)

    componentes = {
        "am": (r"$\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}$", z[f"am_{args.raio}"][:, i_n], z[f"am_{args.raio}"][:, i_s]),
        "at": (r"$\|a_t\|_{\mathrm{RMS}}$", z[f"at_{args.raio}"][:, i_n], z[f"at_{args.raio}"][:, i_s]),
        "ar": (r"$\langle a_{r,\mathrm{maré}}\rangle_\varphi$", z[f"ar_{args.raio}"][:, i_n], z[f"ar_{args.raio}"][:, i_s]),
        "al": (r"$|\langle a_\lambda\rangle_\varphi|$", np.abs(z[f"al_{args.raio}"][:, i_n]), np.abs(z[f"al_{args.raio}"][:, i_s])),
    }

    rng = np.random.default_rng(args.semente)
    linhas: list[dict[str, object]] = []
    series_grafico = None
    for chave, (rotulo, xn_completa, xs_completa) in componentes.items():
        assim_completa = (xn_completa - xs_completa) / (xn_completa + xs_completa)
        xn, xs = xn_completa[selecao], xs_completa[selecao]
        assim = assim_completa[selecao]
        for tratamento, filtrar in (("mensal_bruto", False), ("passa_baixa_2_anos", True)):
            dd = np.nan_to_num(d)
            ii = np.nan_to_num(ia)
            aa = assim.copy()
            if filtrar:
                dd = passa_baixa_ideal(dd)
                ii = passa_baixa_ideal(ii)
                # A maré é filtrada na série completa disponível (até 2026)
                # antes do recorte comum com a série solar, reduzindo o efeito
                # de borda no final da Série Hemisférica Estendida.
                aa = passa_baixa_ideal(assim_completa)[selecao]
            for indice, solar in (("D", dd), ("IA", ii)):
                r, p, n = correlacao_deslocamento(solar, aa, args.n_simulacoes, args.deslocamento_minimo, rng)
                linhas.append(
                    {
                        "componente": chave,
                        "tratamento": tratamento,
                        "indice_solar": indice,
                        "r_Pearson": r,
                        "p_deslocamento_circular": p,
                        "n_meses": n,
                        "n_simulacoes": args.n_simulacoes,
                        "latitude_norte": float(latitudes[i_n]),
                        "latitude_sul": float(latitudes[i_s]),
                        "media_N_m_s-2": float(np.nanmean(xn)),
                        "media_S_m_s-2": float(np.nanmean(xs)),
                        "corr_N_S": float(np.corrcoef(xn, xs)[0, 1]),
                        "assimetria_media_ppm": float(1e6 * np.nanmean(assim)),
                        "assimetria_dp_ppm": float(1e6 * np.nanstd(assim)),
                        "assimetria_max_abs_ppm": float(1e6 * np.nanmax(np.abs(assim))),
                    }
                )
            if chave == "am" and filtrar:
                series_grafico = (dd, ii, aa)

    cfg.salvar_tabela(pd.DataFrame(linhas),tabelas,"Assimetria hemisférica da maré",
        "Paralelos ±15°, R=0,70 R☉. Assimetria normalizada, séries mensais e passa-baixa ideal de 2 anos com extensão refletida; teste bicaudal, 999 deslocamentos, mínimo de 132 meses, semente 20261020.")

    dd, ii, aa = series_grafico
    res_d = next(x for x in linhas if x["componente"] == "am" and x["tratamento"] == "passa_baixa_2_anos" and x["indice_solar"] == "D")
    res_ia = next(x for x in linhas if x["componente"] == "am" and x["tratamento"] == "passa_baixa_2_anos" and x["indice_solar"] == "IA")
    fig, eixos = plt.subplots(3, 1, figsize=(12, 7.2), sharex=True, gridspec_kw={"hspace": 0.08})
    eixos[0].plot(tempo_sol, norte, color="#1565c0", lw=0.55, label="NMS norte")
    eixos[0].plot(tempo_sol, sul, color="#c62828", lw=0.55, label="NMS sul")
    eixos[0].set_ylabel("NMS mensal")
    eixos[0].legend(loc="upper right", ncol=2, fontsize=8)
    eixos[1].plot(tempo_sol, dd, color="#424242", lw=1.0, label="D(t), passa-baixa de 2 anos")
    eixos[1].plot(tempo_sol, ii / np.nanstd(ii), color="#757575", lw=0.8, ls="--", label="IA(t), padronizado")
    eixos[1].axhline(0, color="#999999", lw=0.6)
    eixos[1].set_ylabel("Assimetria solar")
    eixos[1].legend(loc="upper right", ncol=2, fontsize=8)
    eixos[2].plot(tempo_sol, aa * 1e6, color="#2e7d32", lw=1.1, label=r"$A_{\mathrm{maré}}=(X_N-X_S)/(X_N+X_S)$")
    eixos[2].axhline(0, color="#999999", lw=0.6)
    eixos[2].set_ylabel("Assimetria da maré (ppm)")
    eixos[2].set_xlabel("Ano")
    eixos[2].legend(loc="upper right", fontsize=8)
    eixos[2].text(
        0.01,
        0.04,
        (f"D(t): r = {res_d['r_Pearson']:+.3f}; p = {res_d['p_deslocamento_circular']:.3f}\n"
         f"IA(t): r = {res_ia['r_Pearson']:+.3f}; p = {res_ia['p_deslocamento_circular']:.3f}").replace(".", ","),
        transform=eixos[2].transAxes,
        fontsize=8,
        bbox={"facecolor": "white", "edgecolor": "#cccccc", "alpha": 0.92},
    )
    eixos[0].set_title(
        r"Assimetria hemisférica residual da intensidade total da maré em $\lambda=\pm15^\circ$"
        + f" (R = {'0,70' if args.raio == 'tac' else '1,00'} R$_\\odot$)"
    )
    for ax in eixos:
        ax.grid(True, color="#e6e6e6", lw=0.5)
    fig.align_ylabels(eixos)
    base = graficos / "F05_assimetria_hemisferica"
    cfg.salvar_grafico(fig,base,mixed=True,tiff=not args.sem_tiff)
    plt.close(fig)

    print(f"Tabela: {tabelas / 'Assimetria hemisférica da maré.xlsx'}")
    print(f"Grafico: {base.with_suffix('.png')}")
    print(
        "Intensidade total, passa-baixa 2 anos: "
        f"r(D)={res_d['r_Pearson']:+.4f}, p={res_d['p_deslocamento_circular']:.4f}; "
        f"r(IA)={res_ia['r_Pearson']:+.4f}, p={res_ia['p_deslocamento_circular']:.4f}"
    )


if __name__ == "__main__":
    main()
