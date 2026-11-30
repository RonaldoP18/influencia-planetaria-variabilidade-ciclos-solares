"""Calcula e representa os mapas latitude–tempo da aceleração de maré.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: DE440 e oito planetas; aceleração diferencial exata; raios de 0,70 e 1,00 R☉; latitudes de −50° a +50° a cada 0,1°; 360 longitudes; RMS ou média longitudinal diários antes da média mensal; SAM em 50 faixas por rotação de Carrington.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor, as_completed
import csv
import datetime as dt
import os
from pathlib import Path
import shutil

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
import numpy as np
from jplephem.spk import SPK
import pandas as pd
import configuracao as cfg


R_SOL = 6.957e8
GM = np.array(
    [
        2.2031868551e13,
        3.24858592000e14,
        4.03503235502e14,
        4.2828375816e13,
        1.26712764100e17,
        3.7940584841e16,
        5.794556400e15,
        6.836527100e15,
    ],
    dtype=float,
)

RAIOS = {"tac": 0.70 * R_SOL, "foto": 1.00 * R_SOL}
LAT_NO_RADIAL = np.degrees(np.arcsin(np.sqrt(1.0 / 3.0)))

CORES = {
    "ar": LinearSegmentedColormap.from_list(
        "azul_laranja",
        ["#08306b", "#2171b5", "#9ecae1", "#ffffff", "#fdd0a2", "#f16913", "#7f2704"],
    ),
    "al": LinearSegmentedColormap.from_list(
        "roxo", ["#ffffff", "#efedf5", "#bcbddc", "#807dba", "#54278f", "#2d004b"]
    ),
    "at": LinearSegmentedColormap.from_list(
        "rubro", ["#ffffff", "#fee0d2", "#fc9272", "#de2d26", "#a50f15", "#4d0008"]
    ),
    "am": LinearSegmentedColormap.from_list(
        "verde", ["#ffffff", "#e5f5e0", "#a1d99b", "#41ab5d", "#006d2c", "#00321a"]
    ),
}

TITULOS = {
    "ar": r"Componente radial média assinada $\langle a_{r,\mathrm{maré}}\rangle_\varphi$",
    "al": r"Intensidade da componente latitudinal média $|\langle a_\lambda\rangle_\varphi|$",
    "at": r"Intensidade tangencial $\|a_t\|_{\mathrm{RMS}}$",
    "am": r"Intensidade total $\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}$",
}

ROTULOS_CB = {
    "ar": r"$\langle a_{r,\mathrm{maré}}\rangle_\varphi$ ($10^{-10}$ m s$^{-2}$)",
    "al": r"$|\langle a_\lambda\rangle_\varphi|$ ($10^{-10}$ m s$^{-2}$)",
    "at": r"$\|a_t\|_{\mathrm{RMS}}$ ($10^{-10}$ m s$^{-2}$)",
    "am": r"$\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}$ ($10^{-10}$ m s$^{-2}$)",
}


def argumentos() -> argparse.Namespace:
    raiz = cfg.MAPAS
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--efemerides", type=Path, default=cfg.EFEMERIDES)
    parser.add_argument("--sam", type=Path, default=cfg.SAM)
    parser.add_argument("--inicio", type=int, default=1874)
    parser.add_argument("--fim", type=int, default=2026, help="ultimo ano incluido")
    parser.add_argument("--lat-max", type=float, default=50.0)
    parser.add_argument("--passo-lat", type=float, default=0.1)
    parser.add_argument("--longitudes", type=int, default=360)
    parser.add_argument("--bloco-lat", type=int, default=16)
    parser.add_argument("--processos", type=int, default=min(3, os.cpu_count() or 1), help="anos calculados em paralelo")
    parser.add_argument("--raios", nargs="+", choices=tuple(RAIOS), default=["tac", "foto"])
    parser.add_argument("--saida", type=Path, default=cfg.pasta_saida("Mapas de aceleração de maré"))
    parser.add_argument("--intermediarios", type=Path, default=cfg.MAPAS)
    parser.add_argument("--somente-calculo", action="store_true")
    parser.add_argument(
        "--somente-saidas",
        action="store_true",
        help="nao recalcula os anos; apenas recria figuras e tabelas a partir do NPZ mensal existente",
    )
    parser.add_argument("--forcar", action="store_true")
    parser.add_argument("--manter-checkpoints", action="store_true")
    parser.add_argument("--sufixo", default="")
    parser.add_argument("--sem-tiff", action="store_true")
    return parser.parse_args()


def jd_gregoriano(ano: int, mes: int, dia: int) -> float:
    return dt.date(ano, mes, dia).toordinal() + 1721424.5


def proximo_mes(ano: int, mes: int) -> tuple[int, int]:
    return (ano + 1, 1) if mes == 12 else (ano, mes + 1)


def matriz_equador_solar(ra0: float = 286.13, dec0: float = 63.87) -> np.ndarray:
    a, d = np.radians([ra0, dec0])
    ez = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    ex = np.cross([0.0, 0.0, 1.0], ez)
    ex /= np.linalg.norm(ex)
    ey = np.cross(ez, ex)
    return np.vstack([ex, ey, ez])


def posicoes_heliocentricas(kernel: SPK, jd: np.ndarray, rotacao: np.ndarray) -> np.ndarray:
    sol = kernel[0, 10].compute(jd)
    return np.array(
        [((kernel[0, i + 1].compute(jd) - sol).T * 1e3) @ rotacao.T for i in range(8)],
        dtype=float,
    )


def bases_esfericas(latitudes: np.ndarray, longitudes: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    lam = np.radians(latitudes)[:, None]
    phi = np.radians(longitudes)[None, :]
    cl, sl = np.cos(lam), np.sin(lam)
    cp, sp = np.cos(phi), np.sin(phi)
    er = np.stack(
        [np.broadcast_to(cl * cp, (len(latitudes), len(longitudes))),
         np.broadcast_to(cl * sp, (len(latitudes), len(longitudes))),
         np.broadcast_to(sl, (len(latitudes), len(longitudes)))], axis=-1
    )
    el = np.stack(
        [np.broadcast_to(-sl * cp, er.shape[:2]),
         np.broadcast_to(-sl * sp, er.shape[:2]),
         np.broadcast_to(cl, er.shape[:2])], axis=-1
    )
    ef = np.stack(
        [np.broadcast_to(-sp, er.shape[:2]),
         np.broadcast_to(cp, er.shape[:2]),
         np.zeros(er.shape[:2])], axis=-1
    )
    return er, el, ef


def grandezas_diarias_multiraio(
    posicoes: np.ndarray,
    raios: list[str],
    bases: tuple[np.ndarray, np.ndarray, np.ndarray],
) -> dict[str, dict[str, np.ndarray]]:
    """Retorna dia x latitude para todos os raios, reutilizando as projecoes."""
    er, el, ef = bases
    forma = (posicoes.shape[1], er.shape[0], er.shape[1])
    acumulados = {
        nome: {q: np.zeros(forma, dtype=float) for q in ("ar", "al", "af")}
        for nome in raios
    }

    for ip in range(8):
        p = posicoes[ip]
        x = p[:, 0, None, None]
        y = p[:, 1, None, None]
        z = p[:, 2, None, None]
        r2 = (p * p).sum(axis=1)[:, None, None]
        r3i = r2 ** -1.5
        c = x * er[None, :, :, 0] + y * er[None, :, :, 1] + z * er[None, :, :, 2]
        proj_l = x * el[None, :, :, 0] + y * el[None, :, :, 1] + z * el[None, :, :, 2]
        proj_f = x * ef[None, :, :, 0] + y * ef[None, :, :, 1]
        for nome in raios:
            raio = RAIOS[nome]
            d3i = (r2 - 2.0 * raio * c + raio * raio) ** -1.5
            fator = GM[ip] * (d3i - r3i)
            acumulados[nome]["ar"] += fator * c - GM[ip] * raio * d3i
            acumulados[nome]["al"] += fator * proj_l
            acumulados[nome]["af"] += fator * proj_f

    saida: dict[str, dict[str, np.ndarray]] = {}
    for nome, comp in acumulados.items():
        ar, al, af = comp["ar"], comp["al"], comp["af"]
        saida[nome] = {
            "ar": ar.mean(axis=2),
            "al": al.mean(axis=2),
            "at": np.sqrt((al * al + af * af).mean(axis=2)),
            "am": np.sqrt((ar * ar + al * al + af * af).mean(axis=2)),
        }
    return saida


def calcular_ano(
    kernel: SPK,
    ano: int,
    latitudes: np.ndarray,
    longitudes: np.ndarray,
    raios: list[str],
    bloco_lat: int,
    verbose: bool = True,
) -> dict[str, np.ndarray]:
    saida = {f"{q}_{r}": np.empty((12, len(latitudes))) for r in raios for q in ("ar", "al", "at", "am")}
    rotacao = matriz_equador_solar()
    blocos = []
    for i0 in range(0, len(latitudes), bloco_lat):
        i1 = min(i0 + bloco_lat, len(latitudes))
        blocos.append((i0, i1, bases_esfericas(latitudes[i0:i1], longitudes)))

    for mes in range(1, 13):
        an, mn = proximo_mes(ano, mes)
        jd = np.arange(jd_gregoriano(ano, mes, 1), jd_gregoriano(an, mn, 1), dtype=float)
        posicoes = posicoes_heliocentricas(kernel, jd, rotacao)
        for i0, i1, bases in blocos:
            todos = grandezas_diarias_multiraio(posicoes, raios, bases)
            for nome_raio, diario in todos.items():
                for q, valores in diario.items():
                    saida[f"{q}_{nome_raio}"][mes - 1, i0:i1] = valores.mean(axis=0)
        if verbose:
            print(f"  {ano}-{mes:02d} concluido", flush=True)
    return saida


def calcular_e_salvar_ano(tarefa: tuple[str, str, int, np.ndarray, np.ndarray, list[str], int]) -> int:
    """Trabalhador independente: abre a DE440 e grava um cache anual."""
    bsp, arq, ano, latitudes, longitudes, raios, bloco_lat = tarefa
    kernel = SPK.open(bsp)
    try:
        resultado = calcular_ano(kernel, ano, latitudes, longitudes, raios, bloco_lat, verbose=False)
        np.savez_compressed(arq, **resultado)
    finally:
        kernel.close()
    return ano


def arquivo_mensal(args: argparse.Namespace) -> Path:
    tag = f"_{args.sufixo}" if args.sufixo else ""
    return args.intermediarios / f"mapas_mare_mensais_{args.inicio}_{args.fim}{tag}.npz"


def calcular(args: argparse.Namespace) -> Path:
    args.intermediarios.mkdir(parents=True, exist_ok=True)
    final = arquivo_mensal(args)
    if final.exists() and not args.forcar:
        print(f"Arquivo mensal existente: {final}")
        return final
    cache = args.intermediarios / "cache_anuais"
    if args.sufixo:
        cache = cache / args.sufixo
    cache.mkdir(parents=True, exist_ok=True)
    bsp = args.efemerides / "de440.bsp"
    if not bsp.exists():
        raise FileNotFoundError(f"Efemeride nao encontrada: {bsp}")

    latitudes = np.round(
        np.arange(-args.lat_max, args.lat_max + args.passo_lat / 2.0, args.passo_lat), 10
    )
    longitudes = np.arange(args.longitudes, dtype=float) * 360.0 / args.longitudes
    anos = np.arange(args.inicio, args.fim + 1, dtype=int)

    tarefas = []
    for ano in anos:
        arq = cache / f"{ano}.npz"
        if arq.exists() and not args.forcar:
            print(f"{ano}: cache existente")
            continue
        tarefas.append((str(bsp), str(arq), int(ano), latitudes, longitudes, args.raios, args.bloco_lat))

    if tarefas and args.processos > 1:
        print(f"Calculando {len(tarefas)} anos com {args.processos} processos.")
        # Cada ano usa matrizes tridimensionais grandes. Reiniciar o trabalhador
        # após uma tarefa impede a retenção de memória entre anos em execuções longas.
        with ProcessPoolExecutor(
            max_workers=args.processos,
            max_tasks_per_child=1,
        ) as executor:
            futuros = {executor.submit(calcular_e_salvar_ano, tarefa): tarefa[2] for tarefa in tarefas}
            for futuro in as_completed(futuros):
                ano = futuro.result()
                print(f"{ano}: concluido", flush=True)
    elif tarefas:
        kernel = SPK.open(str(bsp))
        try:
            for tarefa in tarefas:
                _, arq, ano, *_ = tarefa
                print(f"{ano}: calculando")
                res = calcular_ano(kernel, ano, latitudes, longitudes, args.raios, args.bloco_lat)
                np.savez_compressed(arq, **res)
        finally:
            kernel.close()

    partes = [np.load(cache / f"{ano}.npz") for ano in anos]
    tempo = np.array([ano + (mes - 0.5) / 12.0 for ano in anos for mes in range(1, 13)])
    metadados = dict(
        ano=tempo,
        lat=latitudes,
        longitudes=longitudes,
        passo_lat=np.array(args.passo_lat),
        raio_tac=np.array(RAIOS["tac"]),
        raio_foto=np.array(RAIOS["foto"]),
    )
    for chave in partes[0].files:
        metadados[chave] = np.concatenate([p[chave] for p in partes], axis=0)
    np.savez_compressed(final, **metadados)
    for parte in partes:
        parte.close()
    if not args.manter_checkpoints:
        raiz = cfg.MAPAS
        if not cache.resolve().is_relative_to(raiz.resolve()):
            raise ValueError(cache)
        shutil.rmtree(cache)
    print(f"Arquivo mensal: {final}")
    return final


def ler_borboleta(caminho: Path) -> dict[str, np.ndarray]:
    if not caminho.exists():
        raise FileNotFoundError(f"Arquivo de manchas nao encontrado: {caminho}")
    valores = np.array(caminho.read_text(encoding="utf-8", errors="ignore").replace(",", " ").split(), float)
    matriz = valores.reshape(-1, 51)
    cr = matriz[:, 0].astype(int)
    area = matriz[:, 1:]
    if not np.all(np.diff(cr) == 1):
        raise ValueError("A serie de Hathaway possui rotacoes de Carrington ausentes ou fora de ordem.")
    jd_inicio = 2398140.2270 + 27.2752316 * cr
    jd_centro = jd_inicio + 27.2752316 / 2.0
    ano = 2000.0 + (jd_centro - 2451544.5) / 365.2425
    sen_bordas = np.linspace(-1.0, 1.0, 51)
    sen_centro = 0.5 * (sen_bordas[:-1] + sen_bordas[1:])
    return {"ano": ano, "lat": np.degrees(np.arcsin(sen_centro)), "area": area, "cr": cr}


def valores_nas_manchas(
    campo_lat_tempo: np.ndarray,
    tempo: np.ndarray,
    latitudes: np.ndarray,
    borboleta: dict[str, np.ndarray],
) -> np.ndarray:
    it = np.clip(np.searchsorted(tempo, borboleta["ano"]), 0, len(tempo) - 1)
    il = np.clip(np.rint((borboleta["lat"] - latitudes[0]) / (latitudes[1] - latitudes[0])).astype(int), 0, len(latitudes) - 1)
    return campo_lat_tempo[il[None, :], it[:, None]]


def grafico_mapa(
    destino: Path,
    tempo: np.ndarray,
    latitudes: np.ndarray,
    campo: np.ndarray,
    grandeza: str,
    raio: str,
    borboleta: dict[str, np.ndarray],
    com_manchas: bool,
    tiff: bool = True,
) -> None:
    mostrar = np.abs(campo) if grandeza == "al" else campo
    cfg.configurar_graficos()
    fig, ax = plt.subplots(figsize=(190/25.4, 92/25.4))
    fig.subplots_adjust(left=.075,right=.91,bottom=.19,top=.90)
    if grandeza == "ar":
        norma = TwoSlopeNorm(vmin=float(np.nanmin(mostrar)), vcenter=0.0, vmax=float(np.nanmax(mostrar)))
        pc = ax.pcolormesh(tempo, latitudes, mostrar, cmap=CORES[grandeza], norm=norma, shading="nearest", rasterized=True)
        ax.contour(tempo, latitudes, mostrar, levels=[0.0], colors="black", linewidths=0.8)
    else:
        pc = ax.pcolormesh(tempo, latitudes, mostrar, cmap=CORES[grandeza], vmin=0.0, vmax=float(np.nanmax(mostrar)), shading="nearest", rasterized=True)

    handles: list[Line2D] = []
    if com_manchas:
        dentro = (borboleta["ano"] >= tempo[0] - 1 / 24) & (borboleta["ano"] <= tempo[-1] + 1 / 24)
        tb = borboleta["ano"][dentro]
        ab = borboleta["area"][dentro]
        ii, kk = np.nonzero(ab > 0)
        area = ab[ii, kk]
        ax.scatter(tb[ii], borboleta["lat"][kk], s=0.6 * np.sqrt(area), c="#111111", alpha=0.55, lw=0, rasterized=True, zorder=3)
        handles.extend(
            [Line2D([], [], ls="", marker="o", ms=np.sqrt(0.6 * np.sqrt(a)), mfc="#111111", mec="none", alpha=0.7, label=f"{a} MSH") for a in (10, 100, 1000)]
        )

    if grandeza == "ar":
        handles.append(Line2D([], [], color="black", lw=0.8, label=r"$\langle a_{r,\mathrm{maré}}\rangle_\varphi=0$ (±35,3°)"))
    if grandeza == "al":
        ax.contour(tempo, latitudes, campo, levels=[0.0], colors="#e65100", linewidths=0.8)
        handles.append(Line2D([], [], color="#e65100", lw=0.8, label=r"$\langle a_\lambda\rangle_\varphi=0$"))

    ax.axhline(0.0, color="#333333", ls="--", lw=0.8)
    for valor in (-45, -30, -15, 15, 30, 45):
        if latitudes.min() <= valor <= latitudes.max():
            ax.axhline(valor, color="#555555", ls=":", lw=0.5)
    ax.set_xlim(tempo[0], tempo[-1])
    ax.set_ylim(latitudes[0], latitudes[-1])
    ax.set_yticks(np.arange(np.ceil(latitudes[0] / 5) * 5, latitudes[-1] + 1, 5))
    ax.set_xlabel("Ano", fontsize=9, labelpad=6)
    ax.set_ylabel("Latitude solar (°)", fontsize=9, labelpad=6)
    ax.tick_params(axis="both", labelsize=7)
    ax.grid(False)
    if com_manchas:
        rotulo = {
            "ar": r"Aceleração de maré radial ($a_{r,\mathrm{maré}}$)",
            "al": r"Aceleração de maré latitudinal ($|\langle a_\lambda\rangle_\varphi|$)",
            "at": r"Aceleração de maré tangencial ($\|a_t\|_{\mathrm{RMS}}$)",
            "am": r"Aceleração de maré total ($\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}$)",
        }[grandeza]
        raio_texto = f"{RAIOS[raio] / R_SOL:.2f}".replace(".", "{,}")
        intervalo = f"{int(np.floor(tempo[0]))}–{int(np.floor(tempo[-1]))}"
        titulo = f"{rotulo} × área de manchas — (${raio_texto}\\,R_\\odot$) ({intervalo})"
    else:
        local = r"tacoclina, R = 0,70 R$_\odot$" if raio == "tac" else r"fotosfera, R = 1,00 R$_\odot$"
        titulo = f"{TITULOS[grandeza]} ({local})"
    ax.set_title(titulo, fontsize=9, pad=10)
    cb = fig.colorbar(pc, ax=ax, pad=0.012, fraction=0.035)
    cb.set_label(ROTULOS_CB[grandeza], fontsize=8, labelpad=4)
    cb.ax.tick_params(labelsize=7)
    if handles:
        ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=len(handles), frameon=True, fontsize=7)
    cfg.salvar_grafico(fig, destino, mixed=True, tiff=tiff)
    plt.close(fig)


def gerar_figuras_e_tabela(args: argparse.Namespace, arquivo: Path) -> None:
    graficos = args.saida
    tabelas = args.saida
    graficos.mkdir(parents=True, exist_ok=True)
    tabelas.mkdir(parents=True, exist_ok=True)
    z = np.load(arquivo)
    tempo, latitudes = z["ano"], z["lat"]
    borboleta_completa = ler_borboleta(args.sam)
    periodo = (borboleta_completa["ano"] >= tempo[0] - 1 / 24) & (borboleta_completa["ano"] <= tempo[-1] + 1 / 24)
    borboleta = {
        "ano": borboleta_completa["ano"][periodo],
        "lat": borboleta_completa["lat"],
        "area": borboleta_completa["area"][periodo],
        "cr": borboleta_completa["cr"][periodo],
    }
    prefixos = {"ar": "F01_ar_radial", "al": "F02_al_latitudinal", "at": "F03_at_tangencial", "am": "F04_am_total"}
    linhas: list[dict[str, object]] = []

    area_total = float(borboleta["area"].sum())
    dentro_no = np.abs(borboleta["lat"]) < LAT_NO_RADIAL
    fracao_no = float(borboleta["area"][:, dentro_no].sum() / area_total)

    for raio in args.raios:
        for grandeza in ("ar", "al", "at", "am"):
            chave = f"{grandeza}_{raio}"
            if chave not in z.files:
                continue
            campo = z[chave].T * 1e10
            campo_exibido = np.abs(campo) if grandeza == "al" else campo
            amostras = valores_nas_manchas(campo_exibido, tempo, latitudes, borboleta)
            pesos = borboleta["area"]
            serie_pond = np.sum(amostras * pesos, axis=1) / np.where(pesos.sum(axis=1) > 0, pesos.sum(axis=1), np.nan)
            linhas.append(
                {
                    "raio": raio,
                    "grandeza": grandeza,
                    "min_mapa_1e-10": float(np.nanmin(campo_exibido)),
                    "max_mapa_1e-10": float(np.nanmax(campo_exibido)),
                    "media_ponderada_manchas_1e-10": float(np.nanmean(serie_pond)),
                    "min_ponderada_manchas_1e-10": float(np.nanmin(serie_pond)),
                    "max_ponderada_manchas_1e-10": float(np.nanmax(serie_pond)),
                    "fracao_area_manchas_abs_lat_menor_35_26": fracao_no,
                }
            )
            for manchas in (False, True):
                nome = f"{prefixos[grandeza]}_{raio}{'_borboleta' if manchas else ''}"
                grafico_mapa(graficos / nome, tempo, latitudes, campo, grandeza, raio, borboleta, manchas, tiff=not args.sem_tiff)
                print(f"Figura: {nome}")

    cfg.salvar_tabela(pd.DataFrame(linhas),tabelas,'Resumo dos mapas',
        'Maré diferencial exata; DE440, oito planetas, 360 longitudes e média mensal. '
        'SAM por rotação de Carrington, 50 faixas uniformes em seno da latitude. '
        'Na sobreposição, preservam-se as épocas centrais de Carrington. A amostragem do campo nos pontos das manchas usa busca temporal e latitude mais próxima, conforme a implementação.')


def main() -> None:
    args = argumentos()
    if args.fim < args.inicio:
        raise ValueError("--fim deve ser maior ou igual a --inicio")
    if args.longitudes < 4:
        raise ValueError("Use pelo menos quatro longitudes.")
    if args.somente_saidas:
        final = arquivo_mensal(args)
        if not final.exists():
            raise FileNotFoundError(f"Arquivo mensal nao encontrado: {final}")
    else:
        final = calcular(args)
    if not args.somente_calculo:
        gerar_figuras_e_tabela(args, final)


if __name__ == "__main__":
    main()
