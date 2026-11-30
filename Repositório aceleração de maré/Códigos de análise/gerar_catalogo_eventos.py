"""Gera o catálogo astronômico VTJ utilizado nas análises de flares e EMCs.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: DE440, resolução diária e vetores heliocêntricos tridimensionais no referencial equatorial solar; melhor eixo não orientado ponderado por GM/r³; tolerâncias A/O de 2,5°, 5° e 10° e Q de 2,5° e 5°; episódios consecutivos representados pelo menor desvio; datas representativas de 1996-01-01 a 2026-10-30.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
import argparse
import math
import os
from pathlib import Path
from typing import Dict, List, Optional, Tuple
import tempfile
import numpy as np
import pandas as pd
from jplephem.spk import SPK
import configuracao as cfg

SOLAR_POLE_RA_DEG=286.13
SOLAR_POLE_DEC_DEG=63.87
TOLERANCES=[2.5,5.,10.]
GM={'Venus':324858.592000e9,'Terra':398600.435507e9,'Jupiter':126712764.100000e9}
AOQ_BODIES=['Venus','Terra','Jupiter']
START=pd.Timestamp('1996-01-01')
END=pd.Timestamp('2026-10-30')

def gregorian_to_jd(year: int, month: int, day: float = 1.0) -> float:
    """Calendário gregoriano proléptico -> Julian Day. Adequado ao intervalo moderno."""
    y = year
    m = month
    if m <= 2:
        y -= 1
        m += 12
    A = math.floor(y / 100)
    B = 2 - A + math.floor(A / 4)
    return (
        math.floor(365.25 * (y + 4716))
        + math.floor(30.6001 * (m + 1))
        + day + B - 1524.5
    )


def jd_to_gregorian(jd: float) -> Tuple[int, int, int, float]:
    """Julian Day -> (ano, mês, dia, fração do dia), Meeus, calendário gregoriano."""
    z = int(math.floor(jd + 0.5))
    f = (jd + 0.5) - z
    alpha = int((z - 1867216.25) / 36524.25)
    a = z + 1 + alpha - alpha // 4
    b = a + 1524
    c = int((b - 122.1) / 365.25)
    d = int(365.25 * c)
    e = int((b - d) / 30.6001)
    dayf = b - d - int(30.6001 * e) + f
    day = int(math.floor(dayf))
    frac = dayf - day
    month = e - 1 if e < 14 else e - 13
    year = c - 4716 if month > 2 else c - 4715
    return year, month, day, frac


def is_leap(year: int) -> bool:
    return year % 4 == 0 and (year % 100 != 0 or year % 400 == 0)


def jd_to_decimal_year(jd: float) -> float:
    y, m, d, frac = jd_to_gregorian(jd)
    month_days = [31, 29 if is_leap(y) else 28, 31, 30, 31, 30, 31, 31, 30, 31, 30, 31]
    doy0 = sum(month_days[:m-1]) + (d - 1) + frac
    return y + doy0 / (366.0 if is_leap(y) else 365.0)


def jd_to_datestr(jd: float) -> str:
    y, m, d, frac = jd_to_gregorian(jd)
    hh = int(frac * 24)
    mm = int(round((frac * 24 - hh) * 60))
    if mm == 60:
        hh += 1
        mm = 0
    return f"{y:04d}-{m:02d}-{d:02d} {hh:02d}:{mm:02d}"


def tolerance_class(score_deg: float, prefix: str) -> Optional[str]:
    for t in TOLERANCES:
        if score_deg <= t + 1e-12:
            tag = "2" if t == 2.5 else str(int(t))
            return f"{prefix}{tag}"
    return None


def solar_rotation_matrix() -> np.ndarray:
    """Matriz R: vetor_solar = R @ vetor_ICRF."""
    ra = np.radians(SOLAR_POLE_RA_DEG)
    dec = np.radians(SOLAR_POLE_DEC_DEG)
    ez = np.array([
        np.cos(dec) * np.cos(ra),
        np.cos(dec) * np.sin(ra),
        np.sin(dec),
    ], dtype=float)
    ez /= np.linalg.norm(ez)
    ex = np.cross(np.array([0.0, 0.0, 1.0]), ez)
    ex /= np.linalg.norm(ex)
    ey = np.cross(ez, ex)
    ey /= np.linalg.norm(ey)
    return np.vstack([ex, ey, ez])


def unit_vectors_and_q(positions: Dict[str, np.ndarray], bodies: List[str]):
    nvec = {}
    q = {}
    dist = {}
    for b in bodies:
        r = np.asarray(positions[b], dtype=float)
        d = np.linalg.norm(r, axis=1)
        n = r / d[:, None]
        nvec[b] = n
        dist[b] = d
        q[b] = GM[b] / d**3
    return nvec, q, dist


def axis_best_fit(vectors: np.ndarray, weights: np.ndarray) -> Tuple[np.ndarray, np.ndarray, float, np.ndarray]:
    """
    Melhor eixo NÃO ORIENTADO para vetores unitários, ponderado por q=GM/r^3.
    Como maré é quadrupolar, n e -n representam o mesmo eixo.
    Retorna eixo, desvios individuais em graus, maior desvio e sinais relativos ao eixo.
    """
    w = np.asarray(weights, dtype=float)
    w = w / np.sum(w)
    A = np.einsum("i,ij,ik->jk", w, vectors, vectors)
    vals, vecs = np.linalg.eigh(A)
    axis = vecs[:, np.argmax(vals)]
    dots = vectors @ axis
    dev = np.degrees(np.arccos(np.clip(np.abs(dots), -1.0, 1.0)))
    signs = np.where(dots >= 0, 1, -1)
    return axis, dev, float(np.max(dev)), signs


def axis_angle_deg(a: np.ndarray, b: np.ndarray) -> float:
    """Ângulo entre EIXOS (0..90°), não entre vetores orientados."""
    c = abs(float(np.dot(a, b))) / (np.linalg.norm(a)*np.linalg.norm(b))
    return math.degrees(math.acos(np.clip(c, -1.0, 1.0)))


def canonical_partition(names: List[str], signs: np.ndarray) -> Tuple[Tuple[str,...], Tuple[str,...]]:
    g1 = tuple(sorted([n for n,s in zip(names, signs) if s > 0]))
    g2 = tuple(sorted([n for n,s in zip(names, signs) if s < 0]))
    return tuple(sorted([g1, g2], key=lambda x: (len(x), x)))


def partition_label(part: Tuple[Tuple[str,...], Tuple[str,...]]) -> str:
    a, b = part
    if len(a) == 0 or len(b) == 0:
        return "todos_mesmo_lado"
    return "+".join(a) + "_vs_" + "+".join(b)


def group_continuous_hits(hits: pd.DataFrame, step_days: float) -> pd.DataFrame:
    """Converte amostras consecutivas em uma linha por evento; representante = menor ScoreDeg."""
    if hits.empty:
        return hits.copy()
    rows = []
    event_id = 1
    max_gap = step_days * 1.51

    for (fam, subtype), g in hits.groupby(["Family","Subtype"], sort=False):
        g = g.sort_values("JD").reset_index(drop=True)
        split = np.r_[True, np.diff(g["JD"].values) > max_gap]
        grp = np.cumsum(split)
        for _, ev in g.groupby(grp):
            j = ev["ScoreDeg"].astype(float).idxmin()
            rep = ev.loc[j].to_dict()
            start = float(ev["JD"].min())
            end = float(ev["JD"].max())
            rep.update({
                "Event_ID": event_id,
                "Inicio_JD": start,
                "Fim_JD": end,
                "Duracao_dias": (end-start)+step_days,
                "N_amostras": len(ev),
                "Data_inicio": jd_to_datestr(start),
                "Data_representativa": jd_to_datestr(float(rep["JD"])),
                "Data_fim": jd_to_datestr(end),
                "AnoDecimal": jd_to_decimal_year(float(rep["JD"])),
            })
            rows.append(rep)
            event_id += 1

    out = pd.DataFrame(rows).sort_values("JD").reset_index(drop=True)
    return out


def detectar_amostras(jd, positions):
    nvec, q, _ = unit_vectors_and_q(positions, AOQ_BODIES)
    hits = []

    for i in range(len(jd)):
        vs = np.vstack([nvec[b][i] for b in AOQ_BODIES])
        ws = np.array([q[b][i] for b in AOQ_BODIES])
        axis, devs, score, signs = axis_best_fit(vs, ws)
        if score <= 10.0:
            part = canonical_partition(AOQ_BODIES, signs)
            same_side = len(part[0]) == 0 or len(part[1]) == 0
            family = "ALINHAMENTO" if same_side else "OPOSICAO"
            prefix = "A" if same_side else "O"
            hits.append({"JD": jd[i], "Family": family, "Subtype": partition_label(part),
                         "Classificacao": tolerance_class(score, prefix), "ScoreDeg": score,
                         "Desvio_V_deg": devs[0], "Desvio_T_deg": devs[1], "Desvio_J_deg": devs[2]})

        for singleton in AOQ_BODIES:
            pair = [b for b in AOQ_BODIES if b != singleton]
            vp = np.vstack([nvec[b][i] for b in pair])
            wp = np.array([q[b][i] for b in pair])
            pair_axis, _, pair_spread, _ = axis_best_fit(vp, wp)
            qdev = abs(90.0 - axis_angle_deg(pair_axis, nvec[singleton][i]))
            score_q = max(pair_spread, qdev)
            if score_q <= 5.0:
                hits.append({"JD": jd[i], "Family": "QUADRATURA",
                             "Subtype": f"PAR_{'+'.join(pair)}_vs_{singleton}",
                             "Classificacao": tolerance_class(score_q, "Q"), "ScoreDeg": score_q,
                             "ClusterSpreadDeg": pair_spread, "QuadratureDeviationDeg": qdev})

    return pd.DataFrame(hits).sort_values(["Family", "Subtype", "JD"]).reset_index(drop=True)


def posicoes_solares(kernel,jd):
    rotation=solar_rotation_matrix()
    sun=kernel[0,10].compute(jd)
    result={}
    for name,target in [('Venus',2),('Terra',3),('Jupiter',5)]:
        position=kernel[0,target].compute(jd)
        if name=='Terra':
            position=position+kernel[3,399].compute(jd)
        result[name]=(rotation@((position-sun)*1000.)).T
    return result


def construir_catalogo(ephemeris):
    ephemeris=Path(ephemeris)
    if not ephemeris.is_file():
        raise FileNotFoundError(f'Efeméride ausente: {ephemeris}. Defina MARE_EFEMERIDES_DIR no CMD ou use --efemeride.')
    try:
        kernel=SPK.open(str(ephemeris))
    except Exception as error:
        raise RuntimeError(f'Não foi possível abrir {ephemeris}. Confira se de440.bsp está completo e válido.') from error
    try:
        first=gregorian_to_jd(START.year,START.month,START.day)
        last=gregorian_to_jd(END.year,END.month,END.day)+1.0
        epochs=np.arange(first,last+.1,1.)
        positions=posicoes_solares(kernel,epochs)
        samples=detectar_amostras(epochs,positions)
        episodes=group_continuous_hits(samples,1.)
    finally:
        kernel.close()
    family={'ALINHAMENTO':'Alinhamento','OPOSICAO':'Oposição','QUADRATURA':'Quadratura'}
    episodes['Familia']=episodes.Family.map(family)
    episodes['date']=pd.to_datetime(episodes.Data_representativa)
    episodes['Classe']=episodes.Classificacao
    episodes=episodes[episodes.date.between(START,END)].sort_values('date').reset_index(drop=True)
    episodes['Ciclo']=np.nan
    episodes['Fase']=np.nan
    episodes['cenario']='Júpiter Vênus Terra'
    return episodes[['date','Familia','Classe','ScoreDeg','Ciclo','Fase','Subtype','cenario',
                     'Data_inicio','Data_fim','Duracao_dias','N_amostras']]


def executar(ephemeris=None,destination=None):
    ephemeris=Path(ephemeris) if ephemeris else cfg.EFEMERIDES/'de440.bsp'
    destination=Path(destination) if destination else cfg.EVENTOS/'catalogo_eventos_JVT.csv'
    catalog=construir_catalogo(ephemeris)
    destination.parent.mkdir(parents=True,exist_ok=True)
    fd,name=tempfile.mkstemp(prefix='.catalogo_',suffix='.csv',dir=destination.parent)
    os.close(fd)
    temporary=Path(name)
    try:
        catalog.to_csv(temporary,index=False,encoding='utf-8-sig')
        os.replace(temporary,destination)
    finally:
        if temporary.exists():
            temporary.unlink()
    print(f'Catálogo gerado: {destination}',flush=True)
    print(catalog.Familia.value_counts().to_string(),flush=True)
    print(f'Total: {len(catalog)} episódios.',flush=True)
    return catalog


def main():
    parser=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--efemeride',type=Path,default=cfg.EFEMERIDES/'de440.bsp')
    parser.add_argument('--saida',type=Path,default=cfg.EVENTOS/'catalogo_eventos_JVT.csv')
    args=parser.parse_args()
    executar(args.efemeride,args.saida)


if __name__=='__main__':
    main()
