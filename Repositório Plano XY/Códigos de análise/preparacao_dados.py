"""Extrai e alinha as nove grandezas do MIS planar às cadências solares.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: DE440/DE441 em referencial equatorial solar fixo; médias diárias para calendário mensal; derivadas da velocidade por cinco pontos; módulos antes das médias; filtros Butterworth de ordem 6 e fase zero, cortes de 2 e 20 anos.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
from jplephem.spk import SPK
from scipy.signal import butter, sosfiltfilt
from scipy.interpolate import PchipInterpolator
import configuracao as cfg

RSUN, MSUN, DAY = 695700e3, 1.9885e30, 86400.0
RA, DEC = np.deg2rad(286.13), np.deg2rad(63.87)
ez = np.array([np.cos(DEC)*np.cos(RA), np.cos(DEC)*np.sin(RA), np.sin(DEC)])
ex = np.cross([0., 0., 1.], ez)
ex /= np.linalg.norm(ex)
ey = np.cross(ez, ex)
ey /= np.linalg.norm(ey)
ROT = np.vstack([ex, ey, ez])
VARS = ["L_z_kg_m2_s", "tau_z_N_m", "r_perp_Rsun", "a_perp_m_s2", "a_r_m_s2", "j_perp_m_s3", "abs_L_z_kg_m2_s", "abs_tau_z_N_m", "abs_a_r_m_s2"]

def jd(y, m, d):
    yy, mm = (int(y), int(m))
    if mm <= 2:
        yy, mm = (yy - 1, mm + 12)
    greg = (int(y), int(m), float(d)) >= (1582, 10, 15.0)
    a = np.floor(yy / 100.0)
    b = 2 - a + np.floor(a / 4.0) if greg else 0.0
    return float(np.floor(365.25 * (yy + 4716)) + np.floor(30.6001 * (mm + 1)) + d + b - 1524.5)

def month_orbit(kernel_path: Path, y0: int, m0: int, y1: int, m1: int, outpath: Path):
    kernel = SPK.open(str(kernel_path))
    segs = [s for s in kernel.segments if s.center == 0 and s.target == 10]
    if not segs:
        raise RuntimeError(f'Segmento Sol-BSS ausente: {kernel_path}')
    seg = max(segs, key=lambda s: s.end_jd - s.start_jd)
    labels = []
    yy, mm = (y0, m0)
    while (yy, mm) <= (y1, m1):
        labels.append((yy, mm))
        mm += 1
        if mm == 13:
            yy += 1
            mm = 1
    ey, em = labels[-1]
    em += 1
    if em == 13:
        ey += 1
        em = 1
    edges = np.array([jd(y, m, 1) for y, m in labels] + [jd(ey, em, 1)])
    if edges[0] < seg.start_jd or edges[-1] > seg.end_jd:
        raise ValueError(f'Intervalo {y0}..{y1} excede {kernel_path.name}')
    rows = []
    block = 120
    for left in range(0, len(labels), block):
        right = min(left + block, len(labels))
        lo, hi = (edges[left], edges[right])
        times = np.arange(lo + 0.5, hi + 0.5, 1.0, dtype=np.float64)
        padded = np.r_[times[0] - 2, times[0] - 1, times, times[-1] + 1, times[-1] + 2]
        p_km, v_kmday = seg.compute_and_differentiate(padded)
        pos = np.asarray(p_km).T * 1000.0 @ ROT.T
        vel = np.asarray(v_kmday).T * 1000.0 / DAY @ ROT.T
        acc = (vel[:-4] - 8 * vel[1:-3] + 8 * vel[3:-1] - vel[4:]) / (12 * DAY)
        jerk = (-vel[:-4] + 16 * vel[1:-3] - 30 * vel[2:-2] + 16 * vel[3:-1] - vel[4:]) / (12 * DAY ** 2)
        pos = pos[2:-2]
        vel = vel[2:-2]
        month_idx = np.searchsorted(edges[left:right + 1], times, side='right') - 1
        for j in range(right - left):
            mask = month_idx == j
            if not mask.any():
                raise ValueError(f'Mês sem amostras: {labels[left + j]}')
            pp, vv, aa, jj = (pos[mask], vel[mask], acc[mask], jerk[mask])
            x, y = (pp[:, 0], pp[:, 1])
            vx, vy = (vv[:, 0], vv[:, 1])
            ax, ay = (aa[:, 0], aa[:, 1])
            radius = np.hypot(x, y)
            lz = MSUN * (x * vy - y * vx)
            ar = (x * ax + y * ay) / radius
            aperp = np.hypot(ax, ay)
            tau = MSUN * (x * ay - y * ax)
            vals = [lz.mean(), tau.mean(), (radius / RSUN).mean(), aperp.mean(), ar.mean(), np.hypot(jj[:, 0], jj[:, 1]).mean(), np.abs(lz).mean(), np.abs(tau).mean(), np.abs(ar).mean()]
            rows.append((labels[left + j][0], labels[left + j][1], *vals))
        if left // block % 100 == 0:
            print(f'{y0}:{left}/{len(labels)} meses consultados', flush=True)
    kernel.close()
    df = pd.DataFrame(rows, columns=['year_astro', 'month', *VARS])
    outpath.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(outpath, index=False)
    print(f'Gravado {outpath} ({len(df)} médias mensais)', flush=True)

def butter_lowpass(a, dt_years, cutoff_years):
    sos = butter(6, 1 / cutoff_years, fs=1 / dt_years, btype='lowpass', output='sos')
    return sosfiltfilt(sos, a, axis=0, padtype=None, padlen=0)

def get_solar():
    som = pd.read_excel(cfg.config_paths_DATASET / 'SOM e Ciclos.xlsx', sheet_name='Dados', usecols=['Ano', 'SSN Medio'])
    y = np.floor(som.Ano).astype(int)
    m = np.rint((som.Ano - y) * 12 + 0.5).astype(int).clip(1, 12)
    som = pd.DataFrame({'year_astro': y, 'month': m, 'solar': som['SSN Medio'], 'decimal_year': y + (m - 0.5) / 12})
    som = som[(som.year_astro >= 1750) & (som.year_astro <= 2026)].reset_index(drop=True)
    sra = pd.read_excel(cfg.config_paths_DATASET / 'SRA.xlsx', sheet_name='NMS_preenchido')
    sra = sra.dropna(subset=['Ano (Astronômico)', 'NMS'])
    sra = pd.DataFrame({'year_astro': sra['Ano (Astronômico)'].astype(int), 'solar': sra.NMS.astype(float)})
    sra = sra[(sra.year_astro >= -996) & (sra.year_astro <= 1899)].copy()
    sra['decimal_year'] = sra.year_astro + 0.5
    srd = pd.read_excel(cfg.config_paths_DATASET / 'SRD.xlsx', sheet_name='Sheet1')
    srd = srd.dropna(subset=['Ano', 'Grupo de M. Médio']).drop_duplicates(subset=['Ano'], keep='first')
    srd = pd.DataFrame({'time_source': srd.Ano.astype(int), 'solar': srd['Grupo de M. Médio'].astype(float)})
    srd['decimal_year'] = srd.time_source.astype(float)
    srd = srd[(srd.time_source >= -6755) & (srd.time_source <= 1885)].copy()
    segments = pd.read_csv(cfg.config_paths_DATASET / 'Segmentos originais SRA.csv').sort_values('astronomical_year')
    if segments.astronomical_year.duplicated().any():
        raise ValueError('Ano duplicado nos segmentos da SRA')
    values = segments.set_index('astronomical_year').solar.reindex(sra.year_astro)
    missing = values.isna()
    interpolation = PchipInterpolator(segments.astronomical_year, segments.solar)
    values.loc[missing] = np.round(interpolation(values.index[missing]), 1)
    np.testing.assert_array_equal(values.to_numpy(), sra.solar.to_numpy())
    return som, sra, srd


def prepare(raw, raw_som, som, sra, srd):
    raw = raw.sort_values(['year_astro', 'month']).reset_index(drop=True)
    raw_som = raw_som.sort_values(['year_astro', 'month']).reset_index(drop=True)
    somxy = som.merge(raw_som, on=['year_astro', 'month'], validate='one_to_one')
    sub = raw[(raw.year_astro >= -1196) & (raw.year_astro <= 2099)].copy()
    sub[VARS] = butter_lowpass(sub[VARS].to_numpy(), 1 / 12, 2)
    ann = sub.groupby('year_astro', as_index=False)[VARS].mean()
    sraxy = sra.merge(ann, on='year_astro', validate='one_to_one')
    sub = raw[(raw.year_astro >= -12260) & (raw.year_astro <= 7389)].copy()
    sub[VARS] = butter_lowpass(sub[VARS].to_numpy(), 1 / 12, 2)
    ann = sub.groupby('year_astro', as_index=False)[VARS].mean()
    ann = ann[(ann.year_astro >= -11760) & (ann.year_astro <= 6889)].copy()
    ann[VARS] = butter_lowpass(ann[VARS].to_numpy(), 1, 20)
    centers = ann.year_astro.to_numpy(float) + 0.5
    out = []
    for row in srd.itertuples(index=False):
        mask = (centers >= row.decimal_year - 5) & (centers < row.decimal_year + 5)
        if mask.sum() != 10:
            raise ValueError(f'Janela decadal incompleta: {row.decimal_year} ({mask.sum()} anos)')
        out.append({'decimal_year': row.decimal_year, 'time_source': row.time_source, 'solar': row.solar, **dict(zip(VARS, ann.loc[mask, VARS].mean().to_numpy()))})
    srdxy = pd.DataFrame(out)
    for tag, df in [('SOM', somxy), ('SRA', sraxy), ('SRD', srdxy)]:
        if not np.isfinite(df[['solar', *VARS]].to_numpy()).all():
            raise ValueError(f'Valores não finitos em {tag}')
        df.to_csv(cfg.config_paths_aligned_path(tag), index=False)
        print(f'{tag}: {len(df)} amostras; {df.decimal_year.min()}–{df.decimal_year.max()}', flush=True)

def run(force=False):
    cfg.config_paths_ensure_directories()
    som, sra, srd = get_solar()
    base441 = cfg.config_paths_CACHE / 'base_mensal_xy_DE441.csv'
    base440 = cfg.config_paths_CACHE / 'base_mensal_xy_DE440_SOM.csv'
    if force or not base441.exists():
        a, b = cfg.config_paths_CACHE / 'parte1.csv', cfg.config_paths_CACHE / 'parte2.csv'
        month_orbit(cfg.config_paths_KERNELS / 'de441_part-1.bsp', -12260, 1, 1969, 6, a)
        month_orbit(cfg.config_paths_KERNELS / 'de441_part-2.bsp', 1969, 7, 7389, 12, b)
        pd.concat([pd.read_csv(a), pd.read_csv(b)], ignore_index=True).to_csv(base441, index=False)
        a.unlink()
        b.unlink()
    if force or not base440.exists():
        month_orbit(cfg.config_paths_KERNELS / 'de440.bsp', 1700, 1, 2076, 12, base440)
    prepare(pd.read_csv(base441), pd.read_csv(base440), som, sra, srd)


def export_workbooks():
    units = {'L_z_kg_m2_s': 'kg m²/s', 'tau_z_N_m': 'N m', 'r_perp_Rsun': 'R☉',
             'a_perp_m_s2': 'm/s²', 'a_r_m_s2': 'm/s²', 'j_perp_m_s3': 'm/s³',
             'abs_L_z_kg_m2_s': 'kg m²/s', 'abs_tau_z_N_m': 'N m', 'abs_a_r_m_s2': 'm/s²'}
    for tag in cfg.config_paths_TAGS:
        source = cfg.config_paths_aligned_path(tag)
        frame = pd.read_csv(source)
        definitions = pd.DataFrame({'coluna': VARS, 'unidade': [units[v] for v in VARS]})
        with pd.ExcelWriter(source.with_suffix('.xlsx'), engine='openpyxl') as writer:
            frame.to_excel(writer, sheet_name='Dados', index=False)
            definitions.to_excel(writer, sheet_name='Unidades', index=False)
            pd.DataFrame({'informacao': ['Referencial equatorial solar fixo, origem no BSS.',
                'Módulos calculados diariamente antes dos filtros e das médias.',
                'Arranque planar: módulo do vetor derivada da aceleração, não derivada do módulo da aceleração.']}).to_excel(writer, sheet_name='Método', index=False)
            for sheet in writer.book:
                sheet.freeze_panes = 'A2'
                sheet.auto_filter.ref = sheet.dimensions
                for column in sheet.columns:
                    length = min(80, max(16, max(len(str(cell.value or '')) for cell in column) + 2))
                    sheet.column_dimensions[column[0].column_letter].width = length


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--reextrair-efemerides', action='store_true',
                        help='Recalcular a extração mesmo se houver bases mensais em cache.')
    args = parser.parse_args()
    run(force=args.reextrair_efemerides)
    export_workbooks()


if __name__ == '__main__':
    main()
