"""preparacao_dados.py
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Objetivo: Extrair e tratar as grandezas axiais das efemérides e alinhá-las às séries solares.
Método: DE440/DE441; referencial equatorial solar fixo; diferenças centradas de cinco pontos na velocidade; módulos diários antes das médias; Butterworth de ordem 6, fase zero, cortes de 2 e 20 anos, com contexto real nas extremidades.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
import csv
from contextlib import closing
from pathlib import Path
import matplotlib
import numpy as np
from openpyxl import load_workbook
from scipy.signal import find_peaks, periodogram
from configuracao import config_paths_DATASET
import pandas as pd
from jplephem.spk import SPK
import json, hashlib
from scipy.signal import butter, sosfiltfilt
from scipy.interpolate import PchipInterpolator
from configuracao import config_paths_KERNELS
from configuracao import config_paths_MOTION
from configuracao import config_paths_CACHE
from configuracao import config_paths_RESULTS
from configuracao import config_paths_aligned_path
from configuracao import config_paths_ensure_directories
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment
from configuracao import config_paths_TAGS
matplotlib.use('Agg')
solar_spectrum_PASTA_DADOS = config_paths_DATASET
solar_spectrum_SERIES = {'SOM': ('NMS mensal', 'jan. 1750–jul. 2026', 1 / 12, (0.15, 140), '#235B91'), 'SRA': ('NMS anual', '997 AEC–1899 EC', 1.0, (2.1, 1500), '#B73639'), 'SRD': ('NGM decadal', '6755 AEC–1885 EC', 10.0, (21, 4500), '#2F7447')}
solar_spectrum_CICLOS = {11: 'Schwabe', 22: 'Hale', 88: 'Gleissberg', 210: 'Suess–de Vries', 1000: 'Eddy', 2200: 'Hallstatt'}
solar_spectrum_COLUNAS = ('serie', 'n_amostras', 'cadencia_anos', 'bin_fft', 'frequencia_ano_inverso', 'periodo_anos', 'potencia', 'potencia_normalizada', 'amplitude_espectral', 'amplitude_normalizada')

def solar_spectrum_ler_serie(caminho: Path, planilha, coluna_tempo, coluna_valor, inicio, fim, passo=1, mensal=False):
    valores = {}
    with caminho.open('rb') as arquivo, closing(load_workbook(arquivo, read_only=True, data_only=True)) as livro:
        folha = livro[planilha] if planilha else livro.worksheets[0]
        for linha in folha.iter_rows(min_row=2, values_only=True):
            tempo = linha[coluna_tempo]
            if not isinstance(tempo, (int, float)):
                continue
            data = int(np.floor(tempo * 12)) if mensal else int(tempo)
            if not inicio <= data <= fim:
                continue
            valor = linha[coluna_valor]
            if not isinstance(valor, (int, float)) or not np.isfinite(valor):
                raise ValueError(f'{caminho.name}: valor ausente ou inválido em {tempo}.')
            if data in valores and valores[data] != valor:
                raise ValueError(f'{caminho.name}: valores diferentes para a data {tempo}.')
            valores[data] = valor
    esperadas = list(range(inicio, fim + 1, passo))
    if sorted(valores) != esperadas:
        faltam = sorted(set(esperadas).difference(valores))
        raise ValueError(f'{caminho.name}: grade temporal irregular. Datas ausentes: {faltam[:10]}.')
    return np.array([valores[data] for data in esperadas], dtype=float)

def solar_spectrum_calcular_espectro(valores, dt, limites):
    frequencia, potencia = periodogram(valores, fs=1 / dt, window='hann', detrend='linear', return_onesided=True, scaling='spectrum')
    bins = np.arange(1, len(frequencia))[::-1]
    frequencia = frequencia[bins]
    potencia = potencia[bins]
    periodo = 1 / frequencia
    faixa = np.flatnonzero((periodo >= limites[0]) & (periodo <= limites[1]))
    normalizada = potencia / potencia[faixa].max()
    indices, _ = find_peaks(potencia[faixa])
    candidatos = faixa[indices]
    candidatos = candidatos[np.argsort(potencia[candidatos])[::-1]]
    picos = []
    for i in candidatos:
        if all((abs(np.log(periodo[i] / periodo[j])) >= np.log(1.03) for j in picos)):
            picos.append(i)
        if len(picos) == 5:
            break
    return (bins, frequencia, periodo, potencia, normalizada, picos)

def solar_spectrum_exportar_csv(caminho, colunas, linhas):
    with caminho.open('w', encoding='utf-8-sig', newline='') as arquivo:
        tabela = csv.writer(arquivo)
        tabela.writerow(colunas)
        tabela.writerows(linhas)
axial_dynamics_DAY = 86400.0
axial_dynamics_R_SUN = 695700000.0
axial_dynamics_RA, axial_dynamics_DEC = np.deg2rad([286.13, 63.87])
axial_dynamics_EZ = np.array([np.cos(axial_dynamics_DEC) * np.cos(axial_dynamics_RA), np.cos(axial_dynamics_DEC) * np.sin(axial_dynamics_RA), np.sin(axial_dynamics_DEC)])
axial_dynamics_EX = np.cross([0.0, 0.0, 1.0], axial_dynamics_EZ)
axial_dynamics_EX /= np.linalg.norm(axial_dynamics_EX)
axial_dynamics_ROT = np.vstack([axial_dynamics_EX, np.cross(axial_dynamics_EZ, axial_dynamics_EX), axial_dynamics_EZ])
axial_dynamics_VARS = ['z_Rsun', 'vz_m_s', 'az_m_s2', 'jz_m_s3']
axial_dynamics_ALLVARS = axial_dynamics_VARS + ['abs_' + v for v in axial_dynamics_VARS]

def axial_dynamics_calendar_to_jd(year, month, day=1.0):
    y, m = (int(year), int(month))
    if m <= 2:
        y -= 1
        m += 12
    a = np.floor(y / 100.0)
    b = 2 - a + np.floor(a / 4.0) if (year, month, day) >= (1582, 10, 15.0) else 0.0
    return float(np.floor(365.25 * (y + 4716)) + np.floor(30.6001 * (m + 1)) + day + b - 1524.5)

class axial_dynamics_SolarState:

    def __init__(self, kernels):
        self.kernels = [SPK.open(str(p)) for p in kernels]
        self.segments = [max((s for s in k.segments if s.center == 0 and s.target == 10), key=lambda s: s.end_jd - s.start_jd) for k in self.kernels]
        self.segments.sort(key=lambda s: s.start_jd)
        self.switches = [(a.end_jd + b.start_jd) / 2 for a, b in zip(self.segments[:-1], self.segments[1:])]
        if any((a.end_jd < b.start_jd for a, b in zip(self.segments[:-1], self.segments[1:]))):
            raise ValueError('Lacuna entre kernels.')

    def state(self, jd):
        jd = np.asarray(jd, dtype=float)
        if jd.min() < self.segments[0].start_jd or jd.max() > self.segments[-1].end_jd:
            raise ValueError('Cobertura de efemérides insuficiente.')
        select = np.searchsorted(self.switches, jd, side='right')
        r, v = (np.empty((3, len(jd))), np.empty((3, len(jd))))
        for index, segment in enumerate(self.segments):
            mask = select == index
            if mask.any():
                r[:, mask], v[:, mask] = segment.compute_and_differentiate(jd[mask])
        return ((axial_dynamics_ROT @ (r * 1000.0)).T, (axial_dynamics_ROT @ (v * 1000.0 / axial_dynamics_DAY)).T)

    def close(self):
        for kernel in self.kernels:
            kernel.close()

def axial_dynamics_monthly_daily_base(kernels, first, last, chunk=60000):
    pairs = [(y, m) for y in range(first, last + 1) for m in range(1, 13)]
    edges = np.array([axial_dynamics_calendar_to_jd(y, m) for y, m in pairs] + [axial_dynamics_calendar_to_jd(last + 1, 1)])
    sums = np.zeros((len(pairs), len(axial_dynamics_ALLVARS)))
    counts = np.zeros(len(pairs), dtype=np.int64)
    start, stop = (int(np.ceil(edges[0])), int(np.ceil(edges[-1])))
    eph = axial_dynamics_SolarState(kernels)
    try:
        for left in range(start, stop, chunk):
            jd = np.arange(left, min(left + chunk, stop), dtype=float)
            r, v = eph.state(jd)
            vel = {k: eph.state(jd + k)[1] for k in [-2, -1, 1, 2]}
            acc = (vel[-2] - 8 * vel[-1] + 8 * vel[1] - vel[2]) / (12 * axial_dynamics_DAY)
            jerk = (-vel[-2] + 16 * vel[-1] - 30 * v + 16 * vel[1] - vel[2]) / (12 * axial_dynamics_DAY ** 2)
            signed = np.column_stack([r[:, 2] / axial_dynamics_R_SUN, v[:, 2], acc[:, 2], jerk[:, 2]])
            vals = np.column_stack([signed, abs(signed)])
            idx = np.searchsorted(edges, jd, side='right') - 1
            for j in range(len(axial_dynamics_ALLVARS)):
                sums[:, j] += np.bincount(idx, vals[:, j], minlength=len(pairs))
            counts += np.bincount(idx, minlength=len(pairs))
            print(f'Dias: {min(left + chunk, stop) - start}/{stop - start}', flush=True)
    finally:
        eph.close()
    assert np.all(counts > 0)
    df = pd.DataFrame({'year_astro': [y for y, m in pairs], 'month': [m for y, m in pairs]})
    df['decimal_year'] = df.year_astro + (df.month - 0.5) / 12
    df[axial_dynamics_ALLVARS] = sums / counts[:, None]
    df['n_days'] = counts
    return df
prepare_data_SIGNED = ['z_Rsun', 'vz_m_s', 'az_m_s2', 'jz_m_s3']
prepare_data_ALLVARS = prepare_data_SIGNED + ['abs_' + v for v in prepare_data_SIGNED]

def prepare_data_lowpass(values, dt, cutoff):
    return sosfiltfilt(butter(6, 1 / cutoff, fs=1 / dt, btype='lowpass', output='sos'), values, axis=0, padtype=None, padlen=0)

def prepare_data_source_series():
    solar = {}
    y = np.arange(1750 * 12, 2026 * 12 + 7)
    solar['SOM'] = pd.DataFrame({'year_astro': y // 12, 'month': y % 12 + 1, 'decimal_year': (y + 0.5) / 12, 'solar': solar_spectrum_ler_serie(config_paths_DATASET / 'SOM e Ciclos.xlsx', 'Dados', 0, 1, 1750 * 12, 2026 * 12 + 6, mensal=True)})
    y = np.arange(-996, 1900)
    solar['SRA'] = pd.DataFrame({'year_astro': y, 'decimal_year': y + 0.5, 'solar': solar_spectrum_ler_serie(config_paths_DATASET / 'SRA.xlsx', None, 1, 2, -996, 1899)})
    segments = pd.read_csv(config_paths_DATASET / 'Segmentos originais SRA.csv').sort_values('astronomical_year')
    if segments.astronomical_year.duplicated().any():
        raise ValueError('Ano duplicado na origem da SRA')
    complete = segments.set_index('astronomical_year').solar.reindex(y)
    gap = complete.isna()
    pchip = PchipInterpolator(segments.astronomical_year.to_numpy(), segments.solar.to_numpy())
    complete.loc[gap] = np.round(pchip(complete.index[gap]), 1)
    np.testing.assert_array_equal(complete.to_numpy(), solar['SRA'].solar.to_numpy())
    pd.DataFrame({'astronomical_year': complete.index[gap], 'pchip_unrounded': pchip(complete.index[gap]), 'published_SSN': complete.loc[gap].to_numpy()}).to_csv(config_paths_RESULTS / 'SRA_interpolated_years.csv', index=False)
    y = np.arange(-6755, 1886, 10)
    solar['SRD'] = pd.DataFrame({'decimal_year': y, 'solar': solar_spectrum_ler_serie(config_paths_DATASET / 'SRD.xlsx', None, 0, 2, -6755, 1885, passo=10)})
    return solar

def prepare_data_extract(tag, force=False):
    filename = 'base_mensal_DE440_1700_2076.csv' if tag == 'SOM' else 'base_mensal_DE441_-12260_7389.csv'
    destination = config_paths_CACHE / filename
    if destination.exists() and (not force):
        print('Reutilizando a base mensal calculada:', destination.name, flush=True)
        return pd.read_csv(destination)
    kernels = [config_paths_KERNELS / 'de440.bsp'] if tag == 'SOM' else [config_paths_KERNELS / 'de441_part-1.bsp', config_paths_KERNELS / 'de441_part-2.bsp']
    for k in kernels:
        if not k.is_file():
            raise FileNotFoundError(k)
    first, last = (1700, 2076) if tag == 'SOM' else (-12260, 7389)
    print('Extraindo estados diários e derivadas:', tag, first, last, flush=True)
    frame = axial_dynamics_monthly_daily_base(kernels, first, last)
    frame.to_csv(destination, index=False)
    return pd.read_csv(destination)

def prepare_data_align(tag, raw, solar):
    if tag == 'SOM':
        return solar.merge(raw[['year_astro', 'month', *prepare_data_ALLVARS]], on=['year_astro', 'month'], validate='one_to_one')
    if tag == 'SRA':
        sub = raw[(raw.year_astro >= -1196) & (raw.year_astro <= 2099)].copy()
        sub[prepare_data_ALLVARS] = prepare_data_lowpass(sub[prepare_data_ALLVARS].to_numpy(), 1 / 12, 2)
        annual = sub.groupby('year_astro', as_index=False)[prepare_data_ALLVARS].mean()
        return solar.merge(annual, on='year_astro', validate='one_to_one')
    sub = raw[(raw.year_astro >= -12260) & (raw.year_astro <= 7389)].copy()
    sub[prepare_data_ALLVARS] = prepare_data_lowpass(sub[prepare_data_ALLVARS].to_numpy(), 1 / 12, 2)
    annual = sub.groupby('year_astro', as_index=False)[prepare_data_ALLVARS].mean()
    annual = annual[(annual.year_astro >= -11760) & (annual.year_astro <= 6889)].copy()
    annual[prepare_data_ALLVARS] = prepare_data_lowpass(annual[prepare_data_ALLVARS].to_numpy(), 1, 20)
    centers = annual.year_astro.to_numpy() + 0.5
    rows = []
    for row in solar.itertuples(index=False):
        mask = (centers >= row.decimal_year - 5) & (centers < row.decimal_year + 5)
        if mask.sum() != 10:
            raise ValueError('Intervalo decadal incompleto')
        rows.append({**row._asdict(), **dict(zip(prepare_data_ALLVARS, annual.loc[mask, prepare_data_ALLVARS].mean().to_numpy()))})
    return pd.DataFrame(rows)

def prepare_data_hemispheric_source(path, columns):
    raw = pd.read_excel(path).iloc[:, columns].copy()
    raw.columns = ['source_year', 'N', 'S']
    data = raw.apply(lambda c: pd.to_numeric(c.astype(str).str.replace(',', '.', regex=False), errors='coerce')).dropna().copy()
    data['mes'] = np.rint(12 * data.source_year - 0.5).astype(int)
    data = data.sort_values('mes').reset_index(drop=True)
    if not np.all(np.diff(data.mes) == 1) or np.any(data[['N', 'S']] < 0):
        raise ValueError('Grade hemisférica inválida')
    data['ano'] = (data.mes + 0.5) / 12
    data['data'] = [f'{m // 12:04d}-{m % 12 + 1:02d}' for m in data.mes]
    data['T'] = data.N + data.S
    data['D'] = np.sign(data.N - data.S).where(data['T'] > 0)
    data['IA'] = (data.N - data.S) / np.sqrt(data['T'].where(data['T'] > 0))
    data['A'] = (data.N - data.S) / data['T'].where(data['T'] > 0)
    return data

def prepare_data_prepare_hemispheres(raw):
    orbital = raw[['year_astro', 'month', 'z_Rsun']].copy()
    orbital['mes'] = 12 * orbital.year_astro + orbital.month - 1
    orbital = orbital.rename(columns={'z_Rsun': 'z_Rsol'})[['mes', 'z_Rsol']]
    for version, which in [('mensais', 1), ('alisados', 2)]:
        frames = []
        for tag, source, cols in [('SHD', 'SHD.xlsx', ([0, 2, 3], [0, 4, 5])), ('SHE', 'SHE.xlsx', ([0, 1, 2], [0, 3, 4]))]:
            solar = prepare_data_hemispheric_source(config_paths_DATASET / source, cols[which - 1])
            frame = solar.merge(orbital, on='mes', validate='one_to_one')
            if len(frame) != len(solar):
                raise ValueError('Falta de cobertura orbital para a série hemisférica')
            frames.append(frame.assign(serie=tag))
        pd.concat(frames, ignore_index=True).to_csv(config_paths_RESULTS / f'hemisferios_{version}.csv', index=False, float_format='%.17g')

def prepare_data_manifest_inputs():
    manifest = []
    input_files = {p.name: p for p in config_paths_DATASET.glob('*') if p.suffix.lower() in ['.xlsx', '.csv']}
    input_files.update({p.name: p for p in config_paths_KERNELS.glob('*.bsp')})
    for p in input_files.values():
        h = hashlib.sha256()
        with p.open('rb') as f:
            for b in iter(lambda: f.read(8 * 1024 * 1024), b''):
                h.update(b)
        manifest.append({'file': p.name, 'bytes': p.stat().st_size, 'sha256': h.hexdigest()})
    return manifest

def prepare_data_run(force=False):
    config_paths_ensure_directories()
    manifest = prepare_data_manifest_inputs()
    manifest_path = config_paths_RESULTS / 'input_manifest.json'
    prior = json.loads(manifest_path.read_text(encoding='utf-8')) if manifest_path.exists() else []
    old = {r['file']: r['sha256'] for r in prior}
    current = {r['file']: r['sha256'] for r in manifest}
    for cached, kernels in [('base_mensal_DE440_1700_2076.csv', ['de440.bsp']), ('base_mensal_DE441_-12260_7389.csv', ['de441_part-1.bsp', 'de441_part-2.bsp'])]:
        if (config_paths_CACHE / cached).exists() and (not force) and any((old.get(k) != current.get(k) or k not in current for k in kernels)):
            raise ValueError('Os kernels não correspondem ao manifesto da base mensal. Use --reextrair-efemerides.')
    method_path = config_paths_RESULTS / 'axial_extraction_method.json'
    method_hash = hashlib.sha256((Path(__file__).parent / 'preparacao_dados.py').read_bytes()).hexdigest()
    if method_path.exists() and (not force) and (json.loads(method_path.read_text()).get('sha256') != method_hash):
        raise ValueError('O código de extração não corresponde ao registro de processamento. Use --reextrair-efemerides.')
    sources = prepare_data_source_series()
    modern = prepare_data_extract('SOM', force)
    long = prepare_data_extract('SRA', force)
    for tag, solar in sources.items():
        frame = prepare_data_align(tag, modern if tag == 'SOM' else long, solar)
        if len(frame) != len(solar) or not np.isfinite(frame[prepare_data_ALLVARS + ['solar']]).all().all():
            raise ValueError('Série incompleta')
        frame.to_csv(config_paths_aligned_path(tag), index=False)
        print(tag, len(frame), frame.decimal_year.iloc[0], frame.decimal_year.iloc[-1], flush=True)
    prepare_data_prepare_hemispheres(modern)
    (config_paths_RESULTS / 'input_manifest.json').write_text(json.dumps(manifest, indent=2), encoding='utf-8')
    method_path.write_text(json.dumps({'file': 'preparacao_dados.py', 'sha256': method_hash}, indent=2), encoding='utf-8')

def export_workbooks_portable_run():
    for tag in config_paths_TAGS:
        with config_paths_aligned_path(tag).open(encoding='utf-8-sig', newline='') as f:
            reader = csv.reader(f)
            header = next(reader)
            rows = [[float(v) for v in row] for row in reader]
        w = Workbook()
        s = w.active
        s.title = 'Séries alinhadas'
        s.append(header)
        for r in rows:
            s.append(r)
        s.freeze_panes = 'A2'
        s.sheet_view.showGridLines = False
        s.auto_filter.ref = s.dimensions
        for col in s.columns:
            key = col[0].value
            s.column_dimensions[col[0].column_letter].width = 24
            for c in col:
                c.font = Font(name='Arial', size=10)
                if c.row > 1:
                    c.number_format = '0' if key in ['year_astro', 'month'] else '0.000000' if key == 'decimal_year' else '0.0000' if key == 'solar' else '0.000000000000E+00'
        for c in s[1]:
            c.font = Font(name='Arial', size=10, bold=True, color='FFFFFF')
            c.fill = PatternFill('solid', fgColor='243F59')
        m = w.create_sheet('Definições')
        m.append(['Campo', 'Definição'])
        for pair in [('Série', tag), ('Efemérides', 'DE440' if tag == 'SOM' else 'DE441'), ('Referencial', 'Equatorial solar fixo, origem no baricentro; ascensão reta=286,13 graus, declinação=63,87 graus.'), ('Unidades', 'z_Rsun: raios solares; vz_m_s: m/s; az_m_s2: m/s^2; jz_m_s3: m/s^3.'), ('Módulos', 'As colunas abs_ são médias filtradas dos módulos diários, não módulos das médias assinadas.'), ('Cadência', dict(SOM='Mensal', SRA='Anual', SRD='Decadal')[tag]), ('Processamento', 'Consultar README.md para filtros, convenções temporais e fontes.')]:
            m.append(pair)
        m.column_dimensions['A'].width = 25
        m.column_dimensions['B'].width = 105
        for row in m:
            for c in row:
                c.font = Font(name='Arial', size=10)
                c.alignment = Alignment(wrap_text=True)
        w.save(config_paths_MOTION / f'Grandezas axiais {tag}.xlsx')
        print('Planilha axial exportada:', tag)
