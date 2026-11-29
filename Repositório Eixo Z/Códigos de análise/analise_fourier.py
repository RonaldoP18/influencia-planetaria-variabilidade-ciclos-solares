"""analise_fourier.py
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Objetivo: Calcular espectros e periodicidades das séries solares e axiais.
Método: Remoção de tendência linear; janela de Hann; periodograma unilateral com escalonamento de espectro; amplitude RMS igual à raiz quadrada da potência; até 20 máximos locais por série.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
from configuracao import pasta_saida, salvar_grafico, salvar_tabela
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import periodogram, find_peaks
from configuracao import configurar_graficos
from configuracao import peak_labels_register_peaks
import json
from configuracao import config_paths_RESULTS
from configuracao import config_paths_aligned_path
from configuracao import config_paths_TAGS
from preparacao_dados import solar_spectrum_SERIES
from preparacao_dados import solar_spectrum_calcular_espectro
import matplotlib
from configuracao import peak_labels_place_peak_labels
axial_spectrum_VARIABLES = {'z_Rsun': ('$z(t)$', 'R☉', '#285F9E'), 'vz_m_s': ('$v_z(t)$', 'm s⁻¹', '#E07A22'), 'az_m_s2': ('$a_z(t)$', 'm s⁻²', '#248A69'), 'jz_m_s3': ('$j_z(t)$', 'm s⁻³', '#8B5AA5')}
axial_spectrum_MODULES = {'abs_z_Rsun': ('$|z(t)|$', 'R☉', '#285F9E'), 'abs_vz_m_s': ('$|v_z(t)|$', 'm s⁻¹', '#E07A22'), 'abs_az_m_s2': ('$|a_z(t)|$', 'm s⁻²', '#248A69'), 'abs_jz_m_s3': ('$|j_z(t)|$', 'm s⁻³', '#8B5AA5')}
axial_spectrum_INTERVALS = {'SOM': {'dt': 1 / 12, 'range': (0.15, 140), 'label': 'monthly', 'source': 'SOM.csv', 'display': '1750–2026 CE'}, 'SRA': {'dt': 1.0, 'range': (2.1, 1500), 'label': 'annual', 'source': 'SRA.csv', 'display': '997 BCE–1899 CE'}, 'SRD': {'dt': 10.0, 'range': (21, 4500), 'label': 'decadal', 'source': 'SRD.csv', 'display': '6755 BCE–1885 CE'}}
plt.rcParams.update({'font.family': 'Times New Roman', 'font.size': 9, 'axes.titlesize': 11, 'axes.labelsize': 9, 'legend.fontsize': 8, 'figure.dpi': 140, 'savefig.dpi': 300, 'axes.spines.top': False, 'axes.spines.right': False})

def axial_spectrum_five_peaks(period: np.ndarray, power: np.ndarray, low: float, high: float) -> np.ndarray:
    valid = np.isfinite(period) & np.isfinite(power) & (period >= low) & (period <= high)
    ids = np.flatnonzero(valid)
    if not len(ids):
        return np.array([], dtype=int)
    local, _ = find_peaks(power[ids])
    candidates = ids[local]
    if not len(candidates):
        candidates = ids
    candidates = candidates[np.argsort(power[candidates])[::-1]]
    chosen = []
    for idx in candidates:
        if power[idx] < 0.01 * np.nanmax(power[ids]):
            continue
        p = period[idx]
        if all((abs(np.log(p / period[j])) >= np.log(1.03) for j in chosen)):
            chosen.append(int(idx))
        if len(chosen) == 5:
            break
    return np.asarray(chosen, dtype=int)

def axial_spectrum_spectrum(series: np.ndarray, dt: float) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    x = np.asarray(series, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 8:
        raise ValueError('Série curta demais para periodograma.')
    freq, pxx = periodogram(x, fs=1.0 / dt, window='hann', detrend='linear', return_onesided=True, scaling='spectrum')
    use = freq > 0
    period = 1.0 / freq[use]
    power = pxx[use]
    order = np.argsort(period)
    period, power = (period[order], power[order])
    amplitude = np.sqrt(np.maximum(power, 0))
    return (period, power, amplitude)

def compute_fourier_run():
    solar_rows = []
    solar_peaks = []
    axial_rows = []
    axial_peaks = []
    concentrations = []
    spectra = {}
    for tag in config_paths_TAGS:
        f = pd.read_csv(config_paths_aligned_path(tag))
        dt = solar_spectrum_SERIES[tag][2]
        limits = solar_spectrum_SERIES[tag][3]
        bins, freq, p, power, norm, peaks = solar_spectrum_calcular_espectro(f.solar.to_numpy(), dt, limits)
        spectra[tag, 'solar'] = (p, norm)
        for k in range(len(p)):
            solar_rows.append({'serie': tag, 'n_amostras': len(f), 'cadencia_anos': dt, 'bin_fft': bins[k], 'frequencia_ano_inverso': freq[k], 'periodo_anos': p[k], 'potencia': power[k], 'potencia_normalizada': norm[k], 'amplitude_espectral': np.sqrt(power[k]), 'amplitude_normalizada': np.sqrt(norm[k])})
        for rank, k in enumerate(peaks, 1):
            solar_peaks.append({**solar_rows[-len(p) + k], 'ordem': rank})
        for group, variables in [('assinadas', axial_spectrum_VARIABLES), ('modulos', axial_spectrum_MODULES)]:
            for var, (symbol, unit, color) in variables.items():
                p, power, amp = axial_spectrum_spectrum(f[var].to_numpy(), dt)
                use = (p >= limits[0]) & (p <= limits[1])
                norm = power / power[use].max()
                spectra[tag, var] = (p, norm)
                peaks = axial_spectrum_five_peaks(p, power, *limits)
                for k in range(len(p)):
                    axial_rows.append({'intervalo': tag, 'cadencia': axial_spectrum_INTERVALS[tag]['label'], 'tipo': group, 'variavel': symbol, 'variable_column': var, 'periodo_anos': p[k], 'frequencia_ano_inverso': 1 / p[k], 'potencia': power[k], 'potencia_normalizada': norm[k], 'amplitude_espectral': amp[k], 'amplitude_normalizada': np.sqrt(norm[k])})
                for rank, k in enumerate(peaks, 1):
                    axial_peaks.append({**axial_rows[-len(p) + k], 'ordem_no_grafico': rank})
                if var == 'az_m_s2':
                    k = int(np.argmax(power))
                    ids = np.arange(max(0, k - 1), min(len(p), k + 2))
                    concentrations.append({'series': tag, 'dominant_period_yr': p[k], 'three_bin_power_percent': 100 * power[ids].sum() / power.sum()})
    for name, rows in [('solar_spectra.csv', solar_rows), ('solar_peaks.csv', solar_peaks), ('axial_spectra.csv', axial_rows), ('axial_peaks.csv', axial_peaks), ('acceleration_power_concentration.csv', concentrations)]:
        pd.DataFrame(rows).to_csv(config_paths_RESULTS / name, index=False)
    matches = [('SOM', 11.06, ['abs_z_Rsun'], 11.06), ('SOM', 5.88, ['abs_z_Rsun', 'abs_vz_m_s', 'abs_az_m_s2'], 5.76), ('SRA', 11.05, ['abs_z_Rsun'], 11.05), ('SRA', 11.87, list(axial_spectrum_VARIABLES), 11.87), ('SRA', 160.89, ['z_Rsun'], 152.42), ('SRA', 68.95, ['abs_jz_m_s3'], 70.63), ('SRD', 68.11, ['abs_jz_m_s3'], 68.11), ('SRD', 83.98, ['z_Rsun', 'vz_m_s'], 83.98)]
    rows = []
    for tag, target, variables, solar_target in matches:
        sp, sn = spectra[tag, 'solar']
        si = int(np.argmin(abs(sp - solar_target)))
        for var in variables:
            op, on = spectra[tag, var]
            oi = int(np.argmin(abs(op - target)))
            rows.append({'series': tag, 'axial_period_yr': op[oi], 'variable': var, 'relative_axial_power_percent': 100 * on[oi], 'solar_period_yr': sp[si], 'relative_solar_power_percent': 100 * sn[si]})
    pd.DataFrame(rows).to_csv(config_paths_RESULTS / 'Tabela_03_correspondencias_espectrais.csv', index=False)
    print('Fourier: 3 espectros solares, 24 espectros axiais; tabelas de picos e correspondências gravadas.', flush=True)
matplotlib.use('Agg')
FOURIER_NOTE = 'Periodogramas unilaterais de todo o registro; remoção de tendência linear e janela de Hann.\nEscalonamento spectrum do scipy.signal.periodogram: potência espectral, não densidade espectral de potência.\nA potência bruta tem unidade igual ao quadrado da unidade de entrada. A amplitude RMS bruta é a raiz quadrada dessa potência, não a amplitude de pico de uma senoide.\nA potência normalizada é dividida pelo máximo no intervalo apresentado; a amplitude normalizada é sua raiz quadrada.\nA fração da potência total usa a soma dos bins de frequência positiva, sendo diferente da potência normalizada pelo pico.\nAté 20 máximos locais por série, ordenados pela potência bruta e separados em pelo menos 3% no período.\nNão se atribui significância estatística aos picos de Fourier. As tabelas são exploratórias.\nFontes e unidades estão documentadas no README.md e em Conjunto de Dados/README.md.'

def top_twenty(period, power, limits):
    ids = np.flatnonzero((period >= limits[0]) & (period <= limits[1]))
    local, _ = find_peaks(power[ids])
    candidates = ids[local]
    chosen = []
    for k in candidates[np.argsort(power[candidates])[::-1]]:
        if power[k] > 0 and all((abs(np.log(period[k] / period[j])) >= np.log(1.03) for j in chosen)):
            chosen.append(int(k))
        if len(chosen) == 20:
            break
    return chosen

def spectral_inputs():
    records = {}
    for tag, cfg in axial_spectrum_INTERVALS.items():
        frame = pd.read_csv(config_paths_aligned_path(tag))
        solar_label = 'GSN' if tag == 'SRD' else 'SSN'
        variables = {'solar': (f'{solar_label}(t)', solar_label, 'solar'), **{key: (expr, unit, 'signed') for key, (expr, unit, color) in axial_spectrum_VARIABLES.items()}, **{key: (expr, unit, 'absolute') for key, (expr, unit, color) in axial_spectrum_MODULES.items()}}
        for variable, (expression, unit, group) in variables.items():
            period, power, amplitude = axial_spectrum_spectrum(frame[variable].to_numpy(), cfg['dt'])
            mask = (period >= cfg['range'][0]) & (period <= cfg['range'][1])
            norm = power / power[mask].max()
            peaks = top_twenty(period, power, cfg['range'])
            records[tag, variable] = dict(tag=tag, variable=variable, expression=expression, unit=unit, group=group, period=period, power=power, amplitude=amplitude, norm=norm, mask=mask, peaks=peaks, dt=cfg['dt'], sample_count=len(frame), limits=cfg['range'])
    return records

def plot_spectral_output(records, selection, kind, path, comparison=False, tiff=True):
    from configuracao import configurar_graficos, peak_labels_register_peaks, peak_labels_place_peak_labels, draw_peak_markers
    configurar_graficos()
    fig, ax = plt.subplots(figsize=(190 / 25.4, 92 / 25.4))
    fig.subplots_adjust(left=0.085, right=0.985, bottom=0.22, top=0.93)
    points = []
    domains = []
    handles = []
    markers = {}
    for tag, var in selection:
        r = records[tag, var]
        domains.append(r['limits'])
        mask = r['mask']
        if var == 'solar':
            color = dict(SOM='#235B91', SRA='#B73639', SRD='#2F7447')[tag]
            label = f"{tag} · {('GSN' if tag == 'SRD' else 'SSN')}"
        else:
            color = (axial_spectrum_MODULES if r['group'] == 'absolute' else axial_spectrum_VARIABLES)[var][2]
            label = r['expression']
        y = r['norm'] if kind == 'power' else np.sqrt(r['norm'])
        line, = ax.plot(r['period'][mask], y[mask], color=color, lw=1.05, ls=(0, (1.2, 1.8)) if r['group'] == 'absolute' else '-', label=label)
        handles.append(line)
        for k in r['peaks'][:5 if var == 'solar' else 3]:
            x, value = (r['period'][k], y[k])
            points.append(dict(x=x, y=value, color=color, text=f'{x:.2f}'.rstrip('0').rstrip('.') if x >= 1 else f'{x:.3f}'))
        for k in r['peaks'][:5]:
            x, value = (r['period'][k], y[k])
            markers[tag, var, int(k)] = dict(x=float(x), y=float(value), color=color, series=tag, variable=var)
    marked_periods = sorted({point['x'] for point in markers.values()})
    for tag, var in selection:
        r = records[tag, var]
        color = dict(SOM='#235B91', SRA='#B73639', SRD='#2F7447')[tag] if var == 'solar' else (axial_spectrum_MODULES if r['group'] == 'absolute' else axial_spectrum_VARIABLES)[var][2]
        y = r['norm'] if kind == 'power' else np.sqrt(r['norm'])
        for marked_period in marked_periods:
            for k in r['peaks']:
                if np.isclose(r['period'][k], marked_period, rtol=1e-10, atol=1e-12):
                    markers[tag, var, int(k)] = dict(x=float(r['period'][k]), y=float(y[k]), color=color, series=tag, variable=var)
    low = min((d[0] for d in domains))
    high = max((d[1] for d in domains))
    if selection[0][1] != 'solar':
        first = records[selection[0]]
        intervalo = axial_spectrum_INTERVALS[first['tag']]['display']
        if first['tag'] == 'SOM':
            intervalo = intervalo.removesuffix(' CE')
        ax.text(0, 1.035, f"Intervalo {first['tag']} ({intervalo})", transform=ax.transAxes, ha='left', va='bottom', fontsize=9)
        grupo = 'módulos' if first['group'] == 'absolute' else 'grandezas assinadas'
        ax.text(1, 1.035, grupo, transform=ax.transAxes, ha='right', va='bottom', fontsize=9)
    ax.set(xscale='log', xlim=(low, high), ylim=(0, 1.24), xlabel='Period (yr)', ylabel='Normalized power' if kind == 'power' else 'Normalized RMS amplitude')
    ax.grid(which='major', color='#d9dee3', lw=0.55, alpha=0.8)
    ax.legend(handles=handles, ncol=len(handles), loc='upper center', bbox_to_anchor=(0.5, -0.16), frameon=False, fontsize=8.0, handlelength=2, columnspacing=1.3)
    marker_records = draw_peak_markers(ax, list(markers.values()))
    peak_labels_register_peaks(ax, points)
    peak_labels_place_peak_labels(fig)
    salvar_grafico(fig, path, tiff=tiff)
    plt.close(fig)
    return {'figure': Path(path).name, 'kind': kind, 'markers': marker_records, 'curve_values_unchanged': True}

def export_fourier_outputs(tiff=True):
    records = spectral_inputs()
    solar_rows = []
    axial_rows = []
    solar_dir = pasta_saida('Análise de Fourier solar')
    axial_dir = pasta_saida('Análise de Fourier axial')
    for r in records.values():
        rows = solar_rows if r['group'] == 'solar' else axial_rows
        for rank, k in enumerate(r['peaks'], 1):
            rows.append(dict(series=r['tag'], group=r['group'], variable=r['variable'], rank=rank, period_yr=float(r['period'][k]), frequency_per_yr=float(1 / r['period'][k]), power_raw=float(r['power'][k]), amplitude_rms_raw=float(r['amplitude'][k]), power_normalized=float(r['norm'][k]), amplitude_normalized=float(np.sqrt(r['norm'][k])), power_fraction_percent=float(100 * r['power'][k] / r['power'].sum()), input_unit=r['unit'], sample_count=r['sample_count'], cadence_yr=r['dt']))
    salvar_tabela(pd.DataFrame(solar_rows), solar_dir, '20 principais periodicidades solares', FOURIER_NOTE, split_column='series')
    salvar_tabela(pd.DataFrame(axial_rows), axial_dir, '20 principais periodicidades axiais', FOURIER_NOTE, split_column='series')
    for directory in [solar_dir, axial_dir]:
        (directory / 'README.txt').write_text(FOURIER_NOTE, encoding='utf-8')
    layouts = []
    for kind in ['power', 'amplitude']:
        layouts.append(plot_spectral_output(records, [(t, 'solar') for t in config_paths_TAGS], kind, solar_dir / ('Todas as séries solares ' + ('potencia' if kind == 'power' else 'amplitude')), True, tiff))
        for tag in config_paths_TAGS:
            layouts.append(plot_spectral_output(records, [(tag, 'solar')], kind, solar_dir / (f'{tag} ' + ('potencia' if kind == 'power' else 'amplitude')), tiff=tiff))
            for group, vs in [('signed', axial_spectrum_VARIABLES), ('absolute', axial_spectrum_MODULES)]:
                layouts.append(plot_spectral_output(records, [(tag, v) for v in vs], kind, axial_dir / (f'{tag} ' + ('assinadas' if group == 'signed' else 'modulos') + ' ' + ('potencia' if kind == 'power' else 'amplitude')), tiff=tiff))
    (config_paths_RESULTS / 'fourier_marker_layout.json').write_text(json.dumps(layouts, indent=2), encoding='utf-8')
    print('Fourier: 8 gráficos solares, 12 gráficos axiais e duas tabelas de periodicidades.', flush=True)
matplotlib.use('Agg')
