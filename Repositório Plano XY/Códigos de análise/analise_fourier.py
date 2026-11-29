"""Calcula os espectros das nove grandezas do MIS planar e exporta gráficos e tabelas.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Periodograma unilateral com tendência linear removida, janela Hann e scaling="spectrum"; amplitude RMS igual à raiz da potência; até 20 máximos locais por grandeza; sem Fourier das séries solares.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import periodogram, find_peaks
import configuracao as cfg

F1 = {
    'L_z_kg_m2_s': (r'$L_z(t)$', 'kg m²/s', '#285F9E'),
    'tau_z_N_m': (r'$\tau_z(t)$', 'N m', '#A94C63'),
    'abs_L_z_kg_m2_s': (r'$|L_z(t)|$', 'kg m²/s', '#248A69'),
    'abs_tau_z_N_m': (r'$|\tau_z(t)|$', 'N m', '#8B5AA5'),
}
F2 = {
    'r_perp_Rsun': (r'$r_\perp(t)$', 'R☉', '#285F9E'),
    'a_perp_m_s2': (r'$a_\perp(t)$', 'm/s²', '#8B5AA5'),
    'a_r_m_s2': (r'$a_r(t)$', 'm/s²', '#E07A22'),
    'abs_a_r_m_s2': (r'$|a_r(t)|$', 'm/s²', '#C34A58'),
    'j_perp_m_s3': (r'$j_\perp(t)$', 'm/s³', '#248A69'),
}
FAMILIES = {'Dinâmica angular orbital': F1, 'Movimento planar': F2}
INTERVALS = {'SOM': (1/12, (0.15, 140), '1750–2026'),
             'SRA': (1.0, (2.1, 1500), '997 AEC–1899 EC'),
             'SRD': (10.0, (21, 4500), '6755 AEC–1885 EC')}
NOTE = ('Periodogramas unilaterais, com tendência linear removida e janela de Hann; scaling="spectrum". '
        'Amplitude espectral RMS: raiz quadrada da potência. Normalização pelo pico de cada grandeza no intervalo mostrado. '
        'A fração da potência total usa a soma dos bins de frequência positiva. Até 20 máximos locais por grandeza, '
        'com separação mínima de 3% no período. Picos sem teste de significância. Módulos calculados diariamente antes dos filtros e médias.')

def periodogram_full(values: np.ndarray, dt: float):
    x = np.asarray(values, dtype=float)
    x = x[np.isfinite(x)]
    if len(x) < 8:
        raise ValueError('Série curta demais para periodograma.')
    freq, pxx = periodogram(x, fs=1.0 / dt, window='hann', detrend='linear', return_onesided=True, scaling='spectrum')
    keep = freq > 0
    p, power = (1.0 / freq[keep], pxx[keep])
    order = np.argsort(p)
    p, power = (p[order], power[order])
    return (p, power, np.sqrt(np.maximum(power, 0)))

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
    for tag, (dt, limits, display) in INTERVALS.items():
        frame = pd.read_csv(cfg.config_paths_aligned_path(tag))
        for family, variables in FAMILIES.items():
            for variable, (expression, unit, color) in variables.items():
                period, power, amplitude = periodogram_full(frame[variable].to_numpy(), dt)
                mask = (period >= limits[0]) & (period <= limits[1])
                norm = power / power[mask].max()
                records[tag, variable] = dict(tag=tag, variable=variable, expression=expression,
                    unit=unit, color=color, family=family, period=period, power=power,
                    amplitude=amplitude, norm=norm, mask=mask, peaks=top_twenty(period, power, limits),
                    limits=limits, cadence=dt, sample_count=len(frame))
    return records


def draw_spectrum(records, tag, family, kind, path, tiff=True):
    cfg.configurar_graficos()
    fig, ax = plt.subplots(figsize=(190/25.4, 92/25.4))
    fig.subplots_adjust(left=.085, right=.985, bottom=.22, top=.93)
    points, markers = [], {}
    variables = FAMILIES[family]
    for variable in variables:
        r = records[tag, variable]
        y = r['norm'] if kind == 'potencia' else np.sqrt(r['norm'])
        ax.plot(r['period'][r['mask']], y[r['mask']], color=r['color'], lw=1.05,
                ls=(0, (1.2, 1.8)) if variable.startswith('abs_') else '-', label=r['expression'])
        for k in r['peaks'][:3]:
            x = r['period'][k]
            points.append(dict(x=x, y=y[k], color=r['color'], text=f'{x:.2f}'.rstrip('0').rstrip('.') if x>=1 else f'{x:.3f}'))
        for k in r['peaks'][:5]:
            markers[variable, int(k)] = dict(x=float(r['period'][k]), y=float(y[k]), color=r['color'])
    marked = {p['x'] for p in markers.values()}
    for variable in variables:
        r = records[tag, variable]
        y = r['norm'] if kind == 'potencia' else np.sqrt(r['norm'])
        for k in r['peaks']:
            if any(np.isclose(r['period'][k], p, rtol=1e-10, atol=1e-12) for p in marked):
                markers[variable, int(k)] = dict(x=float(r['period'][k]), y=float(y[k]), color=r['color'])
    dt, limits, display = INTERVALS[tag]
    ax.text(0, 1.035, f'Intervalo {tag} ({display})', transform=ax.transAxes, ha='left', va='bottom', fontsize=9)
    ax.text(1, 1.035, family, transform=ax.transAxes, ha='right', va='bottom', fontsize=9)
    ax.set(xscale='log', xlim=limits, ylim=(0, 1.24), xlabel='Período (anos)',
           ylabel='Potência normalizada' if kind=='potencia' else 'Amplitude espectral RMS normalizada')
    ax.grid(which='major', color='#d9dee3', lw=.55, alpha=.8)
    ax.legend(ncol=len(variables), loc='upper center', bbox_to_anchor=(.5, -.16), frameon=False,
              fontsize=8, handlelength=2, columnspacing=1.3)
    cfg.draw_peak_markers(ax, list(markers.values()))
    cfg.peak_labels_register_peaks(ax, points)
    cfg.peak_labels_place_peak_labels(fig)
    cfg.salvar_grafico(fig, path, tiff=tiff)
    plt.close(fig)


def export_outputs(tiff=True, figures=True):
    output = cfg.pasta_saida('Análise de Fourier planar')
    records = spectral_inputs()
    rows = []
    for r in records.values():
        for rank, k in enumerate(r['peaks'], 1):
            rows.append(dict(series=r['tag'], family=r['family'], variable=r['variable'], rank=rank,
                period_yr=float(r['period'][k]), frequency_per_yr=float(1/r['period'][k]),
                power_raw=float(r['power'][k]), amplitude_rms_raw=float(r['amplitude'][k]),
                power_normalized=float(r['norm'][k]), amplitude_normalized=float(np.sqrt(r['norm'][k])),
                power_fraction_percent=float(100*r['power'][k]/r['power'].sum()),
                input_unit=r['unit'], sample_count=r['sample_count'], cadence_yr=r['cadence']))
    cfg.salvar_tabela(pd.DataFrame(rows).rename(columns={'family':'familia'}), output,
                      '20 principais periodicidades planares', NOTE, split_column='series')
    if not figures:
        return
    for tag in INTERVALS:
        for family, short in [('Dinâmica angular orbital','dinamica angular'), ('Movimento planar','movimento planar')]:
            for kind in ['potencia','amplitude']:
                draw_spectrum(records, tag, family, kind, output/f'{tag} {short} {kind}', tiff=tiff)
        print(f'{tag}: espectros de potência e amplitude exportados.', flush=True)


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--sem-tiff', action='store_true', help='Exportar somente PDF e PNG.')
    args = parser.parse_args()
    export_outputs(tiff=not args.sem_tiff)


if __name__ == '__main__':
    main()
