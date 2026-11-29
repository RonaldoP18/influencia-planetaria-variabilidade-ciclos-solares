"""analise_wavelet.py
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Objetivo: Calcular coerência wavelet e exportar mapas individuais e tabelas por banda.
Método: Morlet complexa, omega0=6, passo de 1/12 de oitava; 999 substitutas solares por randomização de fases; órbita fixa; exclusão do COI; testes locais e da média de cada banda.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
from configuracao import pasta_saida, salvar_grafico, salvar_tabela
import hashlib
import json
import time
import numpy as np
import pandas as pd
from scipy import fft
from scipy.ndimage import uniform_filter1d
from scipy.signal import detrend
from configuracao import config_paths_aligned_path
from configuracao import config_paths_RESULTS
from configuracao import config_paths_CACHE
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
import matplotlib.patheffects as pe
wavelet_core_CFG = {'SOM': dict(dt=1 / 12, pmin=0.5, pmax=100, margin=0, bands={'0.5-1.2': (0.5, 1.2), '9-13': (9, 13), '18-24': (18, 24)}), 'SRA': dict(dt=1.0, pmin=2.5, pmax=800, margin=10, bands={'9-13': (9, 13), '18-24': (18, 24), '80-120': (80, 120), '180-240': (180, 240)}), 'SRD': dict(dt=10.0, pmin=25, pmax=3000, margin=100, bands={'80-120': (80, 120), '180-240': (180, 240), '800-1200': (800, 1200), '2000-2600': (2000, 2600)})}

def wavelet_core_standardized(x, mode='center'):
    raw = np.asarray(x, dtype=np.float64)
    if mode == 'linear':
        z = detrend(raw, axis=-1, type='linear')
    elif mode == 'center':
        z = raw - raw.mean(axis=-1, keepdims=True)
    else:
        raise ValueError('Preparação desconhecida')
    sd = np.std(z, axis=-1, keepdims=True)
    if np.any(sd <= 0) or not np.isfinite(z).all():
        raise ValueError('Série inválida após preparação')
    return (z / sd).astype(np.float32)

class wavelet_core_Wavelet:

    def __init__(self, n, dt, pmin, pmax, margin=0, dj=1 / 12, workers=2):
        self.n = n
        self.nfft = fft.next_fast_len(2 * n)
        self.workers = workers
        self.ff = 4 * np.pi / (6 + np.sqrt(38))
        self.period = pmin * 2 ** (np.arange(int(np.floor(np.log2(pmax / pmin) / dj)) + 1) * dj)
        self.scale = (self.period / self.ff).astype(np.float32)
        omega = (2 * np.pi * fft.fftfreq(self.nfft, dt)).astype(np.float32)
        self.psi = (np.sqrt(2 * np.pi * self.scale[:, None] / dt) * np.pi ** (-0.25) * np.exp(-0.5 * (self.scale[:, None] * omega[None, :] - 6) ** 2) * (omega[None, :] > 0)).astype(np.float32)
        self.gauss = np.exp(-0.5 * (self.scale[:, None] * omega[None, :]) ** 2).astype(np.float32)
        self.width = max(1, int(round(0.6 / dj)))
        t = np.arange(n) * dt
        edge = np.minimum(t, t[-1] - t)
        self.coi_period = edge / np.sqrt(2) * self.ff
        self.valid = edge[None, :] >= np.maximum(np.sqrt(2) * self.scale[:, None], margin)
        self.valid &= np.arange(n)[None, :] >= 0

    def cwt(self, x):
        f = fft.fft(x, n=self.nfft, axis=-1, workers=self.workers)
        return fft.ifft(f[..., None, :] * self.psi, axis=-1, workers=self.workers)

    def smooth(self, x):
        transformed = fft.fft(x / self.scale[:, None], axis=-1, workers=self.workers)
        transformed *= self.gauss
        y = fft.ifft(transformed, axis=-1, workers=self.workers)
        return uniform_filter1d(y.real, self.width, axis=-2, mode='nearest') + 1j * uniform_filter1d(y.imag, self.width, axis=-2, mode='nearest')

    def power(self, w):
        return np.maximum(self.smooth(abs(w) ** 2).real, 1e-20)

    def coherence(self, wx, sx, wy, sy, phase=False):
        cross = self.smooth(wx * np.conj(wy))
        r = np.clip(abs(cross[..., :self.n]) ** 2 / (sx[..., :self.n] * sy[..., :self.n]), 0, 1)
        if not np.isfinite(r).all():
            raise ValueError('Coerência não finita')
        return (r, np.angle(cross[..., :self.n])) if phase else r

def wavelet_core_selftest():
    n = 512
    t = np.arange(n, dtype=float)
    x = wavelet_core_standardized(np.cos(2 * np.pi * t / 16))
    y = wavelet_core_standardized(np.cos(2 * np.pi * t / 16 - np.pi / 2))
    w = wavelet_core_Wavelet(n, 1, 4, 64)
    wx, wy = (w.cwt(x), w.cwt(y))
    r, phase = w.coherence(wx, w.power(wx), wy, w.power(wy), True)
    j = np.argmin(abs(w.period - 16))
    m = (t > 128) & (t < 384)
    assert np.median(r[j, m]) > 0.99
    ph = np.angle(np.mean(np.exp(1j * phase[j, m])))
    assert abs(ph - np.pi / 2) < 0.03, (ph, np.pi / 2)
    r2 = w.coherence(wx, w.power(wx), -wy, w.power(wy))
    assert np.max(abs(r - r2)) < 1e-05
    assert np.max(abs(wavelet_core_standardized(7 * np.cos(2 * np.pi * t / 16) + 20) - x)) < 1e-05
    print('Validação: coerência, fase +pi/2, inversão de sinal e unidades aprovadas', flush=True)
wavelet_analysis_SEED = 20261105
wavelet_analysis_SIGNED = ['z_Rsun', 'vz_m_s', 'az_m_s2', 'jz_m_s3']
wavelet_analysis_VARIABLES = wavelet_analysis_SIGNED + ['abs_' + v for v in wavelet_analysis_SIGNED]

def wavelet_analysis_surrogate(solar: np.ndarray, tag: str, index: int) -> np.ndarray:
    x = np.asarray(solar, dtype=np.float64)
    spectrum = np.fft.rfft(x)
    rng = np.random.default_rng(np.random.SeedSequence([wavelet_analysis_SEED, list(wavelet_core_CFG).index(tag), int(index)]))
    randomized = np.abs(spectrum) * np.exp(1j * rng.uniform(0, 2 * np.pi, len(spectrum)))
    randomized[0] = spectrum[0].real
    if len(x) % 2 == 0:
        randomized[-1] = abs(spectrum[-1]) * (1 if rng.integers(2) else -1)
    return np.fft.irfft(randomized, n=len(x))

def wavelet_analysis_calculate(tag: str, draws: int=999, workers: int=2) -> None:
    started = time.time()
    config_paths_RESULTS.mkdir(parents=True, exist_ok=True)
    config_paths_CACHE.mkdir(parents=True, exist_ok=True)
    config = wavelet_core_CFG[tag]
    frame = pd.read_csv(config_paths_aligned_path(tag))
    solar_raw = frame['solar'].to_numpy(dtype=np.float64)
    times = frame['decimal_year'].to_numpy(dtype=np.float64)
    solar = wavelet_core_standardized(solar_raw, 'linear')
    orbital = wavelet_core_standardized(np.array([frame[v].to_numpy() for v in wavelet_analysis_VARIABLES]), 'linear')
    n = len(solar)
    w = wavelet_core_Wavelet(n, config['dt'], config['pmin'], config['pmax'], config['margin'], workers=workers)
    wx = w.cwt(orbital)
    sx = w.power(wx)
    wy = w.cwt(solar)
    sy = w.power(wy)
    observed, phase = w.coherence(wx, sx, wy, sy, True)
    masks = {'total': w.valid}
    masks.update({name: ((w.period >= lo) & (w.period <= hi))[:, None] & w.valid for name, (lo, hi) in config['bands'].items()})
    band_names = list(masks)
    obs_mean = np.array([[r[m].mean() for m in masks.values()] for r in observed])
    counts = np.zeros_like(observed, dtype=np.uint16)
    null_mean = np.empty((draws, len(wavelet_analysis_VARIABLES), len(masks)), dtype=np.float32)
    spectrum_ref = np.abs(np.fft.rfft(solar.astype(np.float64)))
    max_spectrum_error = 0.0
    checkpoint = config_paths_CACHE / f'{tag}_checkpoint.npz'
    fingerprint = json.dumps({'tag': tag, 'input_sha256': hashlib.sha256(config_paths_aligned_path(tag).read_bytes()).hexdigest(), 'draws': draws, 'seed': wavelet_analysis_SEED, 'variables': wavelet_analysis_VARIABLES, 'config': config}, sort_keys=True)
    begin = 0
    if checkpoint.exists():
        with np.load(checkpoint, allow_pickle=False) as data:
            if data['fingerprint'].item() != fingerprint:
                raise ValueError(f'Checkpoint incompatível: {checkpoint}')
            begin = int(data['done'])
            counts = data['counts'].copy()
            null_mean[:begin] = data['null_mean']
            max_spectrum_error = float(data['max_spectrum_error'])
    print(f'{tag}: {len(wavelet_analysis_VARIABLES)} pares, {n} amostras, retomada {begin}/{draws}', flush=True)
    for i in range(begin, draws):
        solar_null = wavelet_analysis_surrogate(solar, tag, i)
        err = float(np.max(np.abs(np.abs(np.fft.rfft(solar_null)) - spectrum_ref)) / spectrum_ref.max())
        max_spectrum_error = max(max_spectrum_error, err)
        if err > 1e-12:
            raise ArithmeticError(f'O substituto {i} não preservou o espectro: {err}')
        wy_null = w.cwt(solar_null.astype(np.float32))
        sy_null = w.power(wy_null)
        coherence_null = w.coherence(wx, sx, wy_null, sy_null)
        counts += (coherence_null >= observed).astype(np.uint16)
        for b, mask in enumerate(masks.values()):
            null_mean[i, :, b] = coherence_null[:, mask].mean(axis=-1)
        if (i + 1) % 100 == 0 or i + 1 == draws:
            np.savez_compressed(checkpoint, fingerprint=fingerprint, done=i + 1, counts=counts, null_mean=null_mean[:i + 1], max_spectrum_error=max_spectrum_error)
        if (i + 1) % 100 == 0 or i + 1 == draws:
            print(f'{tag}: {i + 1}/{draws}; {time.time() - started:.1f} s', flush=True)
    local_p = (1 + counts.astype(np.float32)) / (draws + 1)
    records = []
    for j, variable in enumerate(wavelet_analysis_VARIABLES):
        for b, (band, mask) in enumerate(masks.items()):
            local_sig = (local_p[j] <= 0.05) & mask
            records.append({'serie': tag, 'variavel': variable, 'banda': band, 'coerencia_media': float(obs_mean[j, b]), 'p_media_banda': float((1 + np.count_nonzero(null_mean[:, j, b] >= obs_mean[j, b])) / (draws + 1)), 'area_sig_pct': float(100 * local_sig.sum() / mask.sum()), 'coeficientes_significativos': int(local_sig.sum()), 'coeficientes_validos': int(mask.sum()), 'n_substitutos': draws, 'resolucao_p': 1 / (draws + 1)})
        np.savez_compressed(config_paths_RESULTS / f'{tag}_{variable}.npz', t=times, period=w.period, coherence=observed[j], phase=phase[j], p_local=local_p[j], valid=w.valid, coi_period=w.coi_period, n_surrogates=draws, orbit_fixed=True)
    pd.DataFrame(records).to_csv(config_paths_RESULTS / f'resultados_{tag}.csv', index=False)
    metadata = {'serie': tag, 'draws': draws, 'seed': wavelet_analysis_SEED, 'variables': wavelet_analysis_VARIABLES, 'sample_count': n, 'interval': [float(times[0]), float(times[-1])], 'filter': 'Butterworth ordem 6 em SOS, aplicado para frente e para trás (fase zero); SOM mensal sem corte adicional', 'boundary': 'sem espelhamento; filtragem orbital com contexto real das efemérides antes/depois do intervalo solar', 'null': 'órbita fixa; 999 substitutos solares por randomização independente das fases Fourier', 'preprocess': 'remoção linear e padronização por desvio-padrão dos resíduos, nas duas séries observadas', 'phase_convention': 'W_orbital * conjugado(W_solar); fase positiva indica antecedência orbital', 'local_p': '(1 + número de coerências substitutas >= observada)/1000, calculado em cada célula', 'band_p': '(1 + número de médias substitutas da banda >= média observada)/1000', 'significance_area': 'percentual de células tempo-log2(período) válidas com p_local <= 0,05', 'multiple_comparison_correction': False, 'morlet_omega0': 6, 'dj': 1 / 12, 'coi': 'incluído; margens comuns adicionais definidas por conjunto', 'max_spectral_relative_error': max_spectrum_error, 'daily_module_before_averaging': True, 'elapsed_seconds': time.time() - started}
    (config_paths_RESULTS / f'metodologia_{tag}.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding='utf-8')
    print(f'{tag}: finalizado em {time.time() - started:.1f} s', flush=True)
matplotlib.use('Agg')
CICLOS_REFERENCIA = [(11, 'Schwabe (~11 a)'), (22, 'Hale (~22 a)'), (88, 'Gleissberg (~88 a)'), (210, 'Suess–de Vries (~210 a)'), (1000, 'Eddy (~1000 a)'), (2200, 'Hallstatt (~2200 a)')]
plot_wavelet_WIDTH_MM, plot_wavelet_HEIGHT_MM = (190, 64)

def hash_arquivo(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def carregar_mapa(base, tag, variable):
    path = config_paths_RESULTS / f'{tag}_{variable}.npz'
    with np.load(path, allow_pickle=False) as loaded:
        data = {key: loaded[key].copy() for key in loaded.files}
    assert bool(data['orbit_fixed']) and int(data['n_surrogates']) == 999
    assert data['coherence'].shape == data['phase'].shape == data['p_local'].shape == data['valid'].shape
    data['source'] = str(path)
    data['sha256'] = hash_arquivo(path)
    return data

def legenda_no_coi(ax, t, coi_period, fontsize=7.0):
    """Mantém a legenda inteira no canto inferior direito da região externa ao COI."""
    white = Line2D([], [], color='white', ls=(0, (1.1, 2.1)), lw=0.8, path_effects=[pe.Stroke(linewidth=1.7, foreground='black'), pe.Normal()])
    handles = [Line2D([], [], color='black', lw=0.4), white]
    for labels in [['$p_{\\mathrm{local}}\\leq0{,}05$', 'Limite do COI'], ['$p_{\\mathrm{local}}\\leq0{,}05$', 'COI']]:
        for size in np.arange(fontsize, 5.49, -0.25):
            old = ax.get_legend()
            if old is not None:
                old.remove()
            legend = ax.legend(handles, labels, loc='lower right', fontsize=float(size), frameon=True, framealpha=0.86, facecolor='white', edgecolor='#777777', borderaxespad=0.22, borderpad=0.22, handlelength=1.5, handletextpad=0.45, labelspacing=0.15)
            legend.set_zorder(12)
            ax.figure.canvas.draw()
            box = legend.get_window_extent(ax.figure.canvas.get_renderer())
            area = ax.get_window_extent()
            xleft, ptop = ax.transData.inverted().transform((box.x0, box.y1))
            xright, pbottom = ax.transData.inverted().transform((box.x1, box.y0))
            times = np.linspace(xleft, xright, 101)
            boundary = np.clip(np.interp(times, t, coi_period), *sorted(ax.get_ylim()))
            inside = box.x0 >= area.x0 and box.x1 <= area.x1 and (box.y0 >= area.y0) and (box.y1 <= area.y1)
            if inside and ptop >= float(boundary.max()):
                return (legend, {'inside_axes': True, 'inside_coi_shading': True, 'location': 'lower right', 'font_points': float(size), 'labels': labels, 'top_period': float(ptop), 'maximum_coi_period_under_legend': float(boundary.max()), 'bounds_axes': [float(v) for v in ax.transAxes.inverted().transform(box).flatten()]})
    raise ValueError('A legenda não coube na área sombreada do COI.')
WAVELET_NOTE = 'Coerência wavelet Morlet complexa (omega0=6, passo de 1/12 de oitava).\nAs duas séries têm a tendência linear removida e são padronizadas. A órbita é mantida fixa.\nAs significâncias local e da média da banda são estimadas com 999 substitutas solares por randomização de fases de Fourier.\np=(1+contagem de valores substitutos maiores ou iguais ao observado)/1000. Não há correção por comparações múltiplas.\nO domínio válido exclui o cone de influência e as margens temporais definidas por conjunto.\nA área significativa é a porcentagem de células válidas com p local <=0,05. O p da média da banda não é a média dos p locais.\nFase: W_orbital vezes conjugado de W_solar. Fase positiva indica antecedência orbital, módulo um período.\nA fase média é circular; a resultante circular indica a concentração das fases (0 a 1).\nA defasagem média é a média aritmética de fase*período/(2*pi), no ramo principal (-pi,pi].\nA defasagem equivalente converte a fase média circular usando o centro geométrico da banda. Não é um atraso causal único.\nAs estatísticas são calculadas na banda válida e, separadamente, apenas em suas áreas localmente significativas.\nNas escalas milenares, a cobertura válida pode abranger poucas oscilações; considerar a duração do registro e o COI.'

def summarize_phase(phase, period, mask, center):
    if not mask.any():
        return dict(phase_mean_deg=np.nan, phase_resultant=np.nan, lag_mean_yr=np.nan, lag_equivalent_yr=np.nan)
    angles = np.asarray(phase[mask], dtype=np.float64)
    vector = np.mean(np.exp(1j * angles))
    theta = float(np.angle(vector))
    periods = np.broadcast_to(period[:, None], phase.shape)[mask]
    return dict(phase_mean_deg=float(np.rad2deg(theta)), phase_resultant=float(abs(vector)), lag_mean_yr=float(np.mean(angles * periods / (2 * np.pi))), lag_equivalent_yr=float(theta * center / (2 * np.pi)))

def wavelet_band_summary():
    rows = []
    band_names = {'0.5-1.2': 'Anual/subanual', '9-13': 'Schwabe', '18-24': 'Hale', '80-120': 'Gleissberg', '180-240': 'Suess-de Vries', '800-1200': 'Eddy', '2000-2600': 'Hallstatt'}
    for tag, cfg in wavelet_core_CFG.items():
        published = pd.read_csv(config_paths_RESULTS / f'resultados_{tag}.csv')
        for variable in wavelet_analysis_VARIABLES:
            with np.load(config_paths_RESULTS / f'{tag}_{variable}.npz') as data:
                period = data['period']
                r = data['coherence']
                phase = data['phase']
                valid = data['valid']
                p = data['p_local']
                for band, (lo, hi) in cfg['bands'].items():
                    mask = valid & ((period >= lo) & (period <= hi))[:, None]
                    significant = mask & (p <= 0.05)
                    source = published[(published.variavel == variable) & (published.banda == band)].iloc[0]
                    np.testing.assert_allclose(r[mask].mean(), source.coerencia_media, atol=2e-07)
                    area = 100 * significant.sum() / mask.sum()
                    np.testing.assert_allclose(area, source.area_sig_pct, atol=1e-10)
                    row = dict(series=tag, variable=variable, band=band_names[band], period_min_yr=lo, period_max_yr=hi, coherence_mean_band=float(source.coerencia_media), p_mean_band=float(source.p_media_banda), significant_area_percent=float(area), valid_cells=int(mask.sum()), significant_cells=int(significant.sum()), coherence_mean_significant=float(r[significant].mean()) if significant.any() else np.nan)
                    for suffix, selection in [('band', mask), ('significant', significant)]:
                        row.update({f'{key}_{suffix}': value for key, value in summarize_phase(phase, period, selection, np.sqrt(lo * hi)).items()})
                    row['surrogates'] = int(data['n_surrogates'])
                    rows.append(row)
    return pd.DataFrame(rows)

def draw_individual_wavelet(tag, variable, path, tiff=True):
    from configuracao import configurar_graficos
    configurar_graficos()
    plt.rcParams.update({'font.size': 8, 'axes.labelsize': 8.5, 'xtick.labelsize': 8, 'ytick.labelsize': 8})
    data = carregar_mapa(None, tag, variable)
    t, period, r, phase, valid, p = (data[k] for k in ['t', 'period', 'coherence', 'phase', 'valid', 'p_local'])
    fig = plt.figure(figsize=(190 / 25.4, 100 / 25.4))
    grid = fig.add_gridspec(1, 2, left=0.075, right=0.93, bottom=0.12, top=0.94, width_ratios=[1, 0.025], wspace=0.055)
    ax = fig.add_subplot(grid[0, 0])
    cax = fig.add_subplot(grid[0, 1])
    field = ax.contourf(t, period, r, levels=np.linspace(0, 1, 31), cmap='turbo', vmin=0, vmax=1, zorder=-10)
    ax.set_rasterization_zorder(-5)
    coi = np.clip(data['coi_period'], period[0], period[-1])
    ax.fill_between(t, coi, period[-1], color='white', alpha=0.32, lw=0, zorder=5)
    ax.plot(t, coi, color='white', ls=(0, (1.1, 2.1)), lw=0.8, path_effects=[pe.Stroke(linewidth=1.7, foreground='black'), pe.Normal()], zorder=7)
    margin = wavelet_core_CFG[tag]['margin']
    if margin:
        for left, right in [(t[0], t[0] + margin), (t[-1] - margin, t[-1])]:
            ax.axvspan(left, right, color='#bcbcbc', alpha=0.18, lw=0, zorder=4)
    if ((p <= 0.05) & valid).any():
        ax.contour(t, period, np.ma.masked_where(~valid, p), levels=[0.05], colors='black', linewidths=0.4, zorder=7)
    jj, ii = np.meshgrid(np.unique(np.rint(np.linspace(0, len(period) - 1, 22)).astype(int)), np.unique(np.rint(np.linspace(0, len(t) - 1, 64)).astype(int)), indexing='ij')
    keep = valid[jj, ii] & (r[jj, ii] >= 0.5)
    ax.quiver(t[ii[keep]], period[jj[keep]], np.cos(phase[jj[keep], ii[keep]]), np.sin(phase[jj[keep], ii[keep]]), angles='uv', scale=40, width=0.0021, headwidth=3.5, headlength=4.5, headaxislength=4, color='#111111', alpha=0.86, zorder=8)
    for reference, name in CICLOS_REFERENCIA:
        if period[0] <= reference <= period[-1]:
            ax.axhline(reference, color='#292929', ls=(0, (1, 2.2)), lw=0.6, alpha=0.6, zorder=3)
            ax.text(0.012, reference, name, transform=ax.get_yaxis_transform(), ha='left', va='bottom', fontsize=7, bbox=dict(facecolor='white', edgecolor='none', alpha=0.76, pad=0.6), zorder=9)
    ax.set_yscale('log', base=2)
    ax.set_ylim(period[-1], period[0])
    ax.set_xlim(t[0], t[-1])
    ticks = [v for v in [0.5, 1, 2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048] if period[0] <= v <= period[-1]]
    ax.set_yticks(ticks, labels=[f'{v:g}' for v in ticks])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel('Período (anos)')
    ax.set_xlabel('Ano' if tag == 'SOM' else 'Ano astronômico')
    ax.tick_params(length=3, pad=2)
    expr = {'z_Rsun': 'z(t)', 'vz_m_s': 'v_z(t)', 'az_m_s2': 'a_z(t)', 'jz_m_s3': 'j_z(t)'}
    symbol = expr[variable.removeprefix('abs_')]
    if variable.startswith('abs_'):
        symbol = '|' + symbol + '|'
    solar = 'NGM' if tag == 'SRD' else 'NMS'
    intervalo = {'SOM': '1750–2026', 'SRA': '997 AEC–1899 EC', 'SRD': '6755 AEC–1885 EC'}[tag]
    ax.text(0, 1.025, f'${symbol}\\times\\mathrm{{{solar}}}(t)$ — {tag} ({intervalo})', transform=ax.transAxes, ha='left', va='bottom', fontsize=9)
    cb = fig.colorbar(field, cax=cax, ticks=[0, 0.25, 0.5, 0.75, 1])
    cb.set_label('Coerência wavelet $R^2$', fontsize=8.5)
    cb.ax.tick_params(labelsize=8, length=3, pad=2)
    legenda_no_coi(ax, t, data['coi_period'], fontsize=7.5)
    salvar_grafico(fig, path, mixed=True, tiff=tiff)
    plt.close(fig)

def export_wavelet_outputs(tiff=True):
    output = pasta_saida('Análise de coerência wavelet')
    summary = wavelet_band_summary()
    salvar_tabela(summary, output, 'Resumo wavelet por banda', WAVELET_NOTE, split_column='series')
    (output / 'README.txt').write_text(WAVELET_NOTE, encoding='utf-8')
    for tag in wavelet_core_CFG:
        for variable in wavelet_analysis_VARIABLES:
            draw_individual_wavelet(tag, variable, output / f'{tag} {variable}', tiff=tiff)
    print('Wavelet: 24 mapas individuais e 88 resumos por banda, com fase circular e defasagem.', flush=True)
