"""Calcula a coerência wavelet entre as nove grandezas planares e a atividade solar.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Morlet complexa, omega0=6 e 1/12 de oitava; 999 substitutas solares por fases de Fourier, órbita fixa e semente 20261105; exclusão do COI e das margens; bandas específicas do plano XY.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
import numpy as np
import pandas as pd
from scipy import fft
from scipy.ndimage import uniform_filter1d
from scipy.signal import detrend
import configuracao as cfg

TAGS = ['SOM', 'SRA', 'SRD']
ALL_VARS = ['L_z_kg_m2_s', 'tau_z_N_m', 'r_perp_Rsun', 'a_perp_m_s2', 'a_r_m_s2', 'j_perp_m_s3', 'abs_L_z_kg_m2_s', 'abs_tau_z_N_m', 'abs_a_r_m_s2']
VARS = ALL_VARS.copy()
CFG = {'SOM': dict(dt=1 / 12, pmin=0.5, pmax=100, margin=0, bands={'2-4': (2, 4), '9-13': (9, 13), '18-24': (18, 24), '70-100': (70, 100)}), 'SRA': dict(dt=1.0, pmin=2.5, pmax=1200, margin=10, bands={'9-13': (9, 13), '18-24': (18, 24), '70-100': (70, 100), '170-230': (170, 230), '800-1200': (800, 1200)}), 'SRD': dict(dt=10.0, pmin=25, pmax=3000, margin=100, bands={'70-100': (70, 100), '170-230': (170, 230), '800-1200': (800, 1200), '1800-2600': (1800, 2600)})}
LABEL = {'r_perp_Rsun': '$r_\\perp(t)$', 'L_z_kg_m2_s': '$L_z(t)$', 'tau_z_N_m': '$\\tau_z(t)$', 'abs_L_z_kg_m2_s': '$|L_z(t)|$', 'a_r_m_s2': '$a_r(t)$', 'abs_a_r_m_s2': '$|a_r(t)|$', 'a_perp_m_s2': '$a_\\perp(t)$', 'j_perp_m_s3': '$j_\\perp(t)$', 'abs_tau_z_N_m': '$|\\tau_z(t)|$'}
SEED = 20261105

def standardized(x):
    y = detrend(np.asarray(x, dtype=np.float64), type='linear')
    sd = np.std(y)
    if not np.isfinite(y).all() or sd == 0:
        raise ValueError('Série inválida após remoção da tendência')
    return (y / sd).astype(np.float32)

class Wavelet:

    def __init__(self, n, dt, pmin, pmax, margin, dj=1 / 12):
        self.n = n
        self.nfft = fft.next_fast_len(2 * n)
        self.dj = dj
        self.ff = 4 * np.pi / (6 + np.sqrt(38))
        self.period = pmin * 2 ** (np.arange(int(np.floor(np.log2(pmax / pmin) / dj)) + 1) * dj)
        self.scale = (self.period / self.ff).astype(np.float32)
        omega = (2 * np.pi * fft.fftfreq(self.nfft, dt)).astype(np.float32)
        self.psi = (np.sqrt(2 * np.pi * self.scale[:, None] / dt) * np.pi ** (-0.25) * np.exp(-0.5 * (self.scale[:, None] * omega[None, :] - 6) ** 2) * (omega[None, :] > 0)).astype(np.float32)
        self.gauss = np.exp(-0.5 * (self.scale[:, None] * omega[None, :]) ** 2).astype(np.float32)
        self.width = max(1, int(round(0.6 / dj)))
        edge = np.minimum(np.arange(n) * dt, (n - 1 - np.arange(n)) * dt)
        self.coi = edge / np.sqrt(2) * self.ff
        self.valid = edge[None, :] >= np.maximum(np.sqrt(2) * self.scale[:, None], margin)

    def cwt(self, x):
        f = fft.fft(x, n=self.nfft, axis=-1, workers=1)
        return fft.ifft(f[..., None, :] * self.psi, axis=-1, workers=1)

    def smooth(self, x):
        q = fft.fft(x / self.scale[:, None], axis=-1, workers=1) * self.gauss
        y = fft.ifft(q, axis=-1, workers=1)
        return uniform_filter1d(y.real, self.width, axis=-2, mode='nearest') + 1j * uniform_filter1d(y.imag, self.width, axis=-2, mode='nearest')

    def power(self, w):
        return np.maximum(self.smooth(np.abs(w) ** 2).real, 1e-20)

    def coherence(self, wx, sx, wy, sy, phase=False):
        cross = self.smooth(wx * np.conj(wy))[..., :self.n]
        r = np.clip(np.abs(cross) ** 2 / (sx[..., :self.n] * sy[..., :self.n]), 0, 1)
        return (r, np.angle(cross)) if phase else r

def phase_surrogate(x, tag, draw):
    x = np.asarray(x, dtype=np.float64)
    f = np.fft.rfft(x)
    rng = np.random.default_rng(np.random.SeedSequence([SEED, TAGS.index(tag), draw]))
    phase = rng.uniform(0, 2 * np.pi, len(f))
    z = np.abs(f) * np.exp(1j * phase)
    z[0] = f[0].real
    if len(x) % 2 == 0:
        z[-1] = abs(f[-1]) * (1 if rng.integers(2) else -1)
    return np.fft.irfft(z, n=len(x)).astype(np.float32)

def analyze(tag, draws=999, workers=2):
    cfg.config_paths_ensure_directories()
    start = time.time()
    config = CFG[tag]
    frame = pd.read_csv(cfg.config_paths_aligned_path(tag))
    t = frame.decimal_year.to_numpy(float)
    solar = standardized(frame.solar.to_numpy())
    if not np.allclose(np.diff(t), config['dt'], rtol=0, atol=1e-08):
        raise ValueError(f'Cadência irregular ou lacunas em {tag}; a CWT requer amostragem uniforme')
    orbital = np.stack([standardized(frame[v].to_numpy()) for v in VARS])
    n = len(t)
    w = Wavelet(n, config['dt'], config['pmin'], config['pmax'], config['margin'])
    wx = w.cwt(orbital)
    sx = w.power(wx)
    wy = w.cwt(solar)
    sy = w.power(wy)
    observed, phase = w.coherence(wx, sx, wy, sy, True)
    masks = {'geral': w.valid}
    masks.update({k: ((w.period >= lo) & (w.period <= hi))[:, None] & w.valid for k, (lo, hi) in config['bands'].items()})
    obsmeans = np.array([[r[m].mean() if m.any() else np.nan for m in masks.values()] for r in observed])
    counts = np.zeros_like(observed, dtype=np.uint16)
    nullmeans = np.zeros((draws, len(VARS), len(masks)), dtype=np.float32)

    def one_draw(d):
        surr = phase_surrogate(solar, tag, d)
        wyr = w.cwt(surr)
        syr = w.power(wyr)
        return (d, w.coherence(wx, sx, wyr, syr))
    workers = max(1, int(workers))
    pending = []
    completed = 0
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for d in range(draws):
            pending.append(pool.submit(one_draw, d))
            if len(pending) >= workers * 2 or d == draws - 1:
                for fut in as_completed(pending):
                    idx, coh = fut.result()
                    counts += (coh >= observed).astype(np.uint16)
                    for b, m in enumerate(masks.values()):
                        if m.any():
                            nullmeans[idx, :, b] = coh[:, m].mean(axis=1)
                    completed += 1
                pending.clear()
                if completed % 25 == 0 or completed == draws:
                    print(f'{tag}: {completed}/{draws} substitutos; {time.time() - start:.1f} s; {workers} tarefas simultâneas', flush=True)
    p_local = (1 + counts.astype(np.float32)) / (draws + 1)
    rec = []
    for i, v in enumerate(VARS):
        for b, (name, m) in enumerate(masks.items()):
            validcount = int(m.sum())
            sig = (p_local[i] <= 0.05) & m
            bandp = (1 + np.count_nonzero(nullmeans[:, i, b] >= obsmeans[i, b])) / (draws + 1) if validcount else np.nan
            rec.append({'serie': tag, 'variavel': v, 'grandeza': LABEL[v], 'banda': name, 'coerencia_media': float(obsmeans[i, b]), 'significancia_media_p_local': float(p_local[i][m].mean()) if validcount else np.nan, 'p_media_banda': float(bandp), 'area_significativa_pct': 100 * sig.sum() / validcount if validcount else np.nan, 'n_celulas_significativas': int(sig.sum()), 'n_celulas_validas': validcount, 'n_substitutos': draws, 'ponto_minimo_mc': 1 / (draws + 1), 'periodo_minimo_anos': config['pmin'], 'periodo_maximo_anos': config['pmax'], 'n_amostras': n, 'inicio': float(t[0]), 'fim': float(t[-1]), 'margem_anos': config['margin']})
        out = cfg.config_paths_RESULTS
        out.mkdir(exist_ok=True)
        np.savez_compressed(out / f'{tag}_{v}.npz', t=t, period=w.period, coherence=observed[i], phase=phase[i], p_local=p_local[i], valid=w.valid, coi_period=w.coi, n_surrogates=draws)
    metric_path = cfg.config_paths_RESULTS / f'metricas_{tag}.csv'
    current = pd.DataFrame(rec)
    if len(VARS) < len(ALL_VARS) and metric_path.exists():
        previous = pd.read_csv(metric_path)
        current = pd.concat([previous[~previous.variavel.isin(VARS)], current], ignore_index=True)
    current['ordem'] = current.variavel.map({v: i for i, v in enumerate(ALL_VARS)})
    current = current.sort_values(['ordem', 'banda']).drop(columns='ordem')
    current.to_csv(metric_path, index=False)
    print(f'{tag} terminado em {time.time() - start:.1f} s', flush=True)


import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
import matplotlib.patheffects as pe

CICLOS_REFERENCIA = [(11, 'Schwabe (~11 a)'), (22, 'Hale (~22 a)'), (88, 'Gleissberg (~88 a)'), (210, 'Suess–de Vries (~210 a)'), (1000, 'Eddy (~1000 a)'), (2200, 'Hallstatt (~2200 a)')]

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

def summarize_phase(phase, period, mask, center):
    if not mask.any():
        return dict(phase_mean_deg=np.nan, phase_resultant=np.nan, lag_mean_yr=np.nan, lag_equivalent_yr=np.nan)
    angles = np.asarray(phase[mask], dtype=np.float64)
    vector = np.mean(np.exp(1j * angles))
    theta = float(np.angle(vector))
    periods = np.broadcast_to(period[:, None], phase.shape)[mask]
    return dict(phase_mean_deg=float(np.rad2deg(theta)), phase_resultant=float(abs(vector)), lag_mean_yr=float(np.mean(angles * periods / (2 * np.pi))), lag_equivalent_yr=float(theta * center / (2 * np.pi)))

INTERVALS = {'SOM': '1750–2026', 'SRA': '997 AEC–1899 EC', 'SRD': '6755 AEC–1885 EC'}
BAND_NAMES = {'2-4':'2–4 anos', '9-13':'Schwabe', '18-24':'Hale', '70-100':'Gleissberg',
              '170-230':'Suess-de Vries', '800-1200':'Eddy', '1800-2600':'Hallstatt'}
NOTE = ('Morlet complexa, omega0=6, passo de 1/12 de oitava. Tendência linear removida e padronização de ambas as séries. '
        'Órbita fixa e 999 substitutas solares por randomização de fases, semente 20261105. '
        'p local e p da média da banda são testes distintos; a média dos p locais não substitui p da média da banda. '
        'Área significativa: fração de células válidas com p local <=0,05; exclusão do COI e das margens. '
        'Sem correção por comparações múltiplas. Fase: W_orbital vezes conjugado(W_solar), positiva para antecedência orbital. '
        'Fase média circular e defasagem calculadas na banda e nas áreas significativas; defasagem não determina atraso causal único.')


def load_map(tag, variable):
    with np.load(cfg.config_paths_RESULTS / f'{tag}_{variable}.npz') as archive:
        data = {key: archive[key].copy() for key in archive.files}
    if int(data['n_surrogates']) != 999:
        raise ValueError('A exportação dos resultados requer 999 substitutas por par.')
    return data


def band_summary():
    rows = []
    for tag, config in CFG.items():
        metrics = pd.read_csv(cfg.config_paths_RESULTS / f'metricas_{tag}.csv')
        for variable in ALL_VARS:
            data = load_map(tag, variable)
            for band, (lo, hi) in config['bands'].items():
                mask = data['valid'] & ((data['period'] >= lo) & (data['period'] <= hi))[:, None]
                significant = mask & (data['p_local'] <= .05)
                row = metrics[(metrics.variavel == variable) & (metrics.banda == band)].iloc[0]
                np.testing.assert_allclose(data['coherence'][mask].mean(), row.coerencia_media, atol=2e-7)
                area = float(100 * significant.sum() / mask.sum())
                np.testing.assert_allclose(area, row.area_significativa_pct, atol=1e-10)
                record = dict(serie=tag, grandeza=variable, familia='Dinâmica angular orbital' if variable in
                    ['L_z_kg_m2_s','tau_z_N_m','abs_L_z_kg_m2_s','abs_tau_z_N_m'] else 'Movimento planar',
                    banda=BAND_NAMES[band], periodo_minimo_anos=lo, periodo_maximo_anos=hi,
                    coerencia_media_banda=float(row.coerencia_media), p_media_banda=float(row.p_media_banda),
                    media_p_local_banda=float(data['p_local'][mask].mean()), area_significativa_pct=area,
                    celulas_validas=int(mask.sum()), celulas_significativas=int(significant.sum()),
                    coerencia_media_area_significativa=float(data['coherence'][significant].mean()) if significant.any() else np.nan,
                    numero_substitutas=int(data['n_surrogates']))
                for suffix, selection in [('banda', mask), ('area_significativa', significant)]:
                    phase = summarize_phase(data['phase'], data['period'], selection, np.sqrt(lo*hi))
                    record[f'fase_media_circular_{suffix}_graus'] = phase['phase_mean_deg']
                    record[f'resultante_circular_{suffix}'] = phase['phase_resultant']
                    record[f'defasagem_media_{suffix}_anos'] = phase['lag_mean_yr']
                    record[f'defasagem_equivalente_{suffix}_anos'] = phase['lag_equivalent_yr']
                rows.append(record)
    return pd.DataFrame(rows)


def paint_map(fig, ax, tag, variable):
    data = load_map(tag, variable)
    t, period = data['t'], data['period']
    r, p, valid, phase = data['coherence'], data['p_local'], data['valid'], data['phase']
    field = ax.contourf(t, period, r, levels=np.linspace(0,1,26), cmap='turbo', vmin=0, vmax=1, zorder=-10)
    ax.set_rasterization_zorder(-5)
    coi = np.clip(data['coi_period'], period[0], period[-1])
    ax.fill_between(t, coi, period[-1], color='white', alpha=.32, lw=0, zorder=5)
    ax.plot(t, coi, color='white', ls=(0,(1.1,2.1)), lw=.8,
            path_effects=[pe.Stroke(linewidth=1.7, foreground='black'),pe.Normal()], zorder=7)
    margin = CFG[tag]['margin']
    if margin:
        for left,right in [(t[0],t[0]+margin),(t[-1]-margin,t[-1])]:
            ax.axvspan(left,right,color='#bcbcbc',alpha=.18,lw=0,zorder=4)
    if ((p<=.05)&valid).any():
        ax.contour(t,period,np.ma.masked_where(~valid,p),levels=[.05],colors='black',linewidths=.4,zorder=7)
    ti = np.linspace(2,len(t)-3,64,dtype=int)
    si = np.linspace(1,len(period)-2,22,dtype=int)
    jj,ii = np.meshgrid(si,ti,indexing='ij')
    keep = valid[jj,ii] & (r[jj,ii]>=.5)
    ax.quiver(t[ii[keep]],period[jj[keep]],np.cos(phase[jj[keep],ii[keep]]),np.sin(phase[jj[keep],ii[keep]]),
              angles='uv',scale=40,width=.0021,headwidth=3.5,headlength=4.5,headaxislength=4,
              color='#111111',alpha=.86,zorder=8)
    for reference,name in CICLOS_REFERENCIA:
        if period[0]<=reference<=period[-1]:
            ax.axhline(reference,color='#292929',ls=(0,(1,2.2)),lw=.6,alpha=.6,zorder=3)
            ax.text(.012,reference,name,transform=ax.get_yaxis_transform(),ha='left',va='bottom',fontsize=7,
                    bbox=dict(facecolor='white',edgecolor='none',alpha=.76,pad=.6),zorder=9)
    ax.set_yscale('log',base=2)
    ax.set_ylim(period[-1],period[0])
    ax.set_xlim(t[0],t[-1])
    ticks=[v for v in [.5,1,2,4,8,16,32,64,128,256,512,1024,2048] if period[0]<=v<=period[-1]]
    ax.set_yticks(ticks,labels=[f'{v:g}' for v in ticks])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_ylabel('Período (anos)')
    ax.set_xlabel('Ano' if tag=='SOM' else 'Ano astronômico')
    ax.tick_params(length=3,pad=2)
    symbol=LABEL[variable].strip('$')
    solar='NGM' if tag=='SRD' else 'NMS'
    title=rf'${symbol}\times\mathrm{{{solar}}}(t)$ — {tag} ({INTERVALS[tag]})'
    ax.text(0,1.025,title,transform=ax.transAxes,ha='left',va='bottom',fontsize=9)
    legenda_no_coi(ax,t,data['coi_period'],fontsize=7.5)
    return field


def draw_map(tag, variable, path, tiff=True):
    cfg.configurar_graficos()
    plt.rcParams.update({'font.size':8,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8})
    fig=plt.figure(figsize=(190/25.4,98/25.4))
    ax=fig.add_axes([.075,.105,.81,.82])
    cax=fig.add_axes([.907,.105,.021,.82])
    field=paint_map(fig,ax,tag,variable)
    colorbar=fig.colorbar(field,cax=cax,ticks=[0,.25,.5,.75,1])
    colorbar.set_label('Coerência wavelet $R^2$',fontsize=8.5)
    colorbar.ax.tick_params(labelsize=8,length=3,pad=2)
    cfg.salvar_grafico(fig,path,mixed=True,tiff=tiff)
    plt.close(fig)
def export_outputs(tiff=True):
    folder=cfg.pasta_saida('Análise de coerência wavelet')
    cfg.salvar_tabela(band_summary(),folder,'Resumo wavelet por banda',NOTE,split_column='serie')
    for tag in TAGS:
        for variable in ALL_VARS:
            draw_map(tag,variable,folder/f'{tag} {variable}',tiff=tiff)
        print(f'{tag}: nove mapas individuais exportados.',flush=True)


def main():
    import argparse
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--processos', type=int, default=2,
                        help='Número de tarefas simultâneas para as 999 séries substitutas.')
    parser.add_argument('--sem-tiff', action='store_true', help='Exportar somente PDF e PNG.')
    args = parser.parse_args()
    for tag in TAGS:
        analyze(tag, draws=999, workers=args.processos)
    export_outputs(tiff=not args.sem_tiff)


if __name__ == '__main__':
    main()
