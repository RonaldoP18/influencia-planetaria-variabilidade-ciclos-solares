"""Analisa configurações astronômicas de Vênus, Terra e Júpiter, flares e EMCs.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Catálogo VTJ fornecido; janelas inclusivas de ±15 e ±30 dias, união sem duplicar dias e calendário de validade fornecido; 999 deslocamentos circulares por ciclo solar; razão de taxas pela média nula; p centrado na média e p pelas duas caudas empíricas identificados separadamente.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
import argparse
import sys
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np
import pandas as pd
import configuracao as cfg

N_SHIFTS=999
WINDOWS=(15,30)
FAMILIES=('Alinhamento','Oposição','Quadratura')
OUTCOMES=('flare_C','flare_M','flare_X','cme_C','cme_O','cme_R','cme_ER')
START=pd.Timestamp('1996-01-01')
END=pd.Timestamp('2026-10-30')
EVENT_STYLE={'Alinhamento':('o',1.090),'Quadratura':('s',1.070),'Oposição':('D',1.050)}
TIFF=True

def solar_cycle(date):
    if date < pd.Timestamp("2008-12-01"):
        return 23
    if date < pd.Timestamp("2019-12-01"):
        return 24
    return 25


def shifted_by_cycle(events, rng):
    bounds = {
        23: (START, pd.Timestamp("2008-11-30")),
        24: (pd.Timestamp("2008-12-01"), pd.Timestamp("2019-11-30")),
        25: (pd.Timestamp("2019-12-01"), END),
    }
    shifted = []
    frame = pd.DataFrame({"date": events, "cycle": events.map(solar_cycle)})
    for cycle, group in frame.groupby("cycle"):
        low, high = bounds[cycle]
        span = (high - low).days + 1
        offset = int(rng.integers(0, span))
        shifted.extend(low + pd.Timedelta(days=((date - low).days + offset) % span) for date in group.date)
    return pd.Series(shifted)


def window_mask(events, half_window, index):
    mask = np.zeros(len(index), dtype=bool)
    for date in events:
        mask |= (index >= date - pd.Timedelta(days=half_window)) & (index <= date + pd.Timedelta(days=half_window))
    return mask


def daily_outcomes(flares, cmes, index):
    grouped = flares.groupby(["date", "class"]).size().unstack(fill_value=0)
    result = {
        f"flare_{label}": grouped.get(label, pd.Series(dtype=float)).reindex(index, fill_value=0)
        for label in ("C", "M", "X")
    }
    for label in ("C", "O", "R", "ER"):
        result[f"cme_{label}"] = cmes[cmes.score_class.eq(label)].groupby("date").size().reindex(index, fill_value=0)
    return result


def interpolate_ssn(dates, panel):
    x = panel.month_date.map(pd.Timestamp.toordinal).to_numpy(float)
    xi = pd.Series(pd.to_datetime(dates)).map(pd.Timestamp.toordinal).to_numpy(float)
    return np.interp(xi, x, panel.ssn.to_numpy(float))


def event_handles():
    handles = [Line2D([], [], color="black", lw=1.2, label="NMS mensal médio")]
    handles.extend(Line2D([], [], ls="none", marker=marker, color="#17365D", markersize=6, label=family) for family, (marker, _) in EVENT_STYLE.items())
    return handles


def bh_adjust(p):
    p = np.asarray(p, float); out = np.full(len(p), np.nan); valid = np.isfinite(p)
    values = p[valid]; n = len(values)
    if not n: return out
    order = np.argsort(values); ranked = values[order]
    adjusted = np.minimum.accumulate((ranked*n/np.arange(1, n+1))[::-1])[::-1]
    restored = np.empty(n); restored[order] = np.minimum(adjusted, 1.0); out[valid] = restored
    return out


def calculate(base, events, outcomes, validity):
    index = pd.date_range(base.START, base.END, freq="D")
    validity = validity.set_index("date").reindex(index)
    valid_flare = validity.valid_flare.fillna(False).to_numpy(bool)
    valid_cme = validity.valid_cme.fillna(False).to_numpy(bool)
    rows = []
    for family_index, family in enumerate(base.FAMILIES):
        dates = events.loc[events.Familia.eq(family), "date"].sort_values().reset_index(drop=True)
        rng = np.random.default_rng(20261030 + family_index)
        shifted = [base.shifted_by_cycle(dates, rng) for _ in range(base.N_SHIFTS)]
        for half_window in base.WINDOWS:
            observed_mask = base.window_mask(dates, half_window, index)
            null_masks = np.vstack([base.window_mask(item, half_window, index) for item in shifted])
            for outcome in base.OUTCOMES:
                values = outcomes[outcome].to_numpy(float)
                valid = valid_cme if outcome.startswith("cme_") else valid_flare
                valid_days = int(np.sum(observed_mask & valid))
                observed_count = float(np.sum(values[observed_mask & valid]))
                observed_rate = observed_count/valid_days if valid_days else np.nan
                denominators = null_masks @ valid.astype(float)
                keep = denominators > 0
                null_rates = (null_masks[keep] @ np.where(valid, values, 0.0))/denominators[keep]
                mean_null = float(np.mean(null_rates)) if len(null_rates) else np.nan
                median_null = float(np.median(null_rates)) if len(null_rates) else np.nan
                q25, q75 = np.quantile(null_rates, [.25, .75]) if len(null_rates) else (np.nan, np.nan)
                p_upper = (1 + np.sum(null_rates >= observed_rate))/(len(null_rates)+1) if len(null_rates) else np.nan
                p_lower = (1 + np.sum(null_rates <= observed_rate))/(len(null_rates)+1) if len(null_rates) else np.nan
                p_two_tail = min(1.0, 2*min(p_upper, p_lower)) if len(null_rates) else np.nan
                p_center_median = ((1 + np.sum(np.abs(null_rates-median_null) >= abs(observed_rate-median_null))) /
                                   (len(null_rates)+1)) if len(null_rates) else np.nan
                rows.append({
                    "family": family, "n_events": len(dates), "window_each_side_days": half_window,
                    "outcome": outcome, "valid_window_days": valid_days, "observed_count": observed_count,
                    "observed_daily_rate": observed_rate, "null_mean_daily_rate": mean_null,
                    "null_median_daily_rate": median_null, "null_q25": q25, "null_q75": q75,
                    "null_std": float(np.std(null_rates, ddof=1)) if len(null_rates) > 1 else np.nan,
                    "null_zero_fraction": float(np.mean(null_rates == 0)) if len(null_rates) else np.nan,
                    "n_valid_shifts": len(null_rates),
                    "rate_ratio_mean": observed_rate/mean_null if mean_null > 0 else np.nan,
                    "effect_percent_mean": 100*(observed_rate/mean_null-1) if mean_null > 0 else np.nan,
                    "rate_ratio_median": observed_rate/median_null if median_null > 0 else np.nan,
                    "effect_percent_median": 100*(observed_rate/median_null-1) if median_null > 0 else np.nan,
                    "p_upper_empirical": p_upper, "p_lower_empirical": p_lower,
                    "p_two_sided_empirical": p_two_tail,
                    "p_centered_on_mean": ((1 + np.sum(np.abs(null_rates-mean_null) >= abs(observed_rate-mean_null))) /
                                           (len(null_rates)+1)) if len(null_rates) else np.nan,
                    "p_centered_on_median": p_center_median,
                })
    out = pd.DataFrame(rows)
    out["q_fdr_bh_empirical"] = bh_adjust(out.p_two_sided_empirical)
    return out


def base_axis(panel, events, title):
    fig, ax = plt.subplots(figsize=(12, 5.9))
    ax.plot(panel.month_date, panel.ssn, color="black", lw=1.15, zorder=4)
    maximum = float(panel.ssn.max())
    for row in events.itertuples():
        marker, level = EVENT_STYLE[row.Familia]
        ax.axvline(row.date, color="#17365D", ls=":", lw=.65, alpha=.68, zorder=1)
        ax.scatter([row.date], [maximum * level], marker=marker, s=35, color="#17365D", zorder=6)
    ax.set_ylim(0, maximum * 1.31); ax.set_xlim(panel.month_date.min(), panel.month_date.max() + pd.offsets.MonthEnd(1))
    ax.set_title(title, fontsize=10, pad=12); ax.set_xlabel("Ano", fontsize=10)
    ax.set_ylabel("Número médio mensal de manchas solares NMS", fontsize=10)
    ax.xaxis.set_major_locator(mdates.YearLocator(2)); ax.xaxis.set_minor_locator(mdates.YearLocator(1)); ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y"))
    ax.grid(which="major", alpha=.22); ax.grid(which="minor", axis="x", alpha=.08)
    return fig, ax


def make_overlay_plots(events, flares, cmes, panel):
    fig, ax = base_axis(panel, events, "Eventos astronômicos JVT, flares e NMS")
    sizes = {"C": 8, "M": 25, "X": 65}; selected = flares[flares["class"].isin(sizes)].copy(); selected["y"] = interpolate_ssn(selected.date, panel)
    for label, size in sizes.items():
        rows = selected[selected["class"].eq(label)]; ax.scatter(rows.date, rows.y, s=size, color="#159447", alpha=.44 if label == "C" else .75, edgecolors="none", zorder=3)
    ax.legend(handles=event_handles() + [Line2D([], [], ls="none", marker="o", color="#159447", markersize=np.sqrt(size), label=f"Flare {label}") for label, size in sizes.items()], loc="upper left", ncol=3, fontsize=8, framealpha=.96)
    fig.tight_layout(); cfg.salvar_grafico(fig,cfg.pasta_saida("Eventos astronômicos, flares e EMCs")/"Sobreposição eventos e flares",mixed=True,tiff=TIFF); plt.close(fig)

    fig, ax = base_axis(panel, events, "Eventos astronômicos JVT, EMCs SCORE e NMS")
    sizes = {"C": 14, "O": 31, "R": 58, "ER": 95}; selected = cmes[cmes.score_class.isin(sizes)].copy(); selected["y"] = interpolate_ssn(selected.date, panel)
    for label, size in sizes.items():
        rows = selected[selected.score_class.eq(label)]; ax.scatter(rows.date, rows.y, s=size, color="#E87517", alpha=.68, edgecolors="none", zorder=3)
    ax.legend(handles=event_handles() + [Line2D([], [], ls="none", marker="o", color="#E87517", markersize=np.sqrt(size), label=f"EMC SCORE {label}") for label, size in sizes.items()], loc="upper left", ncol=3, fontsize=8, framealpha=.96)
    fig.tight_layout(); cfg.salvar_grafico(fig,cfg.pasta_saida("Eventos astronômicos, flares e EMCs")/"Sobreposição eventos e EMCs",mixed=True,tiff=TIFF); plt.close(fig)



def mapa_razoes(ax,results,field,pfield,title):
    labels={'flare_C':'Flare C','flare_M':'Flare M','flare_X':'Flare X','cme_C':'EMC C',
            'cme_O':'EMC O','cme_R':'EMC R','cme_ER':'EMC ER'}
    columns=[(family,window) for family in FAMILIES for window in WINDOWS]
    values=np.full((len(OUTCOMES),len(columns)),np.nan)
    raw=values.copy();pvals=values.copy()
    for j,(family,window) in enumerate(columns):
        for i,outcome in enumerate(OUTCOMES):
            row=results[(results.family==family)&(results.window_each_side_days==window)&(results.outcome==outcome)].iloc[0]
            ratio=row[field]
            raw[i,j]=ratio;pvals[i,j]=row[pfield]
            if np.isfinite(ratio):
                values[i,j]=np.log2(ratio) if ratio>0 else -2
    image=ax.imshow(values,cmap='RdBu_r',vmin=-2,vmax=2,aspect='auto')
    short={'Alinhamento':'Alinh.','Oposição':'Oposição','Quadratura':'Quadratura'}
    ax.set_xticks(range(len(columns)),[f'{short[family]}\n±{window} d' for family,window in columns],rotation=30,ha='right',fontsize=8)
    ax.set_yticks(range(len(OUTCOMES)),[labels[outcome] for outcome in OUTCOMES],fontsize=9)
    for i in range(len(OUTCOMES)):
        for j in range(len(columns)):
            ratio=raw[i,j]
            if np.isfinite(ratio):
                star='*' if pvals[i,j]<.05 else ''
                label=f'{ratio:.2f}{star}'.replace('.',',')
                color='white' if abs(values[i,j])>1.05 else 'black'
            else:
                label='n.d.';color='black'
            ax.text(j,i,label,ha='center',va='center',fontsize=8,color=color)
    ax.set_title(title,fontsize=10,pad=10)
    return image


def exportar(results,events,flares,cmes,panel,tiff=True):
    global TIFF
    TIFF=tiff
    cfg.configurar_graficos()
    folder=cfg.pasta_saida('Eventos astronômicos, flares e EMCs')
    note=('Catálogo VTJ fornecido, 1996-01-01 a 2026-10-30. Janelas inclusivas de ±15 e ±30 dias, '
          'união sem duplicar dias. Calendário de validade fornecido. 999 deslocamentos circulares por ciclo, '
          'semente 20261030 + índice da família. RR: taxa observada dividida pela média nula. '
          'p_centered_on_mean: contagem de desvios absolutos em relação à média nula; '
          'p_two_sided_empirical: mínimo entre 1 e duas vezes a menor cauda. '
          'Asteriscos dos gráficos de média: p_centered_on_mean < 0,05 nominal. '
          'q_fdr_bh_empirical é a correção BH dos p pelas duas caudas, fornecida separadamente.')
    cfg.salvar_tabela(results,folder,'Resultados eventos flares e EMCs',note,split_column='family')
    results[results.p_centered_on_mean<.05].to_csv(folder/'Nominais teste centrado na média.csv',index=False,encoding='utf-8-sig')
    results[results.p_two_sided_empirical<.05].to_csv(folder/'Nominais duas caudas empíricas.csv',index=False,encoding='utf-8-sig')
    make_overlay_plots(events,flares,cmes,panel)
    fig,ax=plt.subplots(figsize=(190/25.4,112/25.4))
    image=mapa_razoes(ax,results,'rate_ratio_mean','p_centered_on_mean','Razões de taxas com referência pela média')
    cb=fig.colorbar(image,ax=ax,pad=.02);cb.set_label('log₂ da razão de taxas',fontsize=9)
    fig.subplots_adjust(left=.12,right=.96,bottom=.23,top=.90)
    fig.text(.12,.015,'* p < 0,05 nominal, teste centrado na média; 999 deslocamentos.',fontsize=7)
    cfg.salvar_grafico(fig,folder/'Razões de taxas média',mixed=True,tiff=tiff);plt.close(fig)
    fig,axes=plt.subplots(1,2,figsize=(12,5.1))
    for ax,field,pfield,title in zip(axes,['rate_ratio_mean','rate_ratio_median'],
        ['p_centered_on_mean','p_centered_on_median'],['Referência: média','Referência: mediana']):
        image=mapa_razoes(ax,results,field,pfield,title)
    fig.subplots_adjust(left=.06,right=.91,bottom=.23,top=.89,wspace=.25)
    cax=fig.add_axes([.93,.23,.015,.66]);cb=fig.colorbar(image,cax=cax);cb.set_label('log₂ da razão de taxas',fontsize=9)
    fig.text(.06,.025,'* p < 0,05 nominal, desvios absolutos centrados na referência indicada.',fontsize=8)
    cfg.salvar_grafico(fig,folder/'Razões de taxas média e mediana',mixed=True,tiff=tiff);plt.close(fig)


def executar(tiff=True):
    data=cfg.EVENTOS
    required=['catalogo_eventos_JVT.csv','flares_noaa_1996_2026.csv',
              'cmes_cdaw_classificacao_SCORE.csv','painel_mensal_1996_2026.csv','calendario_validade.csv']
    missing=[name for name in required if not (data/name).is_file()]
    if missing:
        lines=[f'Entradas ausentes em {data}:',*[f' - {name}' for name in missing]]
        if 'catalogo_eventos_JVT.csv' in missing:
            lines.append('Gere as datas com: python "Códigos de análise\\gerar_catalogo_eventos.py"')
        if any(name!='catalogo_eventos_JVT.csv' for name in missing):
            lines.append('Copie as demais bases solares para Conjunto de Dados/Eventos, conforme o README.')
        raise SystemExit('\n'.join(lines))
    events=pd.read_csv(data/'catalogo_eventos_JVT.csv',parse_dates=['date','Data_inicio','Data_fim'])
    flares=pd.read_csv(data/'flares_noaa_1996_2026.csv',parse_dates=['date'])
    cmes=pd.read_csv(data/'cmes_cdaw_classificacao_SCORE.csv',parse_dates=['date','datetime'])
    panel=pd.read_csv(data/'painel_mensal_1996_2026.csv',parse_dates=['month_date'])
    validity=pd.read_csv(data/'calendario_validade.csv',parse_dates=['date'])
    index=pd.date_range(START,END,freq='D')
    results=calculate(sys.modules[__name__],events,daily_outcomes(flares,cmes,index),validity)
    exportar(results,events,flares,cmes,panel,tiff=tiff)
    print(f'{len(events)} episódios; {len(results)} combinações; 999 deslocamentos por família.',flush=True)
    print('Nominais centrados na média:',int((results.p_centered_on_mean<.05).sum()),flush=True)
    print('Nominais pelas duas caudas:',int((results.p_two_sided_empirical<.05).sum()),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--sem-tiff',action='store_true')
    args=parser.parse_args()
    executar(tiff=not args.sem_tiff)


if __name__=='__main__':
    main()
