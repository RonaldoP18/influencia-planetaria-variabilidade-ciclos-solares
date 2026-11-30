"""Calcula os espectros de potência e amplitude das séries de aceleração de maré.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Periodograma unilateral, tendência linear removida, janela Hann e scaling="spectrum"; amplitude RMS igual à raiz da potência; até 20 máximos locais por grandeza na tabela e cinco picos identificados nos gráficos, sem teste de significância dos picos.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
import argparse
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import periodogram, find_peaks
import configuracao as cfg

CFG={"SOM":(1/12,.15,140,"1750–2026", "faixas 5°–35°"),
     "SRA":(1,2.1,1500,"997 AEC–1899 EC", "paralelos ±15°"),
     "SRD":(10,21,4500,"6755 AEC–1885 EC", "paralelos ±15°")}
VARS={"SOM":["am_rms_5a35","ar_rms_5a35","al_rms_5a35","at_rms_5a35","al_equador_assinada_5a35"],
      "SRA":["am_rms","ar_signed","al_toward_eq","al_rms"],
      "SRD":["am_rms","ar_signed","al_toward_eq","al_rms"]}
LABEL={"am_rms_5a35":r"$\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}(t)$", "ar_rms_5a35":r"$\|a_{r,\mathrm{maré}}\|_{\mathrm{RMS}}(t)$",
       "al_rms_5a35":r"$\|a_\lambda\|_{\mathrm{RMS}}(t)$", "at_rms_5a35":r"$\|a_t\|_{\mathrm{RMS}}(t)$",
       "al_equador_assinada_5a35":r"$a_\lambda(t)$",
       "am_rms":r"$\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}(t)$", "ar_signed":r"$a_{r,\mathrm{maré}}(t)$",
       "al_toward_eq":r"$a_\lambda(t)$", "al_rms":r"$\|a_\lambda\|_{\mathrm{RMS}}(t)$"}
COLORS=["#1f5fa8","#c62828","#6a1b9a","#00897b","#5d4037"]
REFS=[(.24085,"M"),(.6152,"V"),(1.00002,"T"),(1.88085,"Ma"),(11.862,"J"),(29.457,"S"),(19.859,"S$_{JS}$")]


def spectrum(x,dt):
    f,p=periodogram(np.asarray(x,float),fs=1/dt,window="hann",detrend="linear",scaling="spectrum")
    return 1/f[1:],p[1:],np.sqrt(p[1:])


def peaks(period,power,lo,hi,n=5):
    good=np.flatnonzero((period>=lo)&(period<=hi))
    loc,_=find_peaks(power[good])
    cand=good[loc][np.argsort(power[good[loc]])[::-1]]
    keep=[]
    for i in cand:
        if all(abs(np.log(period[i]/period[j]))>.03 for j in keep): keep.append(int(i))
        if len(keep)==n: break
    return keep



def registros():
    result={}
    for tag,(dt,lo,hi,_,_) in CFG.items():
        frame=pd.read_csv(cfg.caminho_serie(tag))
        for index,var in enumerate(VARS[tag]):
            period,power,amplitude=spectrum(frame[var],dt)
            mask=(period>=lo)&(period<=hi)
            result[tag,var]=dict(period=period,power=power,amplitude=amplitude,
                norm=power/power[mask].max(),mask=mask,peaks=peaks(period,power,lo,hi,n=20),
                color=COLORS[index],cadence=dt,samples=len(frame))
    return result


def desenhar(records,tag,kind,path,tiff=True):
    cfg.configurar_graficos()
    fig,ax=plt.subplots(figsize=(190/25.4,98/25.4))
    fig.subplots_adjust(left=.085,right=.985,bottom=.28,top=.93)
    markers={}; points=[]
    for var in VARS[tag]:
        r=records[tag,var]
        y=r['norm'] if kind=='potencia' else np.sqrt(r['norm'])
        ax.plot(r['period'][r['mask']],y[r['mask']],color=r['color'],lw=1.05,label=LABEL[var])
        for rank,k in enumerate(r['peaks'][:5]):
            markers[var,k]=dict(x=float(r['period'][k]),y=float(y[k]),color=r['color'])
            if rank<5:
                p=float(r['period'][k])
                points.append(dict(x=p,y=float(y[k]),color=r['color'],text=f'{p:.2f}' if p>=1 else f'{p:.3f}'))
    marked={p['x'] for p in markers.values()}
    for var in VARS[tag]:
        r=records[tag,var]
        y=r['norm'] if kind=='potencia' else np.sqrt(r['norm'])
        for k in r['peaks']:
            if any(np.isclose(r['period'][k],p,rtol=1e-10,atol=1e-12) for p in marked):
                markers[var,k]=dict(x=float(r['period'][k]),y=float(y[k]),color=r['color'])
    _,lo,hi,span,_=CFG[tag]
    ax.set(xscale='log',xlim=(lo,hi),ylim=(0,1.24),xlabel='Período (anos)',
           ylabel='Potência normalizada' if kind=='potencia' else 'Amplitude espectral RMS normalizada')
    ax.text(0,1.035,f'Intervalo {tag} ({span})',transform=ax.transAxes,ha='left',va='bottom',fontsize=9)
    ax.grid(which='major',color='#d9dee3',lw=.55,alpha=.8)
    ax.legend(ncol=2,loc='upper center',bbox_to_anchor=(.5,-.16),frameon=False,fontsize=7.5,handlelength=2,columnspacing=1.2)
    cfg.draw_peak_markers(ax,list(markers.values()))
    cfg.peak_labels_register_peaks(ax,points)
    cfg.peak_labels_place_peak_labels(fig)
    cfg.salvar_grafico(fig,path,tiff=tiff)
    plt.close(fig)


def executar(tiff=True):
    folder=cfg.pasta_saida('Análise de Fourier da maré')
    records=registros();rows=[]
    for (tag,var),r in records.items():
        for rank,k in enumerate(r['peaks'],1):
            rows.append(dict(intervalo=tag,grandeza=var,ordem=rank,periodo_anos=float(r['period'][k]),
                frequencia_ano_inverso=float(1/r['period'][k]),potencia_espectral_bruta=float(r['power'][k]),
                amplitude_espectral_RMS_bruta=float(r['amplitude'][k]),potencia_normalizada=float(r['norm'][k]),
                amplitude_normalizada=float(np.sqrt(r['norm'][k])),fracao_potencia_total_pct=float(100*r['power'][k]/r['power'].sum()),
                unidade_entrada='m s⁻²',numero_amostras=r['samples'],cadencia_anos=r['cadence']))
    note=('Tendência linear removida; janela Hann; scaling="spectrum". Amplitude RMS: raiz quadrada da potência. '
          'Normalização pelo pico no intervalo representado. Até 20 máximos locais separados por aproximadamente 3% no período. '
          'Sem teste de significância dos picos. SOM integrada por área; SRA e SRD: média entre paralelos de ±15°.')
    cfg.salvar_tabela(pd.DataFrame(rows),folder,'20 principais periodicidades da maré',note,split_column='intervalo')
    for tag in CFG:
        for kind in ('potencia','amplitude'):
            desenhar(records,tag,kind,folder/f'{tag} {kind}',tiff=tiff)
        print(f'{tag}: espectros e tabela exportados.',flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--sem-tiff',action='store_true')
    args=parser.parse_args()
    executar(tiff=not args.sem_tiff)


if __name__=='__main__':
    main()
