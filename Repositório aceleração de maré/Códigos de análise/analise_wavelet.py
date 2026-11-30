"""Calcula a coerência wavelet entre as séries de maré e a atividade solar.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Morlet complexa, omega0=6 e 1/12 de oitava; 999 substitutas solares por fases de Fourier, maré fixa e semente 20261110; exclusão do COI; fase e defasagem na banda válida e nas áreas significativas.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
import argparse
import time
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.ticker import NullFormatter
from scipy import fft
from scipy.ndimage import uniform_filter1d
from scipy.signal import detrend
import configuracao as conf

MAPDATA=conf.NUMERICOS
METRICAS=MAPDATA/'metricas_wavelet.csv'
CFG={"SOM":dict(dt=1/12,pmin=.5,pmax=100,bands={"2–4":(2,4),"9–13":(9,13),"18–24":(18,24),"70–100":(70,100)}),
     "SRA":dict(dt=1.,pmin=2.5,pmax=1200,bands={"9–13":(9,13),"18–24":(18,24),"70–100":(70,100),"170–230":(170,230),"800–1200":(800,1200)}),
     "SRD":dict(dt=10.,pmin=25,pmax=3000,bands={"70–100":(70,100),"170–230":(170,230),"800–1200":(800,1200),"1800–2600":(1800,2600)})}
VARS={"SOM":["am_rms_5a35","ar_rms_5a35","al_rms_5a35","at_rms_5a35","al_equador_assinada_5a35"],
      "SRA":["am_rms","ar_signed","al_toward_eq","al_rms"],
      "SRD":["am_rms","ar_signed","al_toward_eq","al_rms"]}
LABEL={"am_rms_5a35":r"$\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}(t)$", "ar_rms_5a35":r"$\|a_{r,\mathrm{maré}}\|_{\mathrm{RMS}}(t)$",
       "al_rms_5a35":r"$\|a_\lambda\|_{\mathrm{RMS}}(t)$", "at_rms_5a35":r"$\|a_t\|_{\mathrm{RMS}}(t)$",
       "al_equador_assinada_5a35":r"$a_\lambda(t)$",
       "am_rms":r"$\|\vec{a}_{\mathrm{maré}}\|_{\mathrm{RMS}}(t)$", "ar_signed":r"$a_{r,\mathrm{maré}}(t)$",
       "al_toward_eq":r"$a_\lambda(t)$", "al_rms":r"$\|a_\lambda\|_{\mathrm{RMS}}(t)$"}
SOLAR={"SOM":r"$NMS(t)$","SRA":r"$NMS(t)$","SRD":r"$NGM(t)$"}
SPAN={"SOM":"1750–2026","SRA":"997 AEC–1899 EC","SRD":"6755 AEC–1885 EC"}
CYCLES=[(11,"Schwabe (~11 a)"),(22,"Hale (~22 a)"),(88,"Gleissberg (~88 a)"),
        (210,"Suess/de Vries (~210 a)"),(1000,"Eddy (~1000 a)"),(2200,"Hallstatt (~2200 a)")]
SEED=20261110


def standardized(x):
    y=detrend(np.asarray(x,float),type="linear")
    sd=np.std(y)
    if sd<=0 or not np.isfinite(y).all(): raise ValueError("Série inválida")
    return (y/sd).astype(np.float32)


class Wavelet:
    def __init__(self,n,dt,pmin,pmax,dj=1/12):
        self.n=n;self.nfft=fft.next_fast_len(2*n)
        self.ff=4*np.pi/(6+np.sqrt(38))
        self.period=pmin*2**(np.arange(int(np.floor(np.log2(pmax/pmin)/dj))+1)*dj)
        self.scale=(self.period/self.ff).astype(np.float32)
        omega=(2*np.pi*fft.fftfreq(self.nfft,dt)).astype(np.float32)
        self.psi=(np.sqrt(2*np.pi*self.scale[:,None]/dt)*np.pi**(-.25)
                  *np.exp(-.5*(self.scale[:,None]*omega[None,:]-6)**2)*(omega[None,:]>0)).astype(np.float32)
        self.gauss=np.exp(-.5*(self.scale[:,None]*omega[None,:])**2).astype(np.float32)
        self.width=max(1,int(round(.6/dj)))
        edge=np.minimum(np.arange(n)*dt,(n-1-np.arange(n))*dt)
        self.coi=edge/np.sqrt(2)*self.ff
        self.valid=edge[None,:]>=np.sqrt(2)*self.scale[:,None]

    def cwt(self,x):
        f=fft.fft(x,n=self.nfft,axis=-1,workers=1)
        return fft.ifft(f[...,None,:]*self.psi,axis=-1,workers=1)

    def smooth(self,x):
        q=fft.fft(x/self.scale[:,None],axis=-1,workers=1)*self.gauss
        y=fft.ifft(q,axis=-1,workers=1)
        return (uniform_filter1d(y.real,self.width,axis=-2,mode="nearest")
                +1j*uniform_filter1d(y.imag,self.width,axis=-2,mode="nearest"))

    def power(self,w): return np.maximum(self.smooth(np.abs(w)**2).real,1e-20)

    def coherence(self,wx,sx,wy,sy,phase=False):
        cross=self.smooth(wx*np.conj(wy))[...,:self.n]
        coh=np.clip(np.abs(cross)**2/(sx[...,:self.n]*sy[...,:self.n]),0,1)
        return (coh,np.angle(cross)) if phase else coh


def surrogate(solar,tag,draw):
    f=np.fft.rfft(np.asarray(solar,float))
    rng=np.random.default_rng(np.random.SeedSequence([SEED,list(CFG).index(tag),draw]))
    phases=rng.uniform(0,2*np.pi,len(f))
    z=np.abs(f)*np.exp(1j*phases)
    z[0]=f[0].real
    if len(solar)%2==0: z[-1]=abs(f[-1])*(1 if rng.integers(2) else -1)
    return np.fft.irfft(z,n=len(solar)).astype(np.float32)


def analyze(tag,draws=999):
    MAPDATA.mkdir(parents=True,exist_ok=True)
    cfg=CFG[tag]; frame=pd.read_csv(conf.caminho_serie(tag))
    t=frame.time.to_numpy(float); dt=np.diff(t)
    if not np.allclose(dt,cfg["dt"],atol=1e-8,rtol=0): raise ValueError(f"Cadência irregular em {tag}: {np.min(dt)}..{np.max(dt)}")
    solar=standardized(frame.solar)
    tidal=np.stack([standardized(frame[v]) for v in VARS[tag]])
    w=Wavelet(len(t),cfg["dt"],cfg["pmin"],cfg["pmax"])
    wx=w.cwt(tidal); sx=w.power(wx); wy=w.cwt(solar); sy=w.power(wy)
    obs,phase=w.coherence(wx,sx,wy,sy,True)
    masks={"geral":w.valid}
    masks.update({k:((w.period>=lo)&(w.period<=hi))[:,None]&w.valid for k,(lo,hi) in cfg["bands"].items()})
    obsmean=np.array([[r[m].mean() if m.any() else np.nan for m in masks.values()] for r in obs])
    counts=np.zeros_like(obs,dtype=np.uint16)
    nullmeans=np.zeros((draws,len(VARS[tag]),len(masks)),dtype=np.float32)
    checkpoint=MAPDATA/f"checkpoint_{tag}_{draws}.npz"
    done=0
    if checkpoint.exists():
        with np.load(checkpoint) as z:
            counts=z["counts"];nullmeans=z["nullmeans"];done=int(z["done"])
        print(f"{tag}: retomado em {done}/{draws}",flush=True)
    tic=time.time()
    for d in range(done,draws):
        surr=surrogate(solar,tag,d)
        wy_s=w.cwt(surr);sy_s=w.power(wy_s)
        coh=w.coherence(wx,sx,wy_s,sy_s)
        counts+=(coh>=obs).astype(np.uint16)
        for j,m in enumerate(masks.values()):
            if m.any(): nullmeans[d,:,j]=coh[:,m].mean(axis=1)
        if (d+1)%50==0 or d+1==draws:
            np.savez(checkpoint,counts=counts,nullmeans=nullmeans,done=d+1)
            print(f"{tag}: {d+1}/{draws} substitutos, {time.time()-tic:.1f}s",flush=True)
    p=(1+counts.astype(np.float32))/(draws+1)
    rows=[]
    for i,var in enumerate(VARS[tag]):
        for j,(name,m) in enumerate(masks.items()):
            n=int(m.sum()); significant=(p[i]<=.05)&m
            pband=(1+np.count_nonzero(nullmeans[:,i,j]>=obsmean[i,j]))/(draws+1) if n else np.nan
            rows.append(dict(intervalo=tag,grandeza=var,banda=name,coerencia_media=float(obsmean[i,j]),
                p_medio_local=float(p[i][m].mean()) if n else np.nan,p_media_banda=pband,
                area_significativa_pct=100*int(significant.sum())/n if n else np.nan,
                celulas_significativas=int(significant.sum()),celulas_validas=n,n_substitutos=draws))
        np.savez_compressed(MAPDATA/f"{tag}_{var}.npz",time=t,period=w.period,coherence=obs[i],
                            phase=phase[i],p_local=p[i],valid=w.valid,coi=w.coi,n_substitutas=draws,semente=SEED,mare_fixa=True)
    checkpoint.unlink(missing_ok=True)
    return rows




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



def resumo_bandas():
    metrics=pd.read_csv(METRICAS)
    rows=[]
    for record in metrics[metrics.banda!='geral'].to_dict('records'):
        tag,var,band=record['intervalo'],record['grandeza'],record['banda']
        if int(record['n_substitutos'])!=999:
            raise ValueError('Os resultados do repositório requerem 999 séries substitutas.')
        with np.load(MAPDATA/f'{tag}_{var}.npz') as archive:
            coh,phase,period,valid,p=(archive[k] for k in ['coherence','phase','period','valid','p_local'])
        lo,hi=CFG[tag]['bands'][band]
        mask=valid&((period>=lo)&(period<=hi))[:,None]
        sig=mask&(p<=.05)
        np.testing.assert_allclose(coh[mask].mean(),record['coerencia_media'],atol=2e-7)
        np.testing.assert_allclose(100*sig.sum()/mask.sum(),record['area_significativa_pct'],atol=1e-10)
        row=dict(intervalo=tag,grandeza=var,banda=band,periodo_minimo_anos=lo,periodo_maximo_anos=hi,
            coerencia_media_banda=record['coerencia_media'],p_media_banda=record['p_media_banda'],
            media_p_local_banda=record['p_medio_local'],area_significativa_pct=record['area_significativa_pct'],
            celulas_validas=int(mask.sum()),celulas_significativas=int(sig.sum()),numero_substitutas=999,
            coerencia_media_area_significativa=float(coh[sig].mean()) if sig.any() else np.nan)
        for suffix,selection in [('banda',mask),('area_significativa',sig)]:
            values=summarize_phase(phase,period,selection,np.sqrt(lo*hi))
            row[f'fase_media_circular_{suffix}_graus']=values['phase_mean_deg']
            row[f'resultante_circular_{suffix}']=values['phase_resultant']
            row[f'defasagem_media_{suffix}_anos']=values['lag_mean_yr']
            row[f'defasagem_equivalente_{suffix}_anos']=values['lag_equivalent_yr']
        rows.append(row)
    return pd.DataFrame(rows)


def plot_map(tag,var,tiff=True):
    conf.configurar_graficos()
    plt.rcParams.update({'font.size':8,'axes.labelsize':8.5,'xtick.labelsize':8,'ytick.labelsize':8})
    with np.load(MAPDATA/f'{tag}_{var}.npz') as z:
        t,per,coh,p,valid,coi,phase=(z[k] for k in ['time','period','coherence','p_local','valid','coi','phase'])
    fig=plt.figure(figsize=(190/25.4,98/25.4))
    ax=fig.add_axes([.075,.105,.81,.82]);cax=fig.add_axes([.907,.105,.021,.82])
    field=ax.contourf(t,per,coh,levels=np.linspace(0,1,26),cmap='turbo',vmin=0,vmax=1,zorder=-10)
    ax.set_rasterization_zorder(-5)
    pm=np.ma.masked_where(~valid,p)
    if pm.count() and pm.min()<.05 and pm.max()>=.05:
        ax.contour(t,per,pm,levels=[.05],colors='black',linewidths=.4,zorder=8)
    line=np.clip(coi,per[0],per[-1])
    ax.fill_between(t,line,per[-1],color='white',alpha=.32,lw=0,zorder=5)
    ax.plot(t,line,color='white',ls=(0,(1.1,2.1)),lw=.8,
            path_effects=[pe.Stroke(linewidth=1.7,foreground='black'),pe.Normal()],zorder=7)
    for y,label in CYCLES:
        if per[0]<=y<=per[-1]:
            ax.axhline(y,color='#292929',lw=.6,ls=(0,(1,2.2)),alpha=.6,zorder=6)
            ax.text(.012,y,label,transform=ax.get_yaxis_transform(),color='black',fontsize=7,va='bottom',
                    bbox=dict(facecolor='white',edgecolor='none',alpha=.76,pad=.6),zorder=9)
    sr=np.unique(np.linspace(0,len(per)-1,min(24,len(per)),dtype=int))
    tt=np.unique(np.linspace(0,len(t)-1,min(48,len(t)),dtype=int))
    ii,jj=np.meshgrid(sr,tt,indexing='ij');good=(coh[ii,jj]>.5)&valid[ii,jj]
    if good.any():
        a,b=ii[good],jj[good]
        ax.quiver(t[b],per[a],np.cos(phase[a,b]),np.sin(phase[a,b]),angles='uv',scale=40,
                  width=.0021,headwidth=3.5,headlength=4.5,headaxislength=4,color='#111111',alpha=.86,zorder=8)
    ax.set_yscale('log',base=2);ax.set_ylim(per[-1],per[0]);ax.set_xlim(t[0],t[-1])
    ticks=[x for x in [.5,1,2,4,8,16,32,64,128,256,512,1024,2048] if per[0]<=x<=per[-1]]
    ax.set_yticks(ticks,labels=[f'{x:g}' for x in ticks]);ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel('Ano' if tag=='SOM' else 'Ano astronômico');ax.set_ylabel('Período (anos)')
    ax.text(0,1.025,f'{LABEL[var]} × {SOLAR[tag]} — {tag} ({SPAN[tag]})',transform=ax.transAxes,ha='left',va='bottom',fontsize=9)
    cb=fig.colorbar(field,cax=cax,ticks=[0,.25,.5,.75,1]);cb.set_label('Coerência wavelet $R^2$',fontsize=8.5)
    cb.ax.tick_params(labelsize=8,length=3,pad=2)
    legenda_no_coi(ax,t,coi,fontsize=7.5)
    conf.salvar_grafico(fig,conf.pasta_saida('Análise de coerência wavelet')/f'{tag} {var}',mixed=True,tiff=tiff)
    plt.close(fig)


def exportar(tiff=True):
    folder=conf.pasta_saida('Análise de coerência wavelet')
    note=('Morlet complexa, omega0=6 e passo de 1/12 de oitava. Tendência linear removida e padronização. '
          'Maré fixa, 999 substitutas solares por fases de Fourier e semente 20261110. Exclusão do COI. '
          'p da média da banda e média dos p locais têm significados distintos; sem correção por comparações múltiplas. '
          'Fase: W_maré vezes conjugado(W_solar); positiva indica antecedência da maré, módulo um período. '
          'Fase circular e defasagem calculadas na banda válida e nas áreas significativas; não determinam atraso causal único.')
    conf.salvar_tabela(resumo_bandas(),folder,'Resumo wavelet por banda',note,split_column='intervalo')
    for tag in CFG:
        for var in VARS[tag]:
            plot_map(tag,var,tiff=tiff)
        print(f'{tag}: mapas individuais exportados.',flush=True)


def executar(somente_saidas=False,tiff=True):
    conf.criar_pastas()
    if not somente_saidas:
        rows=[]
        for tag in CFG:
            rows.extend(analyze(tag,999))
            pd.DataFrame(rows).to_csv(METRICAS,index=False)
    exportar(tiff=tiff)


def main():
    parser=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--sem-tiff',action='store_true')
    parser.add_argument('--somente-saidas',action='store_true')
    args=parser.parse_args()
    executar(somente_saidas=args.somente_saidas,tiff=not args.sem_tiff)


if __name__=='__main__':
    main()
