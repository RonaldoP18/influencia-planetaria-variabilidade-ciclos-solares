"""Calcula e alinha as séries de aceleração de maré às cadências solares.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: DE440/DE441, oito planetas, aceleração diferencial exata; SOM por área em 5°–35° com 16 nós por hemisfério e 360 longitudes; reconstruções em ±15° com 12 longitudes; Butterworth de ordem 6, fase zero e cortes de 2 e 20 anos.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from jplephem.spk import SPK
from scipy.signal import butter, sosfiltfilt
import openpyxl
import configuracao as cfg

ROOT = cfg.RAIZ
DATA = cfg.DADOS
SOM_AREA = cfg.INTEGRACAO_SOM
R = 0.70 * 6.957e8
GM = np.array([2.2031868551e13, 3.24858592000e14, 4.03503235502e14,
               4.2828375816e13, 1.26712764100e17, 3.7940584841e16,
               5.794556400e15, 6.836527100e15])
START, STOP = -7000, 2600
KEYS = ("am_rms", "ar_signed", "al_toward_eq", "al_rms")


def jdn(y, m, d):
    y = np.asarray(y, np.int64) + 8000
    m = np.asarray(m, np.int64)
    d = np.asarray(d, np.int64)
    a = (14 - m) // 12
    yy = y + 4800 - a
    mm = m + 12 * a - 3
    return d + (153 * mm + 2) // 5 + 365 * yy + yy // 4 - yy // 100 + yy // 400 - 32045 - 2921940


def frame_matrix():
    ra, dec = np.radians([286.13, 63.87])
    z = np.array([np.cos(dec)*np.cos(ra), np.cos(dec)*np.sin(ra), np.sin(dec)])
    x = np.cross([0., 0., 1.], z)
    x /= np.linalg.norm(x)
    return np.vstack([x, np.cross(z, x), z])


def ring_basis(lat):
    lam = np.radians(lat)
    phi = np.radians(np.arange(12) * 30.)
    c, s, cp, sp = np.cos(lam), np.sin(lam), np.cos(phi), np.sin(phi)
    er = np.stack([c*cp, c*sp, np.full(12, s)], axis=1)
    el = np.stack([-s*cp, -s*sp, np.full(12, c)], axis=1)
    return er, el


def ephemeris_positions(kernel, jd, transform):
    sun = kernel[0, 10].compute(jd)
    return np.array([((kernel[0, i+1].compute(jd)-sun).T*1000.) @ transform.T for i in range(8)])


def evaluate_chunk(positions):
    nd = positions.shape[1]
    values = {k: np.zeros(nd) for k in KEYS}
    for lat in (15., -15.):
        er, el = ring_basis(lat)
        loc = R * er
        a = np.zeros((nd, 12, 3))
        for planet in range(8):
            p = positions[planet]
            d = p[:, None, :] - loc[None, :, :]
            a += GM[planet] * (d/np.linalg.norm(d, axis=2)[..., None]**3
                                - (p/np.linalg.norm(p, axis=1)[:, None]**3)[:, None, :])
        radial = np.einsum("dki,ki->dk", a, er)
        latitudinal = np.einsum("dki,ki->dk", a, el)
        values["am_rms"] += np.sqrt(np.mean(np.sum(a*a, axis=2), axis=1))/2
        values["ar_signed"] += np.mean(radial, axis=1)/2
        values["al_toward_eq"] += (-1 if lat > 0 else 1)*np.mean(latitudinal, axis=1)/2
        values["al_rms"] += np.sqrt(np.mean(latitudinal**2, axis=1))/2
    return values


def area_basis():
    nodes, weights = np.polynomial.legendre.leggauss(16)
    u5,u35=np.sin(np.radians([5.,35.]))
    un=.5*(u35-u5)*nodes+.5*(u35+u5)
    lat=np.arcsin(np.r_[-un[::-1],un])
    area=np.r_[weights[::-1],weights]
    area/=area.sum()
    lon=np.radians(np.arange(360))
    lam,phi=lat[:,None],lon[None,:]
    cl,sl,cp,sp=np.cos(lam),np.sin(lam),np.cos(phi),np.sin(phi)
    er=(cl*cp,cl*sp,sl*np.ones_like(cp))
    el=(-sl*cp,-sl*sp,cl*np.ones_like(cp))
    ef=(-sp*np.ones_like(cl),cp*np.ones_like(cl),np.zeros_like(cl*cp))
    return lat,area,er,el,ef


def evaluate_area(positions, basis):
    lat,weights,er,el,ef=basis
    n=positions.shape[1]
    shape=(n,32,360)
    ar=np.zeros(shape);al=np.zeros(shape);af=np.zeros(shape)
    for planet in range(8):
        x,y,z=(positions[planet,:,axis][:,None,None] for axis in range(3))
        r2=x*x+y*y+z*z
        prod=x*er[0]+y*er[1]+z*er[2]
        d3i=(r2-2*R*prod+R*R)**-1.5
        fac=GM[planet]*(d3i-r2**-1.5)
        ar+=fac*prod-GM[planet]*R*d3i
        al+=fac*(x*el[0]+y*el[1]+z*el[2])
        af+=fac*(x*ef[0]+y*ef[1])
    def avg(x): return np.sum(x.mean(axis=2)*weights[None,:],axis=1)
    rr=avg(ar*ar);ll=avg(al*al);ff=avg(af*af)
    return {"am_rms_5a35":np.sqrt(rr+ll+ff),"ar_rms_5a35":np.sqrt(rr),
            "al_rms_5a35":np.sqrt(ll),"at_rms_5a35":np.sqrt(ll+ff),
            "al_equador_assinada_5a35":avg(-np.sign(lat)[None,:,None]*al)}


def generate_area_cache(path):
    months=np.array([(y,m) for y in range(1749,2027) for m in range(1,13)])
    borders=jdn(np.r_[months[:,0],2027],np.r_[months[:,1],1],1)
    days=np.diff(borders)
    keys=("am_rms_5a35","ar_rms_5a35","al_rms_5a35","at_rms_5a35","al_equador_assinada_5a35")
    sums={k:np.zeros(len(months)) for k in keys}
    basis=area_basis();matrix=frame_matrix()
    kernel=SPK.open(str(cfg.EFEMERIDES/"de440.bsp"))
    try:
        for left in range(int(borders[0]),int(borders[-1]),64):
            jd=np.arange(left,min(left+64,int(borders[-1])),dtype=float)
            result=evaluate_area(ephemeris_positions(kernel,jd,matrix),basis)
            im=np.searchsorted(borders,jd,side="right")-1
            for k in keys: sums[k]+=np.bincount(im,weights=result[k],minlength=len(months))
            if (left-int(borders[0]))//64%300==0: print(f"SOM área: {left-int(borders[0])} dias",flush=True)
    finally: kernel.close()
    path.parent.mkdir(parents=True,exist_ok=True)
    np.savez_compressed(path,ano=months[:,0]+(months[:,1]-.5)/12,
                        **{k:sums[k]/days for k in keys},raio_solar=.70,
                        latitude_min=5.,latitude_max=35.,n_lat_gauss=16,n_longitudes=360,
                        ponderacao_area="Gauss-Legendre em sin(latitude); longitude uniforme",
                        ordem_operacoes="RMS espacial diario antes da media mensal",efemeride="de440.bsp")


def calculate_century(start, stop, out):
    months = np.array([(y, m) for y in range(start, stop) for m in range(1, 13)])
    borders = jdn(np.r_[months[:,0], stop], np.r_[months[:,1], 1], 1)
    ndays = np.diff(borders)
    sums = np.zeros((len(months), len(KEYS)))
    k1 = SPK.open(str(cfg.EFEMERIDES/"de441_part-1.bsp"))
    k2 = SPK.open(str(cfg.EFEMERIDES/"de441_part-2.bsp"))
    trans = frame_matrix()
    try:
        for left in range(int(borders[0]), int(borders[-1]), 256):
            jd = np.arange(left, min(left+256, int(borders[-1])), dtype=float)
            p = np.empty((8, len(jd), 3))
            for kernel, mask in ((k1, jd < 2440415.), (k2, jd >= 2440415.)):
                if mask.any(): p[:, mask] = ephemeris_positions(kernel, jd[mask], trans)
            result = evaluate_chunk(p)
            im = np.searchsorted(borders, jd, side="right") - 1
            for col, key in enumerate(KEYS):
                sums[:, col] += np.bincount(im, weights=result[key], minlength=len(months))
    finally:
        k1.close(); k2.close()
    np.savez_compressed(out, year=months[:,0], month=months[:,1], days=ndays,
                        **{k:sums[:,j]/ndays for j,k in enumerate(KEYS)})


def long_monthly(force=False):
    final=cfg.CACHE/"mensal_longa_paralelos_15.csv"
    if final.exists() and not force:
        print(f"Série mensal longa existente: {final}",flush=True)
        return pd.read_csv(final)
    cache = cfg.CACHE/"seculos"
    cache.mkdir(parents=True, exist_ok=True)
    files=[]
    for y in range(START, STOP, 100):
        path=cache/f"paralelos_15_{y}_{y+99}.npz"
        if force or not path.exists(): calculate_century(y,y+100,path)
        files.append(path)
        print(f"Séries ±15°: até {y+99} ({len(files)}/{(STOP-START)//100})",flush=True)
    parts=[np.load(f) for f in files]
    d={k:np.concatenate([z[k] for z in parts]) for k in ("year","month","days",*KEYS)}
    for z in parts: z.close()
    return pd.DataFrame(d)


def lp(x, dt, years):
    sos=butter(6, 1/years, fs=1/dt, btype="lowpass", output="sos")
    return sosfiltfilt(sos, np.asarray(x,float), axis=0, padtype=None, padlen=0)


def solar_records():
    book=openpyxl.load_workbook(DATA/"SOM e Ciclos.xlsx", read_only=True,data_only=True)
    a=np.array([(r[0],r[1]) for r in book["Dados"].iter_rows(min_row=2,values_only=True)
                if isinstance(r[0],(int,float)) and isinstance(r[1],(int,float))],float)
    book.close()
    som=pd.DataFrame({"time":a[:,0],"solar":a[:,1]})
    som=som[(som.time>=1750)&(som.time<2027)].copy()
    book=openpyxl.load_workbook(DATA/"SRA.xlsx", read_only=True,data_only=True)
    a=np.array([(r[1],r[2]) for r in book.worksheets[0].iter_rows(min_row=2,values_only=True)
                if len(r)>2 and isinstance(r[1],(int,float)) and isinstance(r[2],(int,float))],float)
    book.close()
    sra=pd.DataFrame({"year":a[:,0].astype(int),"solar":a[:,1]})
    book=openpyxl.load_workbook(DATA/"SRD.xlsx", read_only=True,data_only=True)
    a=np.array([(r[0],r[2]) for r in book.worksheets[0].iter_rows(min_row=2,values_only=True)
                if len(r)>2 and isinstance(r[0],(int,float)) and isinstance(r[2],(int,float))],float)
    book.close()
    srd=pd.DataFrame({"time":a[:,0],"solar":a[:,1]}).drop_duplicates("time")
    return som,sra,srd


def build_final(raw):
    out=cfg.SERIES; out.mkdir(parents=True,exist_ok=True)
    if len(raw)!=(STOP-START)*12 or not np.array_equal(raw.month.to_numpy(),np.tile(np.arange(1,13),STOP-START)):
        raise ValueError("A série longa apresenta meses ausentes ou duplicados")
    raw.to_csv(cfg.CACHE/"mensal_longa_paralelos_15.csv",index=False,float_format="%.15g")
    sol_som,sol_sra,sol_srd=solar_records()
    z=np.load(SOM_AREA)
    months=np.rint(z["ano"]*12-.5).astype(int)
    solar_months=np.rint(sol_som.time.to_numpy()*12-.5).astype(int)
    idx={int(m):i for i,m in enumerate(months)}
    if not all(int(m) in idx for m in solar_months): raise ValueError("SOM sem correspondência mensal")
    ii=[idx[int(m)] for m in solar_months]
    som=sol_som.copy()
    som["time"]=(solar_months+0.5)/12
    for k in ("am_rms_5a35","ar_rms_5a35","al_rms_5a35","at_rms_5a35","al_equador_assinada_5a35"):
        som[k]=z[k][ii]
    som.to_csv(cfg.caminho_serie("SOM"),index=False,float_format="%.15g")
    raw2=raw.copy()
    raw2[list(KEYS)]=lp(raw2[list(KEYS)].to_numpy(),1/12,2)
    ann=(raw2.assign(**{k:raw2[k]*raw2.days for k in KEYS})
         .groupby("year",as_index=False)[["days",*KEYS]].sum())
    ann[list(KEYS)]=ann[list(KEYS)].div(ann.days,axis=0)
    sra=sol_sra.merge(ann,on="year",validate="one_to_one")
    sra.insert(0,"time",sra.year+.5)
    sra.to_csv(cfg.caminho_serie("SRA"),index=False,float_format="%.15g")
    annual2=ann.copy()
    annual2[list(KEYS)]=lp(ann[list(KEYS)].to_numpy(),1,20)
    rows=[]
    for row in sol_srd.itertuples(index=False):
        c=float(row.time)
        sub=annual2[(annual2.year>=c-5)&(annual2.year<c+5)]
        if len(sub)!=10: raise ValueError(f"Década incompleta em {c}")
        rec={"time":c,"solar":row.solar}
        for k in KEYS: rec[k]=np.average(sub[k],weights=sub.days)
        rows.append(rec)
    pd.DataFrame(rows).to_csv(cfg.caminho_serie("SRD"),index=False,float_format="%.15g")
    return {"SOM":som,"SRA":sra,"SRD":pd.DataFrame(rows)}


def exportar_planilhas():
    for tag in ('SOM','SRA','SRD'):
        frame=pd.read_csv(cfg.caminho_serie(tag))
        with pd.ExcelWriter(cfg.caminho_serie(tag).with_suffix('.xlsx'),engine='openpyxl') as writer:
            frame.to_excel(writer,sheet_name='Dados',index=False)
            definitions=pd.DataFrame([{'coluna':column,'unidade':'ano astronômico' if column in ('time','year') else 'NMS ou NGM' if column=='solar' else 'm s⁻²'} for column in frame])
            definitions.to_excel(writer,sheet_name='Unidades',index=False)
            for sheet in writer.book:
                sheet.freeze_panes='A2'
                sheet.auto_filter.ref=sheet.dimensions
                for column in sheet.columns:
                    sheet.column_dimensions[column[0].column_letter].width=min(42,max(18,len(str(column[0].value))+2))


def executar(reextrair=False):
    cfg.criar_pastas()
    if reextrair or not SOM_AREA.exists():
        generate_area_cache(SOM_AREA)
    frames=build_final(long_monthly(force=reextrair))
    exportar_planilhas()
    for name,frame in frames.items():
        print(name,len(frame),float(frame.time.min()),float(frame.time.max()),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--reextrair-efemerides',action='store_true')
    args=parser.parse_args()
    executar(args.reextrair_efemerides)


if __name__=='__main__':
    main()
