"""Coordena a reprodução das análises de aceleração de maré e atividade solar.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Extração DE440/DE441; séries de maré; Fourier; wavelet com 999 substitutas; mapas, assimetria e correlações por deslocamentos; catálogo VTJ a partir da DE440 e testes com flares/EMCs; exportação e verificação dos resultados.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
import argparse
import json
import subprocess
import sys
import numpy as np
import pandas as pd
import configuracao as cfg

ETAPAS=['preparar','fourier','wavelet','mapas','assimetria','correlacoes','catalogo','eventos','saidas','validar']
SEQUENCIA=['preparar','fourier','wavelet','mapas','assimetria','correlacoes','catalogo','eventos','validar']


def chamar(nome,*argumentos):
    comando=[sys.executable,str(cfg.RAIZ/'Códigos de análise'/nome),*argumentos]
    print('Executando:',nome,' '.join(argumentos),flush=True)
    subprocess.run(comando,check=True)


def validar(tiff=True):
    import preparacao_dados as p
    import analise_wavelet as w
    matrix=p.frame_matrix()
    np.testing.assert_allclose(matrix@matrix.T,np.eye(3),atol=3e-15)
    np.testing.assert_allclose(np.linalg.det(matrix),1,atol=3e-15)
    for tag,n,step in [('SOM',3319,1/12),('SRA',2896,1),('SRD',865,10)]:
        frame=pd.read_csv(cfg.caminho_serie(tag))
        assert len(frame)==n and np.isfinite(frame.to_numpy()).all(),tag
        np.testing.assert_allclose(np.diff(frame.time),step,rtol=0,atol=2e-10)
        assert cfg.caminho_serie(tag).with_suffix('.xlsx').is_file()
    with np.load(cfg.INTEGRACAO_SOM) as archive:
        assert int(archive['n_lat_gauss'])==16 and int(archive['n_longitudes'])==360
        assert float(archive['latitude_min'])==5 and float(archive['latitude_max'])==35
        assert float(archive['raio_solar'])==.70
    summary=pd.read_csv(cfg.OUTPUTS/'Análise de coerência wavelet/Resumo wavelet por banda.csv')
    assert len(summary)==56 and not summary.duplicated(['intervalo','grandeza','banda']).any()
    assert summary.numero_substitutas.eq(999).all()
    assert summary.coerencia_media_banda.between(0,1).all()
    assert summary.p_media_banda.between(.001,1).all()
    assert summary.area_significativa_pct.between(0,100).all()
    matrices=[cfg.NUMERICOS/f'{tag}_{var}.npz' for tag in w.CFG for var in w.VARS[tag]]
    present=sum(path.is_file() for path in matrices)
    if present:
        assert present==13 and w.METRICAS.is_file(),'Matrizes wavelet incompletas.'
        actual=w.resumo_bandas()
        keys=['intervalo','grandeza','banda']
        pd.testing.assert_frame_equal(summary.sort_values(keys).reset_index(drop=True),
            actual[summary.columns].sort_values(keys).reset_index(drop=True),check_dtype=False,atol=1e-9,rtol=1e-9)
    for folder,count in [('Análise de Fourier da maré',6),('Análise de coerência wavelet',13),
                         ('Mapas de aceleração de maré',16),('Assimetria hemisférica da maré',1),('Correlações maré e ciclos',8),('Eventos astronômicos, flares e EMCs',4)]:
        pdfs=list((cfg.OUTPUTS/folder).glob('*.pdf'))
        assert len(pdfs)==count,(folder,len(pdfs))
        for pdf in pdfs:
            assert pdf.with_suffix('.png').is_file(),pdf
            if tiff:
                from PIL import Image
                with Image.open(pdf.with_suffix('.tif')) as image:
                    expected=1000 if 'Fourier' in folder else 600
                    assert all(abs(d-expected)<.1 for d in image.info['dpi']),pdf
    corr=cfg.OUTPUTS/'Correlações maré e ciclos'
    for name,n in [('T01_medias',720),('T02_globais',50),('T03_fases_mesmo_ciclo',300),
                   ('T04_declinio_n_n1',15),('T05_paridade',5),('deslocamentos_MC999',999)]:
        frame=pd.read_csv(corr/f'{name}.csv',sep=';',decimal=',')
        assert len(frame)==n,(name,len(frame))
    events=pd.read_csv(cfg.OUTPUTS/'Eventos astronômicos, flares e EMCs/Resultados eventos flares e EMCs.csv')
    assert len(events)==42 and not events.duplicated(['family','window_each_side_days','outcome']).any()
    assert events.n_valid_shifts.eq(999).all()
    assert events.p_centered_on_mean.between(.001,1).all()
    assert events.p_two_sided_empirical.between(.001,1).all()
    report=dict(referencial_ortogonal=True,series=3,pares_wavelet=13,bandas_wavelet=56,
                matrizes_calculadas_conferidas=present,PDF=48,PNG=48,TIFF_verificado=tiff)
    print(json.dumps(report,ensure_ascii=False,indent=2),flush=True)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--etapas',nargs='+',choices=['todas',*ETAPAS],default=['todas'])
    parser.add_argument('--sem-tiff',action='store_true')
    parser.add_argument('--processos',type=int,default=2,help='Anos de mapas calculados em paralelo.')
    parser.add_argument('--reextrair-efemerides',action='store_true')
    args=parser.parse_args()
    stages=set(SEQUENCIA if 'todas' in args.etapas else args.etapas)
    flags=['--sem-tiff'] if args.sem_tiff else []
    print('Dados compartilhados:',cfg.DADOS,flush=True)
    print('SAM:',cfg.SAM,flush=True)
    print('Destino:',cfg.RAIZ,flush=True)
    if 'preparar' in stages:
        chamar('preparacao_dados.py',*(['--reextrair-efemerides'] if args.reextrair_efemerides else []))
    if 'fourier' in stages:
        chamar('analise_fourier.py',*flags)
    if 'wavelet' in stages:
        chamar('analise_wavelet.py',*flags)
    if 'mapas' in stages:
        chamar('mapas_mare.py','--processos',str(max(1,args.processos)),*flags,
               *(['--forcar'] if args.reextrair_efemerides else []))
    if 'assimetria' in stages:
        chamar('assimetria_hemisferica.py',*flags)
    if 'correlacoes' in stages:
        chamar('correlacoes_ciclos.py',*flags)
    if 'catalogo' in stages:
        chamar('gerar_catalogo_eventos.py')
    if 'eventos' in stages:
        chamar('eventos_astronomicos.py',*flags)
    if 'saidas' in stages:
        chamar('analise_fourier.py',*flags)
        chamar('analise_wavelet.py','--somente-saidas',*flags)
        chamar('mapas_mare.py','--somente-saidas',*flags)
        chamar('assimetria_hemisferica.py',*flags)
        chamar('correlacoes_ciclos.py',*flags)
        chamar('eventos_astronomicos.py',*flags)
    if 'validar' in stages:
        validar(tiff=not args.sem_tiff)
    print('Etapas solicitadas concluídas.',flush=True)


if __name__=='__main__':
    main()
