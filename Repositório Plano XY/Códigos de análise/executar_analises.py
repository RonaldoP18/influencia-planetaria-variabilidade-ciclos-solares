"""Coordena a reprodução das análises do MIS no plano XY.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Área: Engenharia Aeroespacial.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: Extração e filtragem das séries; Fourier apenas das grandezas planares; coerência wavelet com 999 substitutas; exportação e verificação dos resultados.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
import argparse
import json
import numpy as np
import pandas as pd
import configuracao as cfg

ETAPAS=['preparar','planilhas','fourier','wavelet','saidas','validar']


def validate(tiff=True):
    import preparacao_dados as d
    import analise_wavelet as w
    np.testing.assert_allclose(d.ROT@d.ROT.T,np.eye(3),atol=3e-15)
    np.testing.assert_allclose(np.linalg.det(d.ROT),1,atol=3e-15)
    for tag,n,step in [('SOM',3319,1/12),('SRA',2896,1),('SRD',865,10)]:
        frame=pd.read_csv(cfg.config_paths_aligned_path(tag))
        assert len(frame)==n and np.isfinite(frame[['solar',*d.VARS]].to_numpy()).all()
        np.testing.assert_allclose(np.diff(frame.decimal_year),step,atol=2e-12,rtol=0)
    summary=pd.read_csv(cfg.OUTPUTS/'Análise de coerência wavelet/Resumo wavelet por banda.csv')
    assert len(summary)==117 and not summary.duplicated(['serie','grandeza','banda']).any()
    assert summary.numero_substitutas.eq(999).all()
    assert summary.coerencia_media_banda.between(0,1).all()
    assert summary.p_media_banda.between(.001,1).all()
    assert summary.area_significativa_pct.between(0,100).all()
    maps=[cfg.config_paths_RESULTS/f'{tag}_{var}.npz' for tag in w.TAGS for var in w.ALL_VARS]
    present=sum(path.exists() for path in maps)
    if present:
        assert present==27,'Execute wavelet para os três intervalos.'
        actual=w.band_summary()
        keys=['serie','grandeza','banda']
        pd.testing.assert_frame_equal(summary.sort_values(keys).reset_index(drop=True),
            actual[summary.columns].sort_values(keys).reset_index(drop=True),check_dtype=False,atol=1e-9,rtol=1e-9)
    for folder,n in [('Análise de Fourier planar',12),('Análise de coerência wavelet',27)]:
        pdfs=list((cfg.OUTPUTS/folder).glob('*.pdf'))
        assert len(pdfs)==n,(folder,len(pdfs))
        for pdf in pdfs:
            assert pdf.with_suffix('.png').is_file()
            if tiff:
                from PIL import Image
                with Image.open(pdf.with_suffix('.tif')) as image:
                    expected=600 if 'wavelet' in folder else 1000
                    assert all(abs(value-expected)<.1 for value in image.info['dpi'])
    report={'referencial_ortogonal':True,'series':3,'grandezas':9,'resumos_por_banda':117,
            'matrizes_calculadas_conferidas':present,'espectros':12,'mapas_individuais':27,'TIFF_verificado':tiff}
    print(json.dumps(report,ensure_ascii=False,indent=2),flush=True)
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument('--etapas',nargs='+',choices=['todas',*ETAPAS],default=['todas'])
    parser.add_argument('--processos',type=int,default=2)
    parser.add_argument('--reextrair-efemerides',action='store_true')
    parser.add_argument('--sem-tiff',action='store_true')
    args=parser.parse_args()
    stages=set(ETAPAS if 'todas' in args.etapas else args.etapas)
    if stages!={'validar'}:
        cfg.config_paths_ensure_directories()
    print('Dados:',cfg.config_paths_DATASET,flush=True)
    print('Destino:',cfg.config_paths_DATA_FILES,flush=True)
    if 'preparar' in stages:
        import preparacao_dados as d
        d.run(args.reextrair_efemerides)
    if 'planilhas' in stages:
        import preparacao_dados as d
        d.export_workbooks()
    if 'fourier' in stages:
        import analise_fourier as f
        f.export_outputs(tiff=False,figures=False)
    if 'wavelet' in stages:
        import analise_wavelet as w
        for tag in w.TAGS:
            w.analyze(tag,999,args.processos)
    if 'saidas' in stages:
        import analise_wavelet as w
        needed=[cfg.config_paths_RESULTS/f'{tag}_{var}.npz' for tag in w.TAGS for var in w.ALL_VARS]
        needed.extend(cfg.config_paths_RESULTS/f'metricas_{tag}.csv' for tag in w.TAGS)
        if not all(path.is_file() for path in needed):
            raise SystemExit('Execute primeiro --etapas wavelet; depois exporte as saídas.')
        import analise_fourier as f
        f.export_outputs(tiff=not args.sem_tiff)
        w.export_outputs(tiff=not args.sem_tiff)
    if 'validar' in stages:
        validate(tiff=not args.sem_tiff)
    print('Etapas solicitadas concluídas.',flush=True)


if __name__=='__main__':
    main()
