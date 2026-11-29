"""Coordena a reprodução das análises do eixo Z da dissertação.
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Método: efemérides DE440/DE441, filtragem e alinhamento solar; Fourier;
coerência wavelet com 999 substitutas; concordância hemisférica; exportação.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
import argparse
import json
import numpy as np
import pandas as pd
import configuracao as cfg

ETAPAS = ['preparar', 'planilhas', 'fourier', 'concordancia', 'wavelet', 'saidas', 'validar']


def validar(exigir_tiff=True):
    import preparacao_dados as dados
    import analise_wavelet as w
    matriz = dados.axial_dynamics_ROT
    np.testing.assert_allclose(matriz @ matriz.T, np.eye(3), atol=3e-15)
    np.testing.assert_allclose(np.linalg.det(matriz), 1, atol=3e-15)
    w.wavelet_core_selftest()
    registro = {'referencial_ortogonal': True, 'series': {}}
    for tag, n, passo in [('SOM', 3319, 1 / 12), ('SRA', 2896, 1), ('SRD', 865, 10)]:
        frame = pd.read_csv(cfg.config_paths_aligned_path(tag))
        assert len(frame) == n and np.isfinite(frame.to_numpy()).all()
        np.testing.assert_allclose(np.diff(frame.decimal_year), passo, rtol=0, atol=2e-12)
        registro['series'][tag] = {'amostras': n, 'passo_anos': passo}
    salvo = pd.read_csv(cfg.OUTPUTS / 'Análise de coerência wavelet' / 'Resumo wavelet por banda.csv')
    assert len(salvo) == 88 and not salvo.duplicated(['serie', 'grandeza', 'banda']).any()
    assert salvo.numero_substitutas.eq(999).all()
    assert salvo.coerencia_media_banda.between(0, 1).all()
    assert salvo.p_media_banda.between(0.001, 1).all()
    assert salvo.area_significativa_pct.between(0, 100).all()
    mapas = [cfg.config_paths_RESULTS / f'{tag}_{var}.npz'
             for tag in cfg.config_paths_TAGS for var in w.wavelet_analysis_VARIABLES]
    presentes = sum(path.is_file() for path in mapas)
    if presentes:
        if presentes != 24:
            raise FileNotFoundError('Matrizes wavelet incompletas. Execute a etapa wavelet para os três intervalos.')
        for path in mapas:
            with np.load(path) as z:
                assert int(z['n_surrogates']) == 999 and bool(z['orbit_fixed'])
                assert z['coherence'].shape == z['phase'].shape == z['p_local'].shape == z['valid'].shape
                assert np.isfinite(z['coherence']).all() and np.isfinite(z['phase']).all()
                assert ((z['coherence'] >= 0) & (z['coherence'] <= 1)).all()
        resumo = w.wavelet_band_summary().rename(columns=cfg.COLUNAS_PUBLICAS)
        for coluna in resumo.select_dtypes(include='object'):
            resumo[coluna] = resumo[coluna].map(cfg.traduzir_texto)
        chaves = ['serie', 'grandeza', 'banda']
        pd.testing.assert_frame_equal(
            salvo.sort_values(chaves).reset_index(drop=True),
            resumo[salvo.columns].sort_values(chaves).reset_index(drop=True),
            check_dtype=False, atol=1e-9, rtol=1e-9)
    registro['matrizes_calculadas_conferidas'] = presentes
    for pasta, n in [('Análise de Fourier solar', 8), ('Análise de Fourier axial', 12), ('Análise de coerência wavelet', 24)]:
        pdfs = list((cfg.OUTPUTS / pasta).glob('*.pdf'))
        assert len(pdfs) == n, (pasta, len(pdfs))
        for pdf in pdfs:
            assert pdf.with_suffix('.png').is_file()
            if exigir_tiff:
                from PIL import Image
                with Image.open(pdf.with_suffix('.tif')) as image:
                    esperado = 600 if 'wavelet' in pasta else 1000
                    assert all(abs(d - esperado) < 0.1 for d in image.info['dpi'])
    registro.update({'resumos_por_banda': 88, 'PDF': 44, 'PNG': 44, 'TIFF_verificado': exigir_tiff})
    print(json.dumps(registro, ensure_ascii=False, indent=2), flush=True)
    return registro


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument('--etapas', nargs='+', choices=['todas', *ETAPAS], default=['todas'])
    p.add_argument('--processos', type=int, default=2)
    p.add_argument('--reextrair-efemerides', action='store_true')
    p.add_argument('--sem-tiff', action='store_true')
    a = p.parse_args()
    etapas = set(ETAPAS if 'todas' in a.etapas else a.etapas)
    if etapas != {'validar'}:
        cfg.config_paths_ensure_directories()
    print('Dados:', cfg.config_paths_DATASET, flush=True)
    print('Destino:', cfg.config_paths_DATA_FILES, flush=True)
    if 'preparar' in etapas:
        import preparacao_dados
        preparacao_dados.prepare_data_run(a.reextrair_efemerides)
    if 'planilhas' in etapas:
        import preparacao_dados
        preparacao_dados.export_workbooks_portable_run()
    if 'fourier' in etapas:
        import analise_fourier
        analise_fourier.compute_fourier_run()
    if 'concordancia' in etapas:
        import preparacao_dados
        import hemisferios
        mensal = pd.read_csv(cfg.config_paths_aligned_path('SOM'))
        preparacao_dados.prepare_data_prepare_hemispheres(mensal)
        hemisferios.compute_agreement_run()
        tabela = pd.read_csv(cfg.config_paths_RESULTS / 'concordancia_hemisferica_detalhada.csv')
        pasta = cfg.pasta_saida('Concordância hemisférica')
        cfg.salvar_tabela(tabela, pasta, 'Concordância de sinais',
                         'Concordância simultânea entre sgn(N-S) e sgn(-z), com 999 substitutas da diferença N-S; p unilateral.')
    if 'wavelet' in etapas:
        import analise_wavelet
        for tag in cfg.config_paths_TAGS:
            analise_wavelet.wavelet_analysis_calculate(tag, 999, a.processos)
    if 'saidas' in etapas:
        import analise_fourier
        import analise_wavelet
        faltantes = [cfg.config_paths_RESULTS / f'{tag}_{var}.npz'
                     for tag in cfg.config_paths_TAGS for var in analise_wavelet.wavelet_analysis_VARIABLES
                     if not (cfg.config_paths_RESULTS / f'{tag}_{var}.npz').is_file()]
        faltantes += [cfg.config_paths_RESULTS / f'resultados_{tag}.csv'
                      for tag in cfg.config_paths_TAGS if not (cfg.config_paths_RESULTS / f'resultados_{tag}.csv').is_file()]
        if faltantes:
            raise SystemExit('Execute primeiro --etapas wavelet para calcular as matrizes; depois execute --etapas saidas. As séries axiais necessárias já acompanham o pacote.')
        analise_fourier.export_fourier_outputs(tiff=not a.sem_tiff)
        analise_wavelet.export_wavelet_outputs(tiff=not a.sem_tiff)
    if 'validar' in etapas:
        validar(exigir_tiff=not a.sem_tiff)
    print('Etapas solicitadas concluídas.', flush=True)


if __name__ == '__main__':
    main()
