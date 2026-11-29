"""hemisferios.py
Autor: Ronaldo Coelho Pereira — pesquisador e estudante de mestrado.
Instituição: Universidade Federal do Rio Grande do Norte (UFRN).
Programa: Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA).
Dissertação: Uma investigação sobre a influência planetária na variabilidade dos ciclos solares.
Orientador: Prof. Dr. José Henrique Fernandez.
Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.
Objetivo: Calcular a concordância entre a dominância hemisférica e o indicador F(t)=-z(t).
Método: SHD/SHE mensais e alisadas na fonte; comparação simultânea de sinais; 999 substitutas de N-S; cortes N+S>0 e N+S>=10; teste unilateral.
Uso de IA: ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), no desenvolvimento e na revisão das rotinas.
"""
from __future__ import annotations
import numpy as np
import pandas as pd
import json
from configuracao import config_paths_RESULTS
hemisphere_core_SEMENTE = 20261112
hemisphere_core_N_SUBSTITUTAS = 999
hemisphere_core_CORTES = (0, 10)

def hemisphere_core_ler_series(path):
    tabela = pd.read_csv(path, float_precision='round_trip')
    series = {}
    for nome in ('SHD', 'SHE'):
        base = tabela.loc[tabela.serie.eq(nome)].sort_values('mes').reset_index(drop=True)
        if base.empty or not np.all(np.diff(base.mes) == 1):
            raise ValueError(f'Grade mensal inválida em {path.name}, {nome}')
        if not np.isfinite(base[['N', 'S', 'z_Rsol']].to_numpy()).all():
            raise ValueError(f'Valores mensais ausentes em {path.name}, {nome}')
        series[nome] = base
    return series

def hemisphere_core_sorteio_fases(diferenca, rng):
    espectro = np.fft.rfft(diferenca)
    amplitudes = abs(espectro)
    par = len(diferenca) % 2 == 0
    limite = len(espectro) - int(par)
    fases = rng.uniform(0, 2 * np.pi, (hemisphere_core_N_SUBSTITUTAS, limite - 1))
    coeficientes = np.empty((hemisphere_core_N_SUBSTITUTAS, len(espectro)), dtype=complex)
    coeficientes[:, 0] = espectro[0].real
    coeficientes[:, 1:limite] = amplitudes[1:limite] * np.exp(1j * fases)
    if par:
        coeficientes[:, -1] = amplitudes[-1] * rng.choice([-1, 1], hemisphere_core_N_SUBSTITUTAS)
    substitutas = np.fft.irfft(coeficientes, n=len(diferenca), axis=1)
    erro = float(np.max(abs(abs(np.fft.rfft(substitutas, axis=1)) - amplitudes)) / amplitudes.max())
    if erro > 1e-12:
        raise ArithmeticError('As amplitudes de Fourier não foram preservadas')
    return (np.sign(substitutas), erro)

def hemisphere_core_elegiveis(base, corte):
    total = (base.N + base.S).to_numpy()
    return (total > 0) & (total >= corte) & base.N.ne(base.S).to_numpy() & base.z_Rsol.ne(0).to_numpy()

def hemisphere_core_comparar(serie, versao, janela, base, rng, mascara_comum=None):
    difference = (base.N - base.S).to_numpy()
    solar = np.sign(difference)
    orbital = -np.sign(base.z_Rsol.to_numpy())
    surrogates, error = hemisphere_core_sorteio_fases(difference, rng)
    rows = []
    for minimum in hemisphere_core_CORTES:
        mask = hemisphere_core_elegiveis(base, minimum)
        if mascara_comum is not None:
            mask &= mascara_comum[minimum]
        n = int(mask.sum())
        if not n or np.any(surrogates[:, mask] == 0):
            raise ValueError('Denominador inválido na concordância de sinais')
        observed = float(np.mean(solar[mask] == orbital[mask]))
        null = np.mean(surrogates[:, mask] == orbital[mask], axis=1)
        k = int(np.count_nonzero(null >= observed - 1e-12))
        rows.append({'serie': serie, 'versao': versao, 'janela': janela, 'inicio': base.data.iloc[0], 'fim': base.data.iloc[-1], 'minimo_N_mais_S': minimum, 'n': n, 'n_concordantes': round(observed * n), 'concordancia': observed, 'n_solar_substitutas': hemisphere_core_N_SUBSTITUTAS, 'k_fases': k, 'p_fases_999': (1 + k) / (1 + hemisphere_core_N_SUBSTITUTAS), 'erro_relativo_fft': error})
    return (rows, {})

def compute_agreement_run():
    sources = {'média': hemisphere_core_ler_series(config_paths_RESULTS / 'hemisferios_mensais.csv'), 'alisada': hemisphere_core_ler_series(config_paths_RESULTS / 'hemisferios_alisados.csv')}
    seeds = iter(np.random.SeedSequence(hemisphere_core_SEMENTE).spawn(6))
    records = []
    for tag in ('SHD', 'SHE'):
        pd.testing.assert_frame_equal(sources['média'][tag][['mes', 'z_Rsol']], sources['alisada'][tag][['mes', 'z_Rsol']])
        for version, series in sources.items():
            rows, _ = hemisphere_core_comparar(tag, version, 'completa', series[tag], np.random.default_rng(next(seeds)))
            records.extend(rows)
    data = pd.DataFrame(records)
    data.to_csv(config_paths_RESULTS / 'concordancia_hemisferica_detalhada.csv', index=False, float_format='%.12g')
    table = data[['serie', 'versao', 'minimo_N_mais_S', 'n', 'concordancia', 'p_fases_999']].copy()
    table.columns = ['serie', 'tratamento', 'minimo_N_mais_S', 'meses_validos', 'concordancia_pct', 'p_fases_999']
    table.tratamento = table.tratamento.map({'média': 'Média mensal', 'alisada': 'Alisamento de 13 meses'})
    table.concordancia_pct *= 100
    table.to_csv(config_paths_RESULTS / 'Tabela_05_concordancia_hemisferica.csv', index=False)
    (config_paths_RESULTS / 'agreement_method.json').write_text(json.dumps({'surrogates': 999, 'random_seed': hemisphere_core_SEMENTE, 'solar_surrogate': 'Fourier phase randomization of N-S', 'orbital_series': 'fixed; F=-z', 'mask': 'N+S>0, N!=S, z!=0; additional sensitivity N+S>=10', 'p_value': 'one-sided (1 + count(null agreement >= observed agreement - 1e-12))/1000', 'multiple_comparison_correction': False, 'published_test_column': 'p_fases_999', 'descricao': 'Concordância simultânea com 999 substitutas da diferença N-S.'}, indent=2), encoding='utf-8')
    print(table.to_string(index=False), flush=True)
