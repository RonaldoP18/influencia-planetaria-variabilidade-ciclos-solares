# Bases da análise de eventos astronômicos e atividade solar

Estes arquivos são as entradas utilizadas para reproduzir os resultados fornecidos da análise VTJ, no intervalo de 1996-01-01 a 2026-10-30. As bases solares são fornecidas como um conjunto fixo; o programa não baixa nem substitui automaticamente os registros por dados atuais. O catálogo astronômico pode ser reproduzido a partir da efeméride DE440.

| Arquivo | Conteúdo |
|---|---|
| `catalogo_eventos_JVT.csv` | Datas e classificação dos 39 episódios de Vênus, Terra e Júpiter: quatro alinhamentos, 12 oposições e 23 quadraturas. Gerado por `gerar_catalogo_eventos.py`, a partir de `de440.bsp`, antes de executar a análise estatística. |
| `flares_noaa_1996_2026.csv` | Registros GOES/NOAA-NCEI, com datas, classes, magnitudes e fluxos. A análise compara C, M e X. |
| `cmes_cdaw_classificacao_SCORE.csv` | Catálogo SOHO/LASCO CDAW, com velocidades e classificação SCORE. São comparadas C (500–999 km/s), O (1000–1999), R (2000–2999) e ER (≥3000). A classe S não integra as comparações. |
| `calendario_validade.csv` | Dias considerados válidos para flares e EMCs, usados nos denominadores das taxas observadas e deslocadas. |
| `painel_mensal_1996_2026.csv` | Número mensal de manchas e informações auxiliares para as sobreposições. |
| `proveniencia_catalogos.json` | URLs e identificação dos arquivos de origem, datas, contagens e hashes registrados na obtenção dos catálogos. |

Fontes registradas:

- [NOAA/NCEI — GOES XRS Flare Report](https://data.ngdc.noaa.gov/platforms/solar-space-observing-satellites/goes/multi/l2/data/xrsf-l2-flrpt_science/csv/).
- [NASA/GSFC — catálogo SOHO/LASCO CDAW](https://cdaw.gsfc.nasa.gov/CME_list/).
- [WDC-SILSO — dados do número de manchas](https://www.sidc.be/SILSO/datafiles).

Os testes e os comandos de execução estão no [README principal](../../README.md). Para ler estas bases de outro local, definir `MARE_EVENTOS_DIR` no CMD antes de executar.

## Gerar o catálogo antes da análise

No CMD aberto na raiz do repositório, com o ambiente ativo:

```cmd
python "Códigos de análise\gerar_catalogo_eventos.py"
```

Em seguida:

```cmd
python "Códigos de análise\eventos_astronomicos.py"
```

O gerador utiliza a geometria tridimensional do catálogo que acompanha os resultados: eixos não orientados ponderados por GM/r³, agrupamento de dias consecutivos e representante de menor desvio. A varredura inclui 2026-10-31 como amostra de contexto; o recorte das datas representativas termina em 2026-10-30. São reproduzidos quatro alinhamentos, 12 oposições e 23 quadraturas.

O gerador cria somente `catalogo_eventos_JVT.csv`. Os arquivos de flares, EMCs, calendário e painel mensal precisam permanecer nesta pasta. `MARE_EFEMERIDES_DIR` indica outra pasta dos BSP e `MARE_EVENTOS_DIR` permite mudar a pasta de destino das bases de eventos.
