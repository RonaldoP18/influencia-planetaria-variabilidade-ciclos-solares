# Fontes dos dados

Dados solares e efemérides utilizados nas análises do movimento axial do Sol.

| Arquivo | Conteúdo e intervalo | Artigo ou documentação | Banco de dados |
|---|---|---|---|
| `SOM e Ciclos.xlsx` | SOM: número total mensal de manchas, 1750–2026; inclui alisamento fornecido na fonte e delimitadores de ciclos | [Clette e Lefèvre (2016)](https://doi.org/10.1007/s11207-016-1014-y) | [WDC-SILSO: número total mensal](https://www.sidc.be/SILSO/datafiles) |
| `SHD.xlsx` | SHD: números hemisféricos mensais e alisados, 1950–2026; registros de Uccle e rede SILSO conforme o intervalo de origem | [Documentação da série de Uccle](https://www.sidc.be/SILSO/hemi5094) | [Página de obtenção dos dados hemisféricos](https://www.sidc.be/SILSO/monthlyhemisphericplot); [downloads SILSO](https://www.sidc.be/SILSO/datafiles) |
| `SHE.xlsx` | SHE: reconstrução hemisférica estendida, 1874–2020 | [Veronig et al. (2021)](https://doi.org/10.1051/0004-6361/202141195) | [Catálogo hemisférico estendido WDC-SILSO](https://www.sidc.be/SILSO/extheminum) |
| `SRA.xlsx` | SRA: reconstrução anual por radiocarbono, 997 AEC–1899 EC, com preenchimento de sete anos por PCHIP | Três artigos abaixo | Catálogos CDS/VizieR abaixo |
| `SRD.xlsx` | SRD: reconstrução decadal multiproxy, centros de década −6755 a 1885 | [Wu et al. (2018)](https://doi.org/10.1051/0004-6361/201731892) | [CDS/VizieR J/A+A/615/A93](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/615/A93) |

## Segmentos da SRA

| Intervalo de origem | Artigo | Catálogo e dados anuais |
|---|---|---|
| 997–7 AEC | [Usoskin et al. (2025)](https://doi.org/10.1051/0004-6361/202555148) | [J/A+A/698/A182](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/698/A182); [sn1000bc, TSV](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/698/A182/sn1000bc&-out.all&-out.max=unlimited) |
| 1–969 EC | [Usoskin et al. (2026)](https://doi.org/10.1051/0004-6361/202659038) | [J/A+A/708/A333](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/708/A333); [sn1000ce, TSV](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/708/A333/sn1000ce&-out.all&-out.max=unlimited) |
| 971–1899 EC | [Usoskin et al. (2021)](https://doi.org/10.1051/0004-6361/202140711) | [J/A+A/649/A141](https://vizier.cfa.harvard.edu/viz-bin/VizieR?-source=J/A%2BA/649/A141); [osn, TSV](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/649/A141/osn&-out.all&-out.max=unlimited) |

`Segmentos originais SRA.csv` é uma entrada obrigatória da etapa `preparar`. Contém os anos, os valores solares, as fontes e os DOI dos segmentos de origem. O código identifica sete anos ausentes, refaz o preenchimento por PCHIP com arredondamento para uma casa decimal e confere sua igualdade com `SRA.xlsx`. `SRA Sem Interpolação.xlsx` documenta os registros de origem e não é lido pelas rotinas de cálculo. A análise usa anos astronômicos: o ano 0 corresponde a 1 AEC. A SRD conserva as coordenadas temporais da planilha fornecida.

## Efemérides planetárias

- **Descrição:** [Park et al. (2021), The JPL Planetary and Lunar Ephemerides DE440 and DE441](https://doi.org/10.3847/1538-3881/abd414).
- **Diretório oficial de download para os três arquivos:** [NASA/JPL NAIF — efemérides planetárias SPK](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/).
- **Arquivos:** `de440.bsp`, `de441_part-1.bsp` e `de441_part-2.bsp`. Ambas as partes da DE441 são necessárias.

Os BSP não integram o repositório. Baixar os três arquivos do diretório oficial acima e colocá-los em `Conjunto de Dados`, ou indicar outra pasta por `EIXO_Z_EFEMERIDES_DIR`.

## Arquivo adicional

`SAM.txt`: áreas de manchas em 50 faixas de latitude por rotação de Carrington, em milionésimos do hemisfério solar. Fonte: [Solar Cycle Science, David Hathaway](https://solarcyclescience.com/solarcycle.html); [dados em ASCII](https://solarcyclescience.com/AR_Database/bflydata.txt). Não utilizado pelas análises do eixo Z.

As fontes tabulares estão em `FONTES.csv`. Cite os provedores e artigos originais ao reutilizar os dados. Consulte o [README principal](../README.md) para a ordem de execução.
