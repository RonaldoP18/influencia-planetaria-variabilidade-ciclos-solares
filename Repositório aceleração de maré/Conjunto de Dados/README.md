# Dados para a análise de aceleração de maré

As planilhas solares e as efemérides são as mesmas disponibilizadas no **Repositório Eixo Z**. As fontes e os links de acesso estão no [README dos dados do eixo Z](../../Repositório%20Eixo%20Z/Conjunto%20de%20Dados/README.md).

Este pacote utiliza `SOM e Ciclos.xlsx`, `SRA.xlsx`, `SRD.xlsx`, `SHE.xlsx`, `de440.bsp`, `de441_part-1.bsp` e `de441_part-2.bsp`. Essas entradas não precisam ser duplicadas aqui. A localização automática e as variáveis `MARE_DADOS_DIR` e `MARE_EFEMERIDES_DIR` estão descritas no [README principal](../README.md).

O arquivo adicional mantido nesta pasta é **`SAM.txt`**, de David Hathaway, projeto Solar Cycle Science: áreas de manchas solares em 50 faixas uniformes em seno da latitude, por rotação de Carrington, em milionésimos do hemisfério solar (MSH). Os mapas preservam as épocas centrais das rotações na sobreposição.

- [Descrição e fonte — Solar Cycle Science](https://solarcyclescience.com/solarcycle.html).
- [Dados em ASCII — bflydata.txt](https://solarcyclescience.com/AR_Database/bflydata.txt).

As bases adicionais de eventos astronômicos, flares e EMCs estão em [Eventos/README.md](Eventos/README.md). Ao publicar, manter `SAM.txt`, a pasta `Eventos` e este README; as planilhas e os BSP continuam compartilhados com o eixo Z. Cite os provedores originais ao reutilizar os dados.

O catálogo astronômico da pasta `Eventos` pode ser refeito com `python "Códigos de análise\gerar_catalogo_eventos.py"`, antes da análise de flares e EMCs. O gerador utiliza `de440.bsp`; as bases observacionais de flares e EMCs são fornecidas separadamente.
