# Uma investigação sobre a influência planetária na variabilidade dos ciclos solares

**Autor:** Ronaldo Coelho Pereira  
**Orientador:** Prof. Dr. José Henrique Fernandez  
**Coorientador:** Prof. Dr. Filipe Emanuel Vieira Taveiros  
**Programa:** Programa de Pós-Graduação em Engenharia Aeroespacial (PPGEA)  
**Universidade:** Universidade Federal do Rio Grande do Norte (UFRN)  
**Unidade acadêmica:** Escola de Ciência e Tecnologia (ECT)  
**Natureza do trabalho:** Dissertação de mestrado em Engenharia Aeroespacial  
**Local e ano:** Natal, RN, Brasil, 2026

Este repositório reúne os códigos, os dados preparados, as séries derivadas e os resultados associados à dissertação de mestrado **Uma investigação sobre a influência planetária na variabilidade dos ciclos solares**. A pesquisa investiga associações entre a atividade solar, o Movimento Inercial Solar (MIS) em torno do Baricentro do Sistema Solar e as acelerações diferenciais de maré produzidas pelos oito planetas.

As efemérides JPL/NASA DE440 e DE441 são combinadas com registros observacionais e reconstruções da atividade solar, permitindo análises em escalas decenais a milenares. A investigação abrange periodicidades, coerência entre séries, distribuição hemisférica das manchas, características dos ciclos solares e ocorrência de flares e ejeções de massa coronal (EMCs).

## Organização do repositório

O conteúdo está dividido em três pastas, correspondentes às frentes de análise da dissertação:

```text
.
├── README.md
├── Repositório Eixo Z/
│   ├── Códigos de análise/
│   ├── Conjunto de Dados/
│   ├── Séries do movimento axial/
│   ├── Saídas/
│   ├── Executar tudo.cmd
│   ├── Executar saídas.cmd
│   └── README.md
├── Repositório Plano XY/
│   ├── Códigos de análise/
│   ├── Conjunto de Dados/
│   ├── Séries do movimento planar/
│   ├── Saídas/
│   ├── Executar tudo.cmd
│   ├── Executar saídas.cmd
│   └── README.md
└── Repositório aceleração de maré/
    ├── Códigos de análise/
    ├── Conjunto de Dados/
    │   ├── SAM.txt
    │   ├── Eventos/
    │   └── README.md
    ├── Séries de aceleração de maré/
    ├── Saídas/
    ├── Executar tudo.cmd
    ├── Executar saídas.cmd
    └── README.md
```

### Movimento axial do Sol

O [Repositório Eixo Z](Reposit%C3%B3rio%20Eixo%20Z/README.md) contém a obtenção da posição, velocidade, aceleração e arranque axiais do Sol, em formas assinadas e em módulo, em um referencial equatorial solar fixo com origem no baricentro. Inclui a preparação e o alinhamento temporal das séries, os espectros solares e axiais, a coerência wavelet e os testes de concordância entre o indicador geométrico associado à posição axial e a dominância hemisférica das manchas.

Essa pasta também concentra as séries solares compartilhadas pelas demais análises.

### Movimento planar do Sol

O [Repositório Plano XY](Reposit%C3%B3rio%20Plano%20XY/README.md) reúne as séries e análises da projeção do MIS no plano equatorial solar. As grandezas estão organizadas nas famílias de **movimento planar** e **dinâmica angular orbital**, incluindo distância projetada, aceleração, arranque, momento angular e torque. Contém espectros de potência e amplitude, mapas de coerência wavelet e tabelas de periodicidades e estatísticas por banda.

### Aceleração de maré planetária

O [Repositório aceleração de maré](Reposit%C3%B3rio%20acelera%C3%A7%C3%A3o%20de%20mar%C3%A9/README.md) contém a modelagem da aceleração gravitacional diferencial dos oito planetas sobre o Sol e sua decomposição em componentes radial, latitudinal e tangencial. Inclui séries temporais, mapas de distribuição na fotosfera e na tacoclina, sobreposições com as áreas de manchas e análises de Fourier e coerência wavelet.

Também reúne as análises de assimetria hemisférica da maré, as correlações com parâmetros dos ciclos solares e os testes de associação entre configurações de Vênus, Terra e Júpiter e a ocorrência de flares e EMCs. O catálogo astronômico pode ser reconstruído a partir da DE440 pelo código incluído nessa pasta.

## Dados e fontes

| Identificação | Conteúdo | Intervalo utilizado |
|---|---|---|
| SOM | Número total mensal de manchas e delimitadores dos ciclos solares | 1750–2026 |
| SHD | Número de manchas por hemisfério, em médias mensais e valores alisados | 1950–2026 |
| SHE | Registro hemisférico estendido do número de manchas | 1874–2020 |
| SRA | Reconstrução anual da atividade solar baseada em radiocarbono | 997 AEC–1899 EC |
| SRD | Reconstrução decadal da atividade solar | 6755 AEC–1885 EC |
| SAM | Áreas de manchas distribuídas em latitude por rotação de Carrington | 1874–2026 |

As fontes incluem WDC-SILSO, as reconstruções identificadas na dissertação, Solar Cycle Science e os catálogos GOES/NOAA e SOHO/LASCO CDAW. Os artigos, as páginas de obtenção dos dados e as informações sobre o tratamento das séries estão nos seguintes arquivos:

- [Fontes das séries solares e das efemérides](Reposit%C3%B3rio%20Eixo%20Z/Conjunto%20de%20Dados/README.md).
- [Dados compartilhados pelo plano XY](Reposit%C3%B3rio%20Plano%20XY/Conjunto%20de%20Dados/README.md).
- [Áreas de manchas e entradas da análise de maré](Reposit%C3%B3rio%20acelera%C3%A7%C3%A3o%20de%20mar%C3%A9/Conjunto%20de%20Dados/README.md).
- [Catálogos astronômicos, flares e EMCs](Reposit%C3%B3rio%20acelera%C3%A7%C3%A3o%20de%20mar%C3%A9/Conjunto%20de%20Dados/Eventos/README.md).

As planilhas solares estão em `Repositório Eixo Z/Conjunto de Dados`. As outras pastas reutilizam essas entradas, mantendo localmente apenas os dados específicos de suas análises. Preserve os nomes das três pastas e sua disposição lado a lado para utilizar a localização automática dos dados.

Os arquivos de efemérides **não acompanham o repositório**. Para reproduzir a extração desde as efemérides, baixar `de440.bsp`, `de441_part-1.bsp` e `de441_part-2.bsp` do [diretório oficial NASA/JPL NAIF](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/). Ambas as partes da DE441 são necessárias. Colocar os arquivos na pasta de dados do eixo Z ou indicar outra localização pelas variáveis descritas nos READMEs de cada análise.

## Métodos e resultados disponibilizados

A modelagem física e os procedimentos de análise estão descritos na Metodologia da dissertação. Os códigos e os READMEs específicos registram os parâmetros utilizados na transformação de coordenadas, nas derivadas numéricas, na filtragem e na agregação mensal, anual e decadal.

As análises espectrais incluem periodogramas de Fourier e coerência wavelet com Morlet complexa. A significância da coerência é estimada com 999 séries solares substitutas por randomização das fases de Fourier, mantendo fixa a série orbital ou de maré. As estatísticas são calculadas fora do cone de influência. Os demais testes utilizam os procedimentos específicos descritos em cada pasta, incluindo concordância de sinais, correlações de Pearson e Spearman e deslocamentos circulares.

As pastas `Saídas` disponibilizam gráficos em **PDF e PNG** e tabelas em **CSV e XLSX**. As tabelas espectrais apresentam até 20 periodicidades por grandeza. Os resumos wavelet distinguem coerência média por banda, significância dessa média, porcentagem da área localmente significativa, fase e defasagem.

## Reprodução das análises

Para consultar os resultados, basta abrir os arquivos das pastas `Saídas`. Para recalcular as análises, utilizar **Python 3.13 de 64 bits** e seguir o README da pasta correspondente. Cada uma contém as dependências em `Códigos de análise/requirements.txt` e instruções para:

1. Preparar o ambiente e conferir os arquivos de entrada.
2. Executar o pacote completo ou realizar as etapas individualmente, na ordem indicada.
3. Reconstruir as séries desde as efemérides ou utilizar as séries derivadas distribuídas, conforme a análise.
4. Exportar gráficos e tabelas e executar a verificação dos resultados.

Não é necessário editar os caminhos nos códigos ao transferir as pastas para outro computador, desde que a estrutura seja preservada. Os READMEs também explicam como indicar dados e efemérides armazenados em outro local.

Os códigos mantêm a opção de exportar imagens **TIFF sem perdas**, com **600 dpi nos mapas e 1000 dpi nos espectros**. Nos comandos apresentados com `--sem-tiff`, retirar essa opção da linha colada no CMD para gerar também os TIFFs. A validação deve usar a mesma opção de formatos adotada na geração.

Durante o cálculo, cada pasta pode criar `_processamento` para armazenar arquivos intermediários. Essa pasta é produzida localmente e não precisa ser obtida do GitHub para iniciar a reprodução. Os resultados finais são gravados em `Saídas` e nas respectivas pastas de séries derivadas.

## Uso de inteligência artificial

ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), foram utilizados como apoio no desenvolvimento e na revisão das rotinas computacionais. A concepção da pesquisa, as decisões metodológicas, a supervisão das análises e a responsabilidade pelo conteúdo e pelos resultados são do autor.

## Referência da dissertação

PEREIRA, R. C. Uma investigação sobre a influência planetária na variabilidade dos ciclos solares. 2026. 122 p. Dissertação (Mestrado em Engenharia Aeroespacial) — Programa de Pós-Graduação em Engenharia Aeroespacial, Universidade Federal do Rio Grande do Norte, Natal/RN, 2026.

Ao utilizar os códigos, os dados preparados ou os resultados, cite a dissertação e as fontes originais dos dados, identificadas nos READMEs de cada conjunto.
