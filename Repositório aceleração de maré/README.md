# Aceleração de maré planetária e atividade solar

Códigos, séries e resultados da dissertação **Uma investigação sobre a influência planetária na variabilidade dos ciclos solares**, de Ronaldo Coelho Pereira, Programa de Pós-Graduação em Engenharia Aeroespacial, Universidade Federal do Rio Grande do Norte (PPGEA/UFRN). Orientador: Prof. Dr. José Henrique Fernandez. Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.

A modelagem está descrita no tópico **Modelagem da aceleração de marés sobre o Sol**, na Metodologia da dissertação. Este pacote permite construir as séries de maré, realizar as análises e gerar os respectivos gráficos e tabelas.

## Organização

- `Códigos de análise`: dez módulos e `requirements.txt`.
- `Conjunto de Dados`: SAM, pasta `Eventos` e README. As demais entradas são compartilhadas com o Repositório Eixo Z.
- `Séries de aceleração de maré`: SOM, SRA e SRD em CSV/XLSX e a integração espacial mensal usada nas correlações.
- `Saídas`: Fourier, coerência wavelet, mapas latitude–tempo, assimetria hemisférica, correlações com os parâmetros dos ciclos e eventos astronômicos com flares e EMCs.

Os resultados são gravados dentro deste repositório. `_processamento` é criada durante a execução para guardar bases e matrizes intermediárias, permitindo retomar os cálculos e reexportar resultados. Essa pasta não integra o pacote para publicação.

## Dados e caminhos

As fontes e a localização das entradas estão em [Conjunto de Dados/README.md](Conjunto%20de%20Dados/README.md). São utilizados `SOM e Ciclos.xlsx`, `SRA.xlsx`, `SRD.xlsx`, `SHE.xlsx`, `de440.bsp`, `de441_part-1.bsp` e `de441_part-2.bsp`, além da `SAM.txt` local. A etapa de eventos utiliza os CSV fornecidos em `Conjunto de Dados\Eventos`, com catálogo VTJ, flares, EMCs, painel mensal e calendário de validade. SHD não é utilizada. O preenchimento da SRA já está incorporado à planilha compartilhada pelo eixo Z.

Os códigos procuram as planilhas na pasta local `Conjunto de Dados`, caso ela contenha `SOM e Ciclos.xlsx`. Caso contrário, procuram em `Repositório Eixo Z\Conjunto de Dados`, ao lado deste repositório. A SAM é procurada primeiro na pasta local. Essa organização mantém a SAM e as bases específicas de eventos aqui, sem duplicar as entradas do eixo Z.

Se as pastas estiverem em outros locais, definir os caminhos **no CMD**, antes de executar:

```cmd
set "MARE_DADOS_DIR=D:\Minha pesquisa\Repositório Eixo Z\Conjunto de Dados"
set "MARE_EFEMERIDES_DIR=E:\Efemerides"
```

Substituir os exemplos pelos caminhos reais. A segunda variável só é necessária quando os BSP estiverem separados das planilhas. Não é necessário editar os códigos Python. As definições valem para o CMD atual. Para voltar à localização automática:

```cmd
set "MARE_DADOS_DIR="
set "MARE_EFEMERIDES_DIR="
```

## Preparar o ambiente

Utilizar Python 3.13 de 64 bits. No Explorador de Arquivos, abrir a pasta que contém `Códigos de análise`, digitar `cmd` na barra de endereços e pressionar Enter. Executar um comando por vez:

```cmd
python --version
```

```cmd
python -m venv .venv
```

```cmd
call ".venv\Scripts\activate.bat"
```

```cmd
python -m pip install -r "Códigos de análise\requirements.txt"
```

A criação do ambiente e a instalação são feitas uma vez por computador. Ao abrir outro CMD, reativar o ambiente. Os procedimentos gerais são os mesmos dos repositórios do eixo Z e do plano XY.

## Opção A — execução completa

Com o ambiente ativo e os dados disponíveis:

```cmd
python "Códigos de análise\executar_analises.py" --etapas todas --processos 2 --sem-tiff
```

Também é possível abrir `Executar tudo.cmd`, após preparar o ambiente. Bases já calculadas são reutilizadas. Para refazer a extração das séries e os mapas a partir dos BSP, acrescentar `--reextrair-efemerides` ao comando completo.

## Opção B — execução individual

Executar **um comando por vez**, na ordem abaixo. Aguardar o retorno do prompt antes do próximo. Não é necessário executar esta sequência depois de usar a opção completa.

**1. Preparação das séries e planilhas:**

```cmd
python "Códigos de análise\preparacao_dados.py"
```

Calcula as séries de maré e exporta três CSV, três XLSX e `Integração espacial SOM.npz`. Este último contém a integração mensal necessária às correlações. Se as séries distribuídas já estiverem disponíveis, esta etapa pode ser omitida para recalcular as análises. Para testar a reprodução desde as efemérides, executá-la.

**2. Fourier das grandezas de maré:**

```cmd
python "Códigos de análise\analise_fourier.py" --sem-tiff
```

Gera seis espectros, de potência e amplitude para SOM, SRA e SRD, com valores nos cinco principais picos de cada grandeza, marcadores coloridos e linhas-guia. A tabela contém até 20 periodicidades por grandeza. Não repete Fourier das séries solares.

**3. Coerência wavelet:**

```cmd
python "Códigos de análise\analise_wavelet.py" --sem-tiff
```

Calcula 13 pares com 999 séries solares substitutas, exporta os mapas individuais e o resumo de 56 combinações de grandeza e banda. As matrizes são gravadas em `_processamento\numericos`. A execução informa o progresso e pode retomar uma simulação interrompida, mantendo os mesmos dados e parâmetros.

**4. Mapas latitude–tempo e sobreposição da SAM:**

```cmd
python "Códigos de análise\mapas_mare.py" --processos 2 --sem-tiff
```

Calcula os campos mensais para 1874–2026 e gera 16 mapas: quatro grandezas, dois raios e versões com e sem sobreposição das áreas de manchas. O campo mensal é guardado em `_processamento\mapas` para reutilização. A extração das séries e o cálculo dos mapas são as etapas mais demoradas. Se faltar memória, repetir os mapas com `--processos 1`.

**5. Assimetria hemisférica da maré:**

```cmd
python "Códigos de análise\assimetria_hemisferica.py" --sem-tiff
```

Utiliza os campos mensais dos mapas e a SHE. Gera a comparação com os índices solares e a tabela dos testes.

**6. Correlações com os parâmetros dos ciclos:**

```cmd
python "Códigos de análise\correlacoes_ciclos.py" --sem-tiff
```

Utiliza a integração espacial da SOM e os delimitadores dos ciclos 1–24. Gera tabelas, oito gráficos e o registro dos 999 deslocamentos. Os CSV deste bloco usam ponto e vírgula como separador e vírgula decimal, preservando as médias pequenas em notação científica.

**7. Gerar o catálogo astronômico de Vênus, Terra e Júpiter:**

```cmd
python "Códigos de análise\gerar_catalogo_eventos.py"
```

Lê `de440.bsp` da pasta de efemérides e grava `Conjunto de Dados\Eventos\catalogo_eventos_JVT.csv`. Não exige que o CSV já exista e cria a pasta de destino quando necessário. Este passo deve ser executado **antes de `eventos_astronomicos.py`**. Os demais arquivos de flares, EMCs, calendário e painel mensal continuam sendo entradas fornecidas no pacote.

Para indicar outro local para a efeméride:

```cmd
python "Códigos de análise\gerar_catalogo_eventos.py" --efemeride "D:\Efemerides\de440.bsp"
```

Para gravar uma cópia em outro arquivo, usar `--saida "caminho\catalogo.csv"`. O comando gera apenas o catálogo, sem imagens; não utiliza `--sem-tiff`.

**8. Eventos astronômicos, flares e EMCs:**

```cmd
python "Códigos de análise\eventos_astronomicos.py" --sem-tiff
```

Utiliza as bases incluídas em `Conjunto de Dados\Eventos`. Recalcula 42 combinações de família astronômica, janela e classe solar, com 999 deslocamentos por família. Exporta a tabela completa, duas seleções nominais identificadas pelo teste de p e quatro gráficos em PDF/PNG. As datas astronômicas são lidas do catálogo gerado no passo 7. A execução completa também inclui o gerador antes desta análise.

**9. Verificação:**

```cmd
python "Códigos de análise\executar_analises.py" --etapas validar --sem-tiff
```

Confere rotação, cadências, amostras, tabelas, gráficos e, quando disponíveis, as matrizes wavelet calculadas. `configuracao.py` é importado pelos demais módulos; não deve ser executado separadamente. Se aparecer erro, interromper a sequência e conferir a mensagem antes de continuar.

## Imagens em alta resolução

Os exemplos geram PDF e PNG. Para gerar também TIFF sem perdas, **retirar `--sem-tiff` da própria linha que será colada no CMD**, sem editar o código. Os TIFFs usam **1000 dpi nos espectros** e **600 dpi nos mapas e demais gráficos**.

Por exemplo, para Fourier com TIFF:

```cmd
python "Códigos de análise\analise_fourier.py"
```

Para reexportar todas as imagens quando as matrizes wavelet e os campos dos mapas já tiverem sido calculados:

```cmd
python "Códigos de análise\executar_analises.py" --etapas saidas validar
```

Esse comando não repete a extração das efemérides nem as randomizações da wavelet. As rotinas de assimetria, correlação por ciclo e eventos astronômicos refazem seus testes por deslocamentos. `Executar saídas.cmd` percorre a mesma etapa, gerando somente PDF e PNG. Os PDFs mantêm sua qualidade com ou sem `--sem-tiff`; essa opção controla apenas a geração dos TIFFs. Mantê-la na validação quando os TIFFs não tiverem sido gerados.

## Parâmetros metodológicos

A aceleração é a diferença exata entre a atração planetária no ponto solar e no centro do Sol, somada vetorialmente para os oito planetas. As posições heliocêntricas das DE440/DE441 são transformadas para o referencial equatorial solar fixo, com polo em ascensão reta 286,13° e declinação 63,87°. Os parâmetros gravitacionais utilizados estão nos códigos. As grandezas de maré têm unidade m s⁻².

- **SOM:** DE440, raio 0,70 R☉, faixas 5° ≤ |latitude| ≤ 35°, 16 nós de Gauss–Legendre por hemisfério e 360 longitudes. A integração é ponderada pela área. Calcula-se o RMS espacial diário antes da média mensal de calendário, sem os filtros das reconstruções.
- **SRA e SRD:** DE441, raio 0,70 R☉ e paralelos ±15°, com 12 longitudes em cada um. O RMS é calculado separadamente em cada paralelo e depois se toma a média aritmética entre ambos. São preservadas as componentes assinadas. A latitudinal é orientada para o equador antes da média hemisférica. Essa geometria não equivale à integração por área da SOM.
- **Filtros:** Butterworth de ordem 6 e fase zero, corte de 2 anos antes da média anual e corte adicional de 20 anos antes da média decadal. A agregação anual pondera os meses pela duração; a decadal pondera os anos pela duração. O processamento usa dados reais de −7000 a 2599, recortados aos intervalos solares após a filtragem.
- **Mapas:** DE440, raios 0,70 e 1,00 R☉, latitudes de −50° a +50° a cada 0,1° e 360 longitudes. Médias e RMS longitudinais são calculados diariamente antes da média mensal. A SAM mantém as épocas centrais de suas rotações de Carrington na sobreposição; não é apresentada como observação diária ou média mensal.
- **Fourier:** tendência linear removida, janela Hann e periodograma unilateral com `scaling="spectrum"`. A amplitude RMS é a raiz da potência; potência normalizada, amplitude normalizada e fração da potência total têm colunas distintas. Não há teste de significância dos picos.
- **Wavelet:** Morlet complexa, frequência adimensional 6 e passo de 1/12 de oitava. Ambas as séries são destendenciadas e padronizadas. A maré permanece fixa; a significância usa 999 séries solares substitutas por randomização de fases, com semente 20261110. As estatísticas excluem o cone de influência. O teste da média da banda e a média dos p locais são distintos, sem correção por comparações múltiplas.
- **Fase:** `W_maré × conjugado(W_solar)`; fase positiva indica antecedência da maré, módulo um período. A tabela inclui fase média circular, concentração e defasagem para toda a banda válida e para as áreas significativas. Essas medidas não determinam um atraso causal único.
- **Parâmetros dos ciclos:** médias aritméticas dos valores mensais cujas épocas centrais pertencem às janelas das fases ou ciclos. Não se integra a aceleração no tempo nem se atribui peso fracionário a meses cortados pelos limites. Pearson e Spearman são avaliados com 999 deslocamentos circulares distintos da série de maré, afastamento mínimo de 264 meses e semente 20261013. Incluem-se relações no mesmo ciclo, declínio de n com n+1 e comparação por paridade.
- **Assimetria:** paralelos ±15°, SHE e assimetria normalizada da maré. São avaliadas séries mensais e um passa-baixa ideal de 2 anos com extensão refletida, distinto dos filtros Butterworth das reconstruções. O teste utiliza 999 deslocamentos, afastamento mínimo de 132 meses e semente 20261020.

## Parâmetros da análise de eventos

O gerador reproduz a geometria tridimensional dos arquivos numéricos fornecidos. Usa posições heliocêntricas no referencial equatorial solar, com polo em ascensão reta 286,13° e declinação 63,87°, o centro da Terra (399) e o baricentro de Júpiter (5). O melhor eixo não orientado é calculado com pesos GM/r³. Alinhamentos e oposições admitem desvios máximos de 10°, classificados em 2,5°, 5° ou 10°. As quadraturas exigem simultaneamente desvio do par e desvio da perpendicularidade de até 5°, com classes de 2,5° e 5°.

As amostras diárias consecutivas são agrupadas por família e subtipo. A data representativa é a de menor desvio geométrico; a classe do episódio corresponde a esse instante. A varredura inclui uma amostra adicional em 2026-10-31 para o agrupamento, mantendo após essa etapa somente representantes até 2026-10-30. Esse recorte reproduz os 39 episódios do catálogo de referência. Os cálculos geométricos preservam as três componentes dos vetores.

O catálogo reproduzido para 1996-01-01 a 2026-10-30 contém 39 episódios VTJ: quatro alinhamentos, 12 oposições e 23 quadraturas. As janelas são inclusivas, de ±15 e ±30 dias, incluindo a data central. A união das janelas evita contar o mesmo dia duas vezes. Os denominadores são os dias válidos definidos no calendário fornecido, sem reestimar a cobertura dos catálogos.

As classes avaliadas são flares C, M e X e EMCs SCORE C, O, R e ER. A referência da razão de taxas é a média das taxas nulas de 999 deslocamentos circulares das datas, realizados separadamente nos ciclos solares 23, 24 e 25. A semente é 20261030 mais o índice da família.

Os arquivos de origem trazem dois testes distintos, preservados com nomes explícitos:

- `p_centered_on_mean`: compara os desvios absolutos em relação à média nula. É o critério dos asteriscos no gráfico de razões de taxas com referência pela média.
- `p_two_sided_empirical`: usa duas vezes a menor das caudas empíricas, limitado a 1. A seleção nominal por esse teste é exportada separadamente.
- `q_fdr_bh_empirical`: correção Benjamini–Hochberg dos p pelas duas caudas. Os asteriscos dos gráficos são nominais, sem essa correção.

Os dois valores de p não são intercambiáveis. A tabela completa mantém também a mediana e outras descrições da distribuição nula. O gráfico de média e mediana permite comparar essas referências sem substituir as taxas ou os testes.

| Intervalo | Bandas wavelet em anos |
|---|---|
| SOM | 2–4; 9–13; 18–24; 70–100 |
| SRA | 9–13; 18–24; 70–100; 170–230; 800–1200 |
| SRD | 70–100; 170–230; 800–1200; 1800–2600 |

ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), foram utilizados no desenvolvimento e na revisão das rotinas. A concepção, as decisões metodológicas e a responsabilidade pelos resultados são do autor.
