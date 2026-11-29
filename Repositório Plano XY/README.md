# Movimento inercial solar no plano XY

Códigos, séries e resultados da dissertação **Uma investigação sobre a influência planetária na variabilidade dos ciclos solares**, de Ronaldo Coelho Pereira, Programa de Pós-Graduação em Engenharia Aeroespacial, Universidade Federal do Rio Grande do Norte (PPGEA/UFRN). Orientador: Prof. Dr. José Henrique Fernandez. Coorientador: Prof. Dr. Filipe Emanuel Vieira Taveiros.

## Organização

- `Códigos de análise`: preparação das séries, Fourier, coerência wavelet, configuração e execução.
- `Conjunto de Dados`: entradas compartilhadas com o Repositório Eixo Z. As fontes estão no README dessa pasta.
- `Séries do movimento planar`: séries SOM, SRA e SRD alinhadas às cadências solares, em CSV e XLSX.
- `Saídas`: espectros planares, mapas individuais de coerência e tabelas de resultados.

Os caminhos são relativos à pasta deste repositório. Ao copiar a estrutura para outro computador, não é necessário editar os códigos. Os resultados são salvos na pasta do repositório, mesmo quando os dados são lidos de outro local. As pastas de resultados e `_processamento` são criadas durante a execução. Esta última guarda as bases e matrizes intermediárias usadas para exportar os resultados; não precisa ser distribuída.

## 1. Conferir os dados

Para reproduzir desde a extração das efemérides, colocar em `Conjunto de Dados`:

```text
SOM e Ciclos.xlsx
SRA.xlsx
SRD.xlsx
Segmentos originais SRA.csv
de440.bsp
de441_part-1.bsp
de441_part-2.bsp
```

São os mesmos arquivos utilizados no eixo Z. `Segmentos originais SRA.csv` permite conferir a reconstrução anual e o preenchimento das lacunas. SAM, SHD e SHE não são utilizados no plano XY.

Se os arquivos estiverem em outra pasta, informar os caminhos no CMD antes da execução:

```cmd
set "PLANO_XY_DADOS_DIR=C:\caminho\Repositório Eixo Z\Conjunto de Dados"
set "PLANO_XY_EFEMERIDES_DIR=D:\Efemerides"
```

Substituir os exemplos pelos caminhos reais. A segunda variável só é necessária quando os BSP estiverem separados das planilhas. Essas definições valem para o CMD atual. Para voltar às pastas padrão:

```cmd
set "PLANO_XY_DADOS_DIR="
set "PLANO_XY_EFEMERIDES_DIR="
```

## 2. Preparar o ambiente

Utilizar Python 3.13 de 64 bits. Abrir a pasta do repositório no Explorador de Arquivos, digitar `cmd` na barra de endereços e pressionar Enter. Executar um comando por vez:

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

O prefixo `(.venv)` indica que o ambiente está ativo. Em outro CMD, basta reativá-lo; a criação do ambiente e a instalação das dependências são feitas uma vez por computador. Se `python` não for reconhecido, instalar o Python antes de continuar.

Escolher **uma** das opções abaixo. Não é necessário executar as duas.

## 3. Opção A — execução completa

Com o ambiente ativo e os dados disponíveis:

```cmd
python "Códigos de análise\executar_analises.py" --etapas todas --processos 2 --sem-tiff
```

O comando prepara as séries, exporta as planilhas, calcula Fourier e a coerência com 999 séries substitutas, gera gráficos e tabelas e verifica os resultados. Também é possível abrir `Executar tudo.cmd`, após preparar o ambiente.

Bases mensais já existentes em `_processamento` são reutilizadas. Para refazer também a extração das efemérides:

```cmd
python "Códigos de análise\executar_analises.py" --etapas todas --processos 2 --sem-tiff --reextrair-efemerides
```

## 4. Opção B — execução individual, código por código

Executar na ordem abaixo. Aguardar o término de cada comando e o retorno do prompt antes do próximo.

### 4.1. Preparar as séries e as planilhas

```cmd
python "Códigos de análise\preparacao_dados.py"
```

Lê as séries solares, confere a SRA, extrai as efemérides, transforma as coordenadas para o referencial equatorial solar e calcula as nove grandezas planares. Aplica os filtros e as agregações temporais. Grava três CSV e três XLSX em `Séries do movimento planar`.

Para ignorar as bases mensais em cache e reextrair:

```cmd
python "Códigos de análise\preparacao_dados.py" --reextrair-efemerides
```

Se os três CSV e as três planilhas dessa pasta já estiverem disponíveis, esta etapa pode ser omitida. Para testar a reprodução desde os dados de origem, executá-la.

### 4.2. Calcular e exportar Fourier

```cmd
python "Códigos de análise\analise_fourier.py" --sem-tiff
```

Lê os três CSV planares e grava em `Saídas\Análise de Fourier planar` os espectros de potência e amplitude por intervalo e família: 12 gráficos em PDF e PNG e a tabela com até 20 periodicidades por grandeza, em CSV e XLSX. Não repete Fourier das séries solares.

### 4.3. Calcular e exportar a coerência wavelet

```cmd
python "Códigos de análise\analise_wavelet.py" --processos 2 --sem-tiff
```

Calcula nove pares por intervalo, com 999 séries solares substitutas por par. Grava as matrizes em `_processamento\numericos` e exporta 27 mapas individuais em PDF e PNG, além do resumo por banda em CSV e XLSX, para `Saídas\Análise de coerência wavelet`.

Esta etapa e a extração das efemérides podem demorar. Se houver falta de memória, repetir o comando com `--processos 1`. O número de séries substitutas permanece 999.

### 4.4. Verificar os resultados

```cmd
python "Códigos de análise\executar_analises.py" --etapas validar --sem-tiff
```

Confere o referencial, as amostragens, as tabelas, as 117 combinações de grandeza e banda e a presença dos gráficos. Quando as matrizes calculadas estiverem disponíveis, também compara o resumo com essas matrizes.

`configuracao.py` é importado pelos demais códigos; não deve ser executado separadamente. Se qualquer comando apresentar erro, interromper a sequência e conferir a mensagem antes de continuar.

## 5. Reexportar resultados sem repetir as simulações

Depois de concluir a coerência, mantendo `_processamento\numericos`:

```cmd
python "Códigos de análise\executar_analises.py" --etapas saidas validar --sem-tiff
```

Esse comando, também disponível em `Executar saídas.cmd`, atualiza os espectros, mapas e tabelas a partir das séries e matrizes já calculadas. Se as matrizes não estiverem presentes, executar primeiro a etapa 4.3.

## 6. Gerar imagens em alta resolução (TIFF)

Para gerar também imagens TIFF sem perdas, **retirar `--sem-tiff` diretamente da linha que será colada no CMD**. Não é necessário editar os arquivos Python. Os TIFFs são exportados com **1000 dpi nos espectros** e **600 dpi nos mapas wavelet**.

Exemplo para Fourier, gerando somente PDF e PNG:

```cmd
python "Códigos de análise\analise_fourier.py" --sem-tiff
```

O mesmo comando, com geração adicional de TIFF em alta resolução:

```cmd
python "Códigos de análise\analise_fourier.py"
```

Para calcular a coerência e gerar seus mapas também em TIFF:

```cmd
python "Códigos de análise\analise_wavelet.py" --processos 2
```

Se as análises já tiverem sido concluídas e as matrizes estiverem em `_processamento\numericos`, gerar os TIFFs sem repetir as 999 simulações:

```cmd
python "Códigos de análise\executar_analises.py" --etapas saidas validar
```

Os PDFs mantêm sua qualidade em ambas as opções; `--sem-tiff` controla apenas a geração dos TIFFs. Ao verificar resultados gerados somente em PDF e PNG, manter `--sem-tiff` no comando de validação.

## Método e conteúdo das tabelas

As famílias são dinâmica angular orbital (`L_z`, `tau_z`, `abs_L_z`, `abs_tau_z`) e movimento planar (`r_perp`, `a_perp`, `a_r`, `abs_a_r`, `j_perp`). Os módulos são calculados antes dos filtros e das médias; o arranque planar é o módulo da derivada do vetor aceleração. As unidades constam nas planilhas.

As séries orbitais são obtidas de DE440/DE441 em referencial equatorial solar fixo, com derivadas da velocidade por cinco pontos e amostras adicionais nas extremidades. A filtragem usa Butterworth de ordem 6 e fase zero, com cortes de 2 e 20 anos, antes das respectivas agregações. Fourier utiliza tendência linear removida e janela de Hann; a amplitude RMS é a raiz da potência. A coerência utiliza Morlet complexa, frequência adimensional 6, passo de 1/12 de oitava, órbita fixa e randomização das fases da série solar, com semente 20261105.

| Intervalo | Bandas wavelet em anos |
|---|---|
| SOM | 2–4; 9–13; 18–24; 70–100 |
| SRA | 9–13; 18–24; 70–100; 170–230; 800–1200 |
| SRD | 70–100; 170–230; 800–1200; 1800–2600 |

O resumo reúne coerência média, p da média da banda, média dos p locais, porcentagem significativa, fase circular e defasagem para a banda válida e para suas áreas significativas. O p da média da banda e a média dos p locais têm significados distintos. Excluem-se as células afetadas pelo cone de influência e pelas margens adotadas. Fase positiva corresponde à antecedência orbital; a defasagem não estabelece um atraso causal único. Os valores de p não têm correção por comparações múltiplas.

ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), foram utilizados no desenvolvimento e na revisão das rotinas. A concepção, as decisões metodológicas e a responsabilidade pelos resultados são do autor.
