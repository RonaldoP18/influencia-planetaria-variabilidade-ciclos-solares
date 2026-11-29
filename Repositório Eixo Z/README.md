# Movimento axial do Sol e atividade solar

Dados, códigos e resultados da dissertação **Uma investigação sobre a influência planetária na variabilidade dos ciclos solares**, de **Ronaldo Coelho Pereira**, Programa de Pós-Graduação em Engenharia Aeroespacial, Universidade Federal do Rio Grande do Norte (PPGEA/UFRN).

**Orientador:** Prof. Dr. José Henrique Fernandez.  
**Coorientador:** Prof. Dr. Filipe Emanuel Vieira Taveiros.

## Organização

```text
Repositório Eixo Z/
├── Códigos de análise/          seis módulos Python e requirements.txt
├── Conjunto de Dados/          séries solares e fontes
├── Séries do movimento axial/  séries alinhadas em CSV e XLSX
├── Saídas/                     gráficos e tabelas de análise
├── Executar tudo.cmd
└── Executar saídas.cmd
```

Os caminhos são relativos à localização dos códigos. Não é necessário alterá-los ao transferir a pasta para outro computador. Os resultados são gravados dentro da pasta do repositório.

Para começar do zero, bastam `Códigos de análise` e `Conjunto de Dados`, com as entradas abaixo. As pastas `Séries do movimento axial`, `Saídas` e `_processamento` são criadas automaticamente durante a execução. `_processamento` contém intermediários locais, é ignorada pelo Git e não integra o pacote distribuído.

## Entradas obrigatórias

Conferir em `Conjunto de Dados`:

| Arquivo | Uso |
|---|---|
| `SOM e Ciclos.xlsx` | Número total mensal de manchas e limites dos ciclos, 1750–2026 |
| `SRA.xlsx` | Reconstrução anual completa, 997 AEC–1899 EC |
| `SRD.xlsx` | Reconstrução decadal, centros de década −6755 a 1885 |
| `SHD.xlsx` | Números hemisféricos mensais e alisados, 1950–2026 |
| `SHE.xlsx` | Registro hemisférico estendido, 1874–2020 |
| `Segmentos originais SRA.csv` | Valores de origem da SRA, usados para refazer e conferir o preenchimento de sete anos por PCHIP |

Para a extração a partir das efemérides, também são obrigatórios:

- `de440.bsp`
- `de441_part-1.bsp`
- `de441_part-2.bsp`

Os BSP não acompanham o ZIP. Baixar os três arquivos pelos links de [Conjunto de Dados/README.md](Conjunto%20de%20Dados/README.md) e colocá-los em `Conjunto de Dados`. Se estiverem em outra pasta, indicar sua localização por `EIXO_Z_EFEMERIDES_DIR`, conforme a seção Localização dos dados.

`SRA Sem Interpolação.xlsx` documenta os registros de origem. `SAM.txt` contém áreas de manchas; esses dois arquivos não são lidos pelas rotinas de cálculo do eixo Z. As fontes e os links de todas as séries constam no README dos dados.

## Preparação e execução por etapas no Windows

Extrair o ZIP. No Explorador de Arquivos, abrir a pasta que contém `Códigos de análise` e `Conjunto de Dados`, digitar `cmd` na barra de endereços e pressionar Enter. Utilizar Python 3.13 de 64 bits, com o comando `python` disponível no terminal.

Executar **um comando por vez**, aguardando sua conclusão antes de passar ao próximo. Os comandos abaixo são para o CMD.

**1. Conferir o Python:**

```cmd
python --version
```

**2. Criar o ambiente:**

```cmd
python -m venv .venv
```

**3. Ativar o ambiente:**

```cmd
call ".venv\Scripts\activate.bat"
```

**4. Instalar as dependências:**

```cmd
python -m pip install -r "Códigos de análise\requirements.txt"
```

A criação do ambiente e a instalação são feitas uma vez. Ao abrir outro CMD, reativar o ambiente com o comando do passo 3.

As rotinas são chamadas por `executar_analises.py --etapas`. Os demais arquivos Python são módulos importados por esse coordenador.

**5. Extrair, filtrar e alinhar as séries:**

```cmd
python "Códigos de análise\executar_analises.py" --etapas preparar
```

Esse passo requer os três BSP e os seis arquivos solares listados acima. O CSV de segmentos é usado para refazer a interpolação PCHIP e conferir sua igualdade com `SRA.xlsx`.

**6. Exportar as planilhas axiais:**

```cmd
python "Códigos de análise\executar_analises.py" --etapas planilhas
```

Grava CSV e XLSX em `Séries do movimento axial`.

**7. Calcular Fourier:**

```cmd
python "Códigos de análise\executar_analises.py" --etapas fourier
```

Calcula espectros e periodicidades. Os gráficos são exportados no passo 10.

**8. Calcular a concordância hemisférica:**

```cmd
python "Códigos de análise\executar_analises.py" --etapas concordancia
```

Utiliza 999 séries substitutas e grava a tabela em `Saídas/Concordância hemisférica`.

**9. Calcular a coerência wavelet:**

```cmd
python "Códigos de análise\executar_analises.py" --etapas wavelet --processos 2
```

Calcula os 24 pares com 999 séries substitutas por par. Aguardar a conclusão dos três intervalos: SOM, SRA e SRD.

**10. Exportar gráficos e tabelas:**

```cmd
python "Códigos de análise\executar_analises.py" --etapas saidas --sem-tiff
```

Atualiza as pastas de Fourier e wavelet em `Saídas`. As imagens são exportadas em PDF e PNG. Retirar `--sem-tiff` para gerar também TIFF: 600 dpi nos mapas e 1000 dpi nos espectros. O código mantém essa opção de exportação.

**11. Verificar os resultados:**

```cmd
python "Códigos de análise\executar_analises.py" --etapas validar --sem-tiff
```

A verificação aparece no terminal. Confere as séries, tabelas e arquivos gráficos; após o cálculo wavelet, também compara as matrizes e suas estatísticas com a tabela em `Saídas`.

Se ocorrer erro, interromper a sequência e conferir a mensagem antes de continuar. Em caso de `FileNotFoundError`, verificar o nome e a presença do arquivo no caminho indicado. Se faltar `Segmentos originais SRA.csv`, copiá-lo de `Conjunto de Dados` do ZIP para a mesma pasta na instalação de teste e repetir o passo 5.

## Execução completa

Após a instalação e a obtenção dos BSP, executar todas as etapas com:

```cmd
python "Códigos de análise\executar_analises.py" --etapas todas --sem-tiff
```

`Executar tudo.cmd` percorre as mesmas etapas e também exporta TIFF. `Executar saídas.cmd` refaz os gráficos depois de concluída a etapa `wavelet`, também com exportação TIFF.

## Análises com as séries axiais distribuídas

Se `Séries do movimento axial` foi extraída do ZIP, é possível recalcular as análises sem baixar os BSP: concluir os passos 1–4 e executar os passos 7–11, um por vez. Os dados solares continuam sendo necessários para a concordância hemisférica.

Para apenas consultar os resultados, abrir `Saídas`. Para conferir os arquivos distribuídos sem recalcular as análises, executar o comando do passo 11. A verificação das matrizes é realizada quando elas já tiverem sido calculadas localmente.

## Localização dos dados

As entradas são procuradas em `Conjunto de Dados`. Para usar outras pastas, definir no mesmo CMD antes da execução:

```cmd
set "EIXO_Z_DADOS_DIR=D:\Dados solares"
set "EIXO_Z_EFEMERIDES_DIR=E:\Efemerides"
```

Substituir os exemplos pelos caminhos reais. Se os BSP estiverem junto dos dados solares, basta definir `EIXO_Z_DADOS_DIR`. As saídas continuam na pasta do repositório.

Para repetir a extração sem reutilizar as bases orbitais locais, usar `--etapas preparar --reextrair-efemerides`. Depois de alterar entradas ou parâmetros, renomear ou remover a pasta local `_processamento` antes de repetir as etapas dependentes.

## Métodos

- **Referencial:** equatorial solar fixo, com origem no baricentro; eixo norte definido por ascensão reta 286,13° e declinação 63,87°. Posição e velocidade vêm das DE440/DE441; aceleração e arranque são derivados da velocidade por diferenças centradas em cinco pontos, com passo diário de 86 400 s.
- **Agregação e filtros:** os módulos são calculados diariamente antes das médias. A SOM utiliza médias mensais. Na SRA aplica-se Butterworth de ordem 6, em fase zero, com corte de 2 anos na base mensal e médias anuais. Na SRD acrescenta-se corte de 20 anos na base anual e médias decadais. A filtragem usa contexto real das efemérides além das extremidades solares: 1700–2076 na base moderna e −12260–7389 na base longa.
- **Fourier:** remoção de tendência linear, janela de Hann e periodograma unilateral com `scaling="spectrum"`. A amplitude espectral RMS é a raiz da potência espectral. As tabelas distinguem valores brutos, normalização pelo pico e fração da potência total; apresentam até 20 máximos locais por série, sem teste de significância dos picos.
- **Wavelet:** Morlet complexa, frequência adimensional 6 e passo de 1/12 de oitava. As duas séries são destendenciadas e padronizadas. A significância usa 999 substitutas solares por randomização de fases de Fourier, com a série orbital fixa. O teste local e o da média da banda são distintos, sem correção por comparações múltiplas. As estatísticas excluem o cone de influência e as margens adicionais definidas para cada intervalo.
- **Fase:** `W_orbital × conjugado(W_solar)`; fase positiva indica antecedência orbital, módulo um período. Fase média circular, concentração e defasagem são calculadas para a banda válida e suas áreas significativas. Essas medidas não determinam um atraso causal único.
- **Concordância hemisférica:** comparação simultânea entre `sgn(N−S)` e `sgn(−z)`, com `N≠S` e `z≠0`, nos cortes `N+S>0` e `N+S≥10`. O teste unilateral utiliza 999 substitutas obtidas pela randomização das fases de Fourier da diferença `N−S`.

## Resultados

`Saídas` contém 44 gráficos em PDF e PNG: 8 espectros solares, 12 espectros axiais e 24 mapas individuais de coerência. As tabelas são fornecidas em CSV e XLSX. Os códigos também geram TIFF sem perdas, com 600 dpi nos mapas e 1000 dpi nos espectros; esses TIFF não integram os resultados distribuídos. Usar `--sem-tiff` para exportar apenas PDF e PNG e para verificar os arquivos distribuídos.

O resumo wavelet apresenta 88 combinações de grandeza e banda, com coerência média, p da média, porcentagem da área significativa, fase e defasagem. A concordância hemisférica tem tabela própria. As colunas técnicas, como `z_Rsun`, `abs_az_m_s2`, `coherence` e `p_local`, mantêm seus identificadores; as unidades estão descritas nas planilhas.

Para conferir os arquivos distribuídos, executar `python "Códigos de análise\executar_analises.py" --etapas validar --sem-tiff`. A verificação confere rotação, cadências, amostras, tabelas e arquivos gráficos. Após recalcular `wavelet`, também compara suas matrizes e estatísticas com a tabela pública em `Saídas`. O resultado da verificação é exibido no terminal.

## Uso de IA

ChatGPT e Codex, da OpenAI (GPT-6.1 Sol), foram utilizados no desenvolvimento e na revisão das rotinas. A concepção, as decisões metodológicas e a responsabilidade pelos resultados são do autor.
