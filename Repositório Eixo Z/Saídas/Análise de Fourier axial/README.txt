Periodogramas unilaterais de todo o registro; remoção de tendência linear e janela de Hann.
Escalonamento spectrum do scipy.signal.periodogram: potência espectral, não densidade espectral de potência.
A potência bruta tem unidade igual ao quadrado da unidade de entrada. A amplitude RMS bruta é a raiz quadrada dessa potência, não a amplitude de pico de uma senoide.
A potência normalizada é dividida pelo máximo no intervalo apresentado; a amplitude normalizada é sua raiz quadrada.
A fração da potência total usa a soma dos bins de frequência positiva, sendo diferente da potência normalizada pelo pico.
Até 20 máximos locais por série, ordenados pela potência bruta e separados em pelo menos 3% no período.
Não se atribui significância estatística aos picos de Fourier. As tabelas são exploratórias.
Fontes e unidades estão documentadas no README.md e em Conjunto de Dados/README.md.