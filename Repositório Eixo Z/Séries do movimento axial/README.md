# Séries do movimento axial

`Grandezas axiais SOM`, `Grandezas axiais SRA` e `Grandezas axiais SRD` são fornecidas em CSV e XLSX.

- `decimal_year`: coordenada temporal decimal; passo de 1/12, 1 ou 10 anos.
- `year_astro`: ano astronômico; `month`: mês, quando presente.
- `solar`: número de manchas (SOM/SRA) ou estimativa de grupos (SRD).
- `z_Rsun`: posição axial em raios solares.
- `vz_m_s`: velocidade axial, em m/s.
- `az_m_s2`: aceleração axial, em m/s².
- `jz_m_s3`: arranque axial, em m/s³.
- `abs_`: média filtrada dos módulos calculados diariamente; não é o módulo da média assinada.

O referencial é equatorial solar fixo, com origem no baricentro do Sistema Solar. Sinal positivo indica a direção do polo norte solar. O ano 0 corresponde a 1 AEC na SRA; a SRD conserva os centros temporais fornecidos.

As séries têm 3319, 2896 e 865 amostras. Os filtros e as margens reais das efemérides estão documentados no README principal.
