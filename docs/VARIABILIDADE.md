# Variabilidade nos dados reais do GBTDS inicial (F146) — resultado: limite dos catálogos públicos

Script: `scripts/variability_f146.py` (usa `scripts/fetch_mast_cats.py --filters F146 --skycell-regex "267m27x51y29_"`; 15 épocas × 1 skycell, 132 MB de catálogos L4). **Não é detecção de planetas**: com 3 blocos de 5 épocas (15/set, 29/set, 30/set; cadência de 20–47 min) não dá para ver eventos de microlente (dias a semanas) nem as anomalias planetárias (horas, mas precisam de curva densa).

## O que se encontrou
1. **O `psf_flux` por época do catálogo público não é fotometricamente estável.** Em cada noite o rms fracionário intra-noite é 3–5% (mediana 0,037 em 29/set e 0,052 em 30/set) contra erro formal de 0,2–0,4%: χ² reduzido ≈ 300 já numa hora. Em 15/set o rms mediano é ~26% (esse bloco foi descartado). A razão de fluxos entre noites **depende do brilho** (de 0,72 nas fracas a 0,32 nas mais brilhantes), então nenhum ponto-zero global resolve.
   → Uma busca por χ² contra o erro formal (primeira versão do script) dá 27 "candidatas" e 630 estrelas com z>3, todas dominadas por sistemática; descartada.
2. **Teste usado no lugar:** excesso de rms por noite sobre a mediana do bin de brilho (z robusto), exigindo que a estrela se destaque (z>5) **nas duas noites**.
   - Spearman entre os z das duas noites: **0,35** (n=9.454). Há 136 estrelas com z>5 nas duas noites, contra ~11 esperadas se fossem independentes: existe um excesso persistente real de escatter por estrela.
   - Mas ele é **explicado em boa parte por sistemática**: essas estrelas têm vizinha mais próxima a 0,38″ (mediana) contra 0,71″ no resto, são mais brilhantes (AB 17,0 vs 18,1) e 66% estão marcadas `is_extended` contra 42% (blends/saturação), sem concentração em posição do skycell.
   - Removendo vizinha <0,4″ e extensas, sobram **19 candidatas** (`outputs/f146/persistent_scatter.csv`, figura `docs/img/variables_f146.png`). **Não são variáveis confirmadas**: o excesso residual pode ser sistemático (PSF/dithering) que o catálogo não modela.

## Como fazer de verdade
- Baixar os `*_cal.asdf` L2 (ou o `coadd` por época) e refazer fotometria PSF **forçada** com PSF por época nas posições do catálogo (ex.: `photutils.psf`), ou usar as curvas de luz L3 do Roman SSC/IPAC quando publicadas (o MAST descreve produtos de microlente do GBTDS gerados no IPAC).
- Para planetas: curva densa de eventos (GBTDS completo, cadência de 12 min) + ajuste com MulensModel/pyLIMA/VBBinaryLensing, ainda não instalados aqui.
- Validar candidatas contra variáveis conhecidas (OGLE/VVV/Gaia DR3 variability), que não consultei (VizieR/SIMBAD inacessíveis do ambiente).
