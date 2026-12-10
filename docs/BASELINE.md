# Baseline de detecção (photutils) — resultados

`python scripts/baseline_detect.py --all` · imagens públicas **renderizadas** (8 bits, com stretch): contagens são do render, não fotometria científica.

| Imagem | Pixels | Fontes | Fontes/Mpx |
|---|---|---:|---:|
| HerbigHaro | 1716×966 | 1.303 | 786 |
| planetary_nebula1 | 1520×856 | 2.576 | 1.980 |
| planetary_nebula2 | 671×378 | 425 | 1.676 |
| star-forming_region2 | 3404×1914 | 11.075 | 1.700 |
| star-forming_region3 | 2690×1515 | 6.704 | 1.645 |
| **GalaxyCenter (mosaico)** | 8550×4812 | **56.662** | 1.377 |

O mosaico público tem ~300 M de estrelas segundo a NASA, então o render de 8550×4812 px resolve só uma fração (~0,02%): a imagem de 41 Mpx não tem pixels para isso. Dados nativos (MAST) são indispensáveis.

## O que aprendemos
1. DAOStarFinder com FWHM fixo (3 px) pega as estrelas fracas e **perde as brilhantes** (saturadas, com espículas). Solução: 4 escalas (3/6/12/24 px) + passada por segmentação em limiar alto (`bright_segment`).
2. O núcleo de nebulosas brilhantes é dividido em segmentos falsos; falta classificar fonte pontual × extensa.
3. **Não medimos completude nem pureza** ainda (precisa de estrelas sintéticas injetadas e/ou verdade de terreno, ex. HST/Gaia).

# Buscador de planetas (microlente)

Planetas no bulbo são achados por **microlente** em curvas de luz (GBTDS do Roman), não em imagens estáticas. `scripts/planet_search.py` ajusta lente simples (PSPL) e varre os resíduos por anomalias curtas.

Teste com curvas sintéticas (15 min de cadência, ruído 0,6%, anomalia *de brinquedo* gaussiana):

| Amplitude da anomalia (% do fluxo da fonte) | Recuperadas |
|---:|---:|
| 0,5% | 0/20 |
| 1% | 3/20 |
| 2% | 10/20 |
| 5% | 20/20 |
| 20% | 20/20 |

Falsos alarmes em curvas sem planeta: 0/60. **Limites:** anomalia não é uma lente binária real, ruído é branco e otimista, sem gaps nem sistemática. Candidatos reais exigem ajuste com MulensModel/pyLIMA/VBBinaryLensing.
