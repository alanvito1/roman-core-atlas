# Ferramentas existentes a reutilizar

Ver o que cada uma resolve antes de escrever código novo. (Links para a documentação oficial; confira versões antes de fixar dependências.)

| Necessidade | Ferramenta | Observação |
|---|---|---|
| Leitura de imagens, WCS, tabelas | [astropy](https://www.astropy.org) | base de tudo |
| Detecção clássica | [photutils](https://photutils.readthedocs.io) (DAOStarFinder, segmentação, PSF photometry), [SEP](https://sep.readthedocs.io) (SExtractor em Python) | baseline rápido |
| Pipeline oficial do Roman | [romancal](https://github.com/spacetelescope/romancal) | calibração e drizzle (reaproveita código do JWST) |
| PSF do Roman | STPSF ([docs](https://roman-docs.stsci.edu/simulation-tools-handbook-home/stpsf-for-roman)), [PSFSim](https://arxiv.org/abs/2609.28821) | necessário p/ fotometria em campo lotado |
| Fotometria lotada (em desenvolvimento) | ferramenta do programa liderado por E. Schlafly (STScI) | [descrição](https://science.nasa.gov/mission/roman-space-telescope/a-next-generation-crowded-field-stellar-photometry-tool-for-roman/); acompanhar |
| Transientes em campo lotado | [Dazzle](https://arxiv.org/abs/2412.06905) | imagem-diferença p/ Roman |
| Deep learning para detecção/deblending | [DeepDISC](https://arxiv.org/abs/2610.10986), [Astro-RetinaNet](https://arxiv.org/abs/2603.00473) | adaptar ao bulbo/centro |
| Catálogos externos | [astroquery](https://astroquery.readthedocs.io) (Gaia, SIMBAD, VizieR, MAST) | cruzamento por posição |
| Visualização web | Aladin Lite / HiPS; ideias em [Pixel Clarity](https://arxiv.org/abs/2612.13605) | base do localizador |

## Foco do projeto (o que ainda não existe)
Um fluxo ponta a ponta **específico do Centro Galáctico**: detecção em campo extremamente lotado + extinção/poeira + cruzamento multi-comprimento de onda + localizador pesquisável.
