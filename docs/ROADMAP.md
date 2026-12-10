# Roadmap

- [x] Baixar imagens públicas do Centro Galáctico (`scripts/download_images.py`)
- [x] Coletar e selecionar literatura recente (`research/`)
- [x] Baseline: detecção com photutils no mosaico e nos recortes (`docs/BASELINE.md`)
- [x] Completude por injeção-recuperação e controle Poisson (`docs/ANALISE.md`)
- [x] Baixar Gaia DR3 da região (`scripts/fetch_gaia.py`)
- [ ] Plate solve: **falhou** no JPG de 3″/px (3 tentativas, ver `docs/VALIDACAO.md`); tentar a versão 12,5% (290 MB) ou FITS do MAST
- [ ] Pureza e validação contra Gaia/HST (depende do plate solve; 6 tentativas falharam, ver docs/VALIDACAO.md)
- [ ] Validar a teia de poeira contra Herschel Hi-GAL / mapas de extinção
- [x] Buscador de anomalias planetárias por microlente (protótipo, curvas sintéticas)
- [ ] Refinar candidatos com lente binária real (MulensModel) e testar em dados reais do GBTDS
- [x] Georreferenciar: resolvido com os catálogos L4 do MAST (ra/dec nativos); astrometria vs Gaia validada em 1 skycell (42σ, ~30 mas)
- [ ] Baixar catálogos dos demais skycells/filtros (~12 MB cada) e montar o catálogo do Centro Galáctico
- [ ] Catálogo v0 (Parquet + CSV) com ID, posição, fluxo, incerteza, flags
- [ ] Cruzamento com Gaia/SIMBAD/VizieR e lista de fontes sem contrapartida
- [ ] Localizador web (busca por coordenada/nome, sobreposição do catálogo)
- [ ] Detector de deep learning para campo lotado, comparado ao baseline
- [ ] Triagem de anomalias e validação humana
- [ ] Trocar JPG/PNG por dados FITS/ASDF do MAST quando publicados
