# Roadmap

- [x] Baixar imagens públicas do Centro Galáctico (`scripts/download_images.py`)
- [x] Coletar e selecionar literatura recente (`research/`)
- [x] Baseline: detecção com photutils no mosaico e nos recortes (`docs/BASELINE.md`)
- [ ] Medir completude/pureza com estrelas sintéticas injetadas e comparar com Gaia/HST
- [x] Buscador de anomalias planetárias por microlente (protótipo, curvas sintéticas)
- [ ] Refinar candidatos com lente binária real (MulensModel) e testar em dados reais do GBTDS
- [ ] Georreferenciar: obter WCS (ou ancorar com Gaia) para converter pixels em coordenadas galácticas
- [ ] Catálogo v0 (Parquet + CSV) com ID, posição, fluxo, incerteza, flags
- [ ] Cruzamento com Gaia/SIMBAD/VizieR e lista de fontes sem contrapartida
- [ ] Localizador web (busca por coordenada/nome, sobreposição do catálogo)
- [ ] Detector de deep learning para campo lotado, comparado ao baseline
- [ ] Triagem de anomalias e validação humana
- [ ] Trocar JPG/PNG por dados FITS/ASDF do MAST quando publicados
