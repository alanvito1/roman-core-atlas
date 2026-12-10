# Roman Core Atlas

> Mapa aberto e colaborativo do **centro da Via Láctea** a partir das primeiras imagens do **Nancy Grace Roman Space Telescope** (NASA, 7/12/2026): detecção de fontes, catalogação, cruzamento com Gaia/SIMBAD/Chandra/Euclid e um localizador de objetos.

*English: an open, community-driven atlas of the Galactic Center built on the first-light images of NASA's Roman Space Telescope: source detection, cataloging, cross-matching with Gaia/SIMBAD/Chandra/Euclid, and an object locator.*

**Status:** em fase inicial (pré-lançamento). Contribuições serão bem-vindas depois da abertura pública.

## Por que
O mosaico do Centro Galáctico (28 campos, ~300 milhões de estrelas, 8550×4812 px na versão pública) é inédito. A região é extremamente lotada: estrelas se sobrepõem, há poeira e nebulosas. Detectar e catalogar bem essas fontes é um problema aberto, e ainda não há ferramenta oficial do Roman para isso (o projeto Roman diz que não planeja criar novas ferramentas de análise e conta com o ecossistema Python existente).

## Princípio: não reinventar a roda
Em vez de escrever tudo do zero, o projeto **integra** ferramentas existentes e **foca no Centro Galáctico**. Veja [docs/TOOLS.md](docs/TOOLS.md).

## Roadmap
Veja [docs/ROADMAP.md](docs/ROADMAP.md). Resumo:
1. **Dados**: baixar e documentar as imagens públicas (feito; script abaixo).
2. **Detecção**: baseline clássico (photutils) já feito, ver [docs/BASELINE.md](docs/BASELINE.md) → fotometria PSF → detector de deep learning para campo lotado.
   **Planetas**: buscador de anomalias de microlente em curvas de luz (`scripts/planet_search.py`); planetas não aparecem em imagens estáticas.
3. **Catálogo**: tabela de fontes com coordenadas (WCS), fluxos e incertezas, no formato astropy/FITS/Parquet.
4. **Cruzamento**: Gaia, SIMBAD, VizieR, Chandra, Euclid; marcar fontes novas/sem contrapartida.
5. **Localizador**: visualizador web (HiPS/Aladin Lite) com busca por coordenada ou nome.
6. **Descobertas**: candidatos a anomalias (nebulosas planetárias, objetos Herbig-Haro, regiões de formação estelar) com validação.

## Começando
```bash
pip install -r requirements.txt
python scripts/download_images.py      # ~145 MB em data/galactic_center/
```
As imagens públicas são **JPG/PNG renderizados**, não dados científicos calibrados: servem para prototipar. Dados FITS/ASDF reais virão do arquivo MAST quando disponíveis.

## Análises
- [docs/ANALISE.md](docs/ANALISE.md): completude, distâncias entre estrelas (contra controle Poisson), teia de poeira, anomalias.
- [docs/VALIDACAO.md](docs/VALIDACAO.md): fontes de comparação e o papel (limitado) do Lean.
- Testes: `pytest tests`.

## Pesquisa
- [research/SELECAO.md](research/SELECAO.md): artigos dos últimos 90 dias relevantes ao projeto, com tamanho dos PDFs.
- [research/papers.csv](research/papers.csv): todos os 190 artigos coletados (`python scripts/fetch_papers.py`).

## Créditos e licença
- Código: [MIT](LICENSE).
- Imagens: **NASA/STScI** (missão Roman). Este projeto é independente e **não é afiliado nem endossado pela NASA ou pelo STScI**. As imagens não são versionadas aqui; consulte as [diretrizes de uso de mídia da NASA](https://www.nasa.gov/nasa-brand-center/images-and-media/) e a [página oficial das primeiras imagens](https://science.nasa.gov/mission/roman-space-telescope/first-images/) para o crédito correto.

## Palavras-chave
galactic center, Milky Way, Sagittarius A*, Roman Space Telescope, WFI, crowded field photometry, source detection, deblending, astronomy catalog, HiPS, astropy, photutils, open science
