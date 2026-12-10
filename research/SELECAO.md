# Seleção de artigos (últimos 90 dias, arXiv)

Gerado a partir de [papers.csv](papers.csv) (`scripts/fetch_papers.py`). Coleta total: 190 artigos, ~800 MB de PDFs; abaixo só os que importam ao projeto.

> **Aviso honesto:** a prova da hipótese de Riemann citada acima é uma formalização em Lean divulgada em 20/11/2026, ainda sem revisão por pares e contestada por ao menos um autor. Ela **não tem aplicação direta** ao mapeamento do Centro Galáctico. A matemática útil aqui é estatística/ML (inferência bayesiana, deblending, topologia de dados), não teoria dos números.


## A. Dados de referência para cruzar com o Roman (catálogos, cinemática, outros comprimentos de onda)

| arXiv | PDF (MB) | Título | Por que |
|---|---:|---|---|
| [2612.00156](https://arxiv.org/abs/2612.00156v1) | 4.19 | The Deep Euclid Bulge Survey: 150 million stars, the IMF across the bulge, and the discovery of wide binaries | Catálogo de 150 M de estrelas do bulbo (Euclid): validação cruzada de contagens e IMF |
| [2611.24110](https://arxiv.org/abs/2611.24110v2) | 2.07 | Multi-epoch imaging observations of the Galactic Center with NIRCam and MIRI | Imagens NIRCam/MIRI multi-época do Centro Galáctico: comparar morfologia e variabilidade |
| [2611.26961](https://arxiv.org/abs/2611.26961v1) | 29.58 | High-precision proper motions toward the Galactic bulge Baade's window from a decade of DECam observations | Movimentos próprios no bulbo (Baade's window, ~10 anos HST): cinemática de referência |
| [2611.40357](https://arxiv.org/abs/2611.40357v1) | 13.35 | The Chandra Legacy Survey of the Central 4$^\circ$ $\times$ 6$^\circ$ around Sgr A*. I. WavLEX Source Detectio | Levantamento Chandra 4°×6° em torno de Sgr A*: contrapartidas de raios X |
| [2611.37794](https://arxiv.org/abs/2611.37794v1) | 3.14 | The Pristine Inner Galaxy Survey (PIGS) XII: Photometric data release and follow-up strategy for 4MOST | Pristine Inner Galaxy Survey: fotometria e metalicidade do bulbo interno |
| [2611.17410](https://arxiv.org/abs/2611.17410v1) | 2.08 | Astrometric microlensing by isolated black holes in the Roman Galactic Bulge Time Domain Survey | Microlentes astrométricas no levantamento do bulbo do Roman (GBTDS) |
| [2609.28821](https://arxiv.org/abs/2609.28821v1) | 12.57 | PSFSim: PhySics First Simulations for the Point Spread Function of the Roman Space Telescope | PSFSim: PSF do Roman (essencial para fotometria em campo lotado) |

## B. Métodos de detecção/ML para campos lotados (o que adaptar ao Centro Galáctico)

| arXiv | PDF (MB) | Título | Por que |
|---|---:|---|---|
| [2610.10986](https://arxiv.org/abs/2610.10986v1) | 36.92 | DeepDISC on LSST Data Preview 1: Scene-Level Detection, Deblending, and Star/Galaxy Classification in the ECDF | DeepDISC: detecção, deblending e classificação em um passo (LSST); modelo base |
| [2611.31204](https://arxiv.org/abs/2611.31204v1) | 14.29 | JAISP: A Joint Rubin-Euclid Foundation Model for Cross-Instrument Source Detection and Astrometry | JAISP: modelo de fundação Rubin+Euclid para detecção entre instrumentos |
| [2610.02613](https://arxiv.org/abs/2610.02613v1) | 17.9 | Do Astronomical Foundation Models Know When They Will Fail? | Modelos de fundação astronômicos sabem quando falham? (calibração de confiança) |
| [2610.29868](https://arxiv.org/abs/2610.29868v1) | 26.03 | Evaluating Zero-Shot Anomaly Detection for Identifying Unusual Galaxy Morphologies in CEERS and NGDEEP | Detecção de anomalias zero-shot (morfologias incomuns) — base para 'o que há de estranho no centro' |
| [2612.04300](https://arxiv.org/abs/2612.04300v1) | 1.39 | BinML: Detectability-Conditioned Anomaly Triage for Synthetic Roman-like Partial Light Curves | BinML: triagem de anomalias em curvas de luz estilo Roman |
| [2611.26057](https://arxiv.org/abs/2611.26057v1) | 2.96 | SlotFlow-GB: A Neural Framework for Trans-Dimensional Inference of Overlapping Galactic Binaries | SlotFlow-GB: inferência trans-dimensional de sinais sobrepostos (ideia para fontes misturadas) |
| [2609.38326](https://arxiv.org/abs/2609.38326v1) | 9.74 | Learning Gaia: A Generative Model Trained on the Gaia Data Release 3 Source Catalog | Modelo generativo treinado no catálogo Gaia DR3 |
| [2611.31088](https://arxiv.org/abs/2611.31088v1) | 2.58 | MAASAI: A Tool-Augmented Multi-Agent System for Astronomical Data Analysis | MAASAI: sistema multiagente para análise de dados astronômicos |

## C. Ferramentas e visualização

| arXiv | PDF (MB) | Título | Por que |
|---|---:|---|---|
| [2612.13605](https://arxiv.org/abs/2612.13605v1) | 8.15 | Pixel Clarity: Exploring, Coloring and Sharing Large Astronomical Images in the Cloud, Shown with Nancy Grace  | Pixel Clarity: exploração/colorização/compartilhamento de imagens astronômicas gigantes na nuvem (usa imagens do Roman) |
| [2611.24937](https://arxiv.org/abs/2611.24937v1) | 0.95 | LEMUR: A Searchable Web Archive of Deep Chandra Images of Galaxies and Galaxy Clusters | LEMUR: arquivo web pesquisável (exemplo de portal de imagens) |

## D. Matemática: o que realmente é aplicável (e contexto sobre Riemann)

| arXiv | PDF (MB) | Título | Por que |
|---|---:|---|---|
| [2609.36092](https://arxiv.org/abs/2609.36092v2) | 1.4 | Constraining reionization with persistent homology: a novel summary statistic for wide-field Lyman-$α$ emitter | Homologia persistente como estatística de resumo em campos amplos: candidata a descrever estrutura/filamentos |
| [2612.01141](https://arxiv.org/abs/2612.01141v1) | 2.54 | LAIF: Autoresearch for the Rest of Us. A Framework for Open Computational Problems, with its Results of Octobe | LAIF: framework de 'autoresearch' para problemas computacionais abertos (fluxo de trabalho) |
| [2610.40382](https://arxiv.org/abs/2610.40382v1) | 2.19 | Beyond Selected Breakthroughs: Evaluating Language Models on Randomly Sampled Mathematical Conjectures | Avaliação de LLMs em problemas de matemática amostrados ao acaso (calibra expectativas sobre 'IA resolve tudo') |
| [2612.09198](https://arxiv.org/abs/2612.09198v1) | 0.8 | The Alpöge-Claude proof of the Riemann hypothesis | Prova Alpöge-Claude da hipótese de Riemann (Lean): contexto |
| [2612.08225](https://arxiv.org/abs/2612.08225v1) | 0.46 | The Riemann Proof Atlas: organising a distributed human audit of a Lean 4 development that targets Mathlib's R | Riemann Proof Atlas: auditoria humana distribuída da prova em Lean |
| [2611.37492](https://arxiv.org/abs/2611.37492v1) | 0.48 | Does a Trivially True Predicate Invalidate a Kernel-Checked Proof? An Independent Build and Dependency Audit o | Auditoria independente da prova (objeção sobre predicado trivialmente verdadeiro) |

**Total dos selecionados: 196 MB** (23 artigos). Fora da janela, mas essencial: [Astro-RetinaNet, arXiv:2603.00473](https://arxiv.org/abs/2603.00473) (detector para estrelas misturadas, bulbo galáctico).
