# Fontes de comparação e validação

## Do que sabemos sobre as imagens
Da [página da NASA](https://science.nasa.gov/asset/roman/galactic-center/): centro **RA 17:45:40,04, Dec −29:00:28,1** (Sgr A*), campo **3,42° × 3,35°** (~1.600 anos-luz), filtros F062/F106/F158/F184/F213, proposta 1054 (T. Barclay), observações 7–8, 12, 19–20/out/2026. O `galactic-center_mosaic_…jpg` baixado (3617×4000) é a versão de 25 MB do mosaico completo. **Não há WCS** nas imagens públicas: primeiro passo para validar é um *plate solve* contra Gaia usando centro+escala acima.

## Catálogos e levantamentos para cruzar
Verificados (aparecem na literatura recente coletada em `research/`):
- **Euclid Deep Bulge Survey**, 150 M de estrelas ([arXiv:2612.00156](https://arxiv.org/abs/2612.00156)): contagens e IMF no bulbo.
- **Chandra Legacy Survey** 4°×6° em torno de Sgr A* ([arXiv:2611.40357](https://arxiv.org/abs/2611.40357)): contrapartidas de raios X.
- **JWST NIRCam/MIRI multi-época** do Centro Galáctico ([arXiv:2611.24110](https://arxiv.org/abs/2611.24110)): morfologia/variabilidade.
- **HST, movimentos próprios em Baade's window** ([arXiv:2611.26961](https://arxiv.org/abs/2611.26961)): cinemática de referência.
- **PIGS** ([arXiv:2611.37794](https://arxiv.org/abs/2611.37794)): fotometria/metalicidade do bulbo interno.
- **Gaia DR3/DR4** (microlentes: [arXiv:2612.04044](https://arxiv.org/abs/2612.04044)).

Conhecidos por mim, mas **não verificados nesta sessão** (confirme o acesso): VVV/VVVX (VISTA, IR do bulbo), GALACTICNUCLEUS (HAWK-I, núcleo), 2MASS, Spitzer GLIMPSE, Herschel Hi-GAL (mapas de coluna de poeira: ideal para validar a "teia de poeira"), MeerKAT (rádio).
**Acesso:** a consulta de teste ao arquivo Gaia (via astroquery) deu *timeout* aqui e a busca de catálogos no VizieR falhou; falta repetir.

## Como cada análise seria validada
| Análise | Validação independente |
|---|---|
| Detecção/completude | Gaia (estrelas brilhantes), HST/JWST (mesma área, mais profundo) |
| Distâncias/agrupamento | mesmos catálogos, mesma máscara de completude |
| Teia de poeira | Hi-GAL / mapas de extinção (A_K) |
| Planetas (microlente) | MOA/OGLE/KMTNet, eventos de campo comum com o GBTDS |

## O Lean se aplicaria?
**Quase nada.** Lean verifica provas matemáticas, não dados nem código científico. Onde caberia: formalizar lemas estatísticos puros (ex.: não-viés do estimador de Landy-Szalay) — trabalho enorme e benefício pequeno aqui. A "validação" que importa neste projeto é empírica: **testes automatizados** (`pytest tests`), **injeção-recuperação**, **controles sintéticos** e **cruzamento com catálogos independentes**. O mérito dos episódios recentes com Lean (prova de Riemann) é o hábito de *auditoria independente e reprodutível*, que dá para copiar sem Lean.
