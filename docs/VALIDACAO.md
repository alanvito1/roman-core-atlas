# Fontes de comparação e validação

## Do que sabemos sobre as imagens
Da [página da NASA](https://science.nasa.gov/asset/roman/galactic-center/): centro **RA 17:45:40,04, Dec −29:00:28,1** (Sgr A*), campo **3,42° × 3,35°** (~1.600 anos-luz), filtros F062/F106/F158/F184/F213, proposta 1054 (T. Barclay), observações 7–8, 12, 19–20/out/2026. O `galactic-center_mosaic_…jpg` baixado (3617×4000) é a versão de 25 MB do mosaico completo. **Não há WCS** nas imagens públicas: primeiro passo para validar é um *plate solve* contra Gaia usando centro+escala acima.

## Casamento com o Gaia (plate solve): **não convergiu**
Baixei o Gaia DR3 (610.633 fontes com G<17 num cone de 2,4° ao redor de Sgr A*, sem truncamento: `scripts/fetch_gaia.py`) e tentei resolver rotação, escala, espelhamento e deslocamento do mosaico JPG (`scripts/plate_solve.py`). Três tentativas, **nenhuma válida**:

| Tentativa | Detecções | Gaia | Significância (teste nulo) | Problema |
|---|---|---|---|---|
| 1 | 4.000 (ruidosas) | G<15,5 | z=4,5; 7.093 casamentos ≈ acaso | escala/deslocamento na borda da busca |
| 2 | 1.179 (alto contraste) | G<15,5 | 2,3σ | escala 3,50″/px = limite superior |
| 3 | 503 (mais brilhantes) | G<12,5 | 3,5σ (62 vs 39±7) | escala 3,11″/px ≈ limite superior |

**Causa provável:** a 3″/px (a imagem foi reduzida ~27× em relação ao original) quase só restam brilho difuso e grão; as poucas estrelas isoladas são insuficientes e a relação entre brilho no render e G do Gaia é fraca. Não gravei nenhum WCS, para não induzir erro.
### Versão 12,5% (12188×13478 px, 305 MB): também não convergiu
Baixei a versão de 12,5% (`data/galactic_center_125/`, fora do git); as estrelas são resolvidas e saem com spikes de difração, mas o casamento continuou sem solução válida:

| Tentativa | Método | Resultado |
|---|---|---|
| 4 | `plate_solve_hires.py`, quadro equatorial, 6.000 detecções mais brilhantes × Gaia G<12,5, rotação 0–360° | z=4,5; teste nulo 0,5σ (302 vs 291±23) |
| 5 | idem, quadro **galáctico** (o plano da Via Láctea está na horizontal), rotação ±10° | z=3,3; teste nulo 1,9σ |
| 6 | `plate_solve_pairs.py`: votação de pares de estrelas **azuis** (primeiro plano, brilhantes no render e no Gaia), sem supor orientação | z≈3; pico na borda da faixa de escala (0,95 → 1,24″/px); picos iguais nas duas paridades = artefato |

**Leitura:** o brilho das estrelas laranja do bojo no render (infravermelho próximo) não tem relação com a magnitude G do Gaia (muito avermelhadas), e o render tem contraste/saturação estirados. Casar por densidade ou por brilho não funciona; a votação de pares também não, pelo menos sem normalizar o número de pares por escala. Nenhum WCS foi gravado. Os scripts ficam no repositório como tentativas documentadas.
**Próximos passos possíveis:** (a) dados FITS/ASDF reais do MAST, que trazem WCS (a rota mais confiável; ainda não verifiquei se foram publicados); (b) âncoras manuais: identificar à mão 4–6 estrelas brilhantes e isoladas (inclusive em imagens de recorte com legenda) e ajustar o WCS por mínimos quadrados; (c) casar com um catálogo no infravermelho próximo (2MASS/VVV/UKIDSS) em vez do Gaia, que combina melhor com F158/F184 (o VizieR não respondeu daqui; tentar via IRSA/MAST).

### Dados reais no MAST: **já publicados** (verificado em 10/12/2026)
`astroquery.mast.MastMissions(mission='roman')` responde daqui. Programa **1054** (título MAST: "CAR-910 Early GBTDS observations"), cobrindo o Centro Galáctico em 15/set–20/out/2026, com mosaicos L3/L4 por *skycell* (~4,6′) nos filtros F062, F087, F106, F129, F146, F158, F184 e F213, todos `PUBLIC`. Cada skycell tem `*_coadd.asdf` (L3, ~500 MB, com WCS), `*_segm.asdf` (L4, ~100 MB), `*_cat.parquet` (L4, ~12 MB, **catálogo de fontes**) e preview PNG. O skycell central (`267m27x51y29`) é o de RA 266,4546, Dec −29,0260. Baixei o catálogo e o preview do F158 em `data/mast/` (fora do git). Isso torna o plate solve do JPG desnecessário: o catálogo já traz RA/Dec e dá para cruzar direto com Gaia.
**Cruzamento com o Gaia DR3 (primeiro resultado real):** `scripts/crossmatch_gaia.py` no skycell central, F158 (catálogo `cat.parquet`: **42.956 fontes**, com ra/dec, `psf_flux`, `kron_abmag`, `det_significance`, `sharpness`, `dust_ebv`, flags). Gaia G<17 corrigido de movimento próprio para 2026,8: 82 estrelas no skycell (a extinção no centro é forte).

| Raio | Gaia recuperadas | Controle (Gaia deslocado 3–10″) | Significância |
|---|---|---|---|
| 0,5″ | 79/82 (96%) | 30±4 | 13σ |
| 0,15″ | 73/82 (89%) | 3±1,7 | **42σ** |

Astrometria Roman−Gaia: deslocamento sistemático de ~−28 mas em Dec (≈−2 mas em RA), dispersão ~40 mas; mediana |Δ| = 26 mas (ordem de 0,5 px de 0,055″/px). As 7 estrelas G<14,5 têm resíduos maiores (50–125 mas), compatível com saturação/centroide das mais brilhantes. Das estrelas Gaia na faixa 12<G<14, 62% foram recuperadas (as brilhantes saturam). **Limite:** é UM skycell (4,6′ de ~3,4°) e UM filtro; falta repetir nos demais e medir a pureza do catálogo Roman (a maior parte das 42.877 fontes sem Gaia é esperada: o Gaia não vê estrelas avermelhadas/fracas do bojo).

### Catálogo v0 (F158, todos os skycells públicos): `scripts/build_catalog.py`
**Cobertura pública real:** o MAST só tem **4 skycells** com F158 (uma visita parcial de 232 fontes foi ignorada), formando um retalho de ~81 arcmin² (≈0,13°×0,17°, |b|<0,14°) em torno de Sgr A*, **não** os 3,4°×3,35° do mosaico de primeira luz. Os demais filtros também são pontuais (F062:13, F087:8, F106:5, F129:5, F184:13, F213:21 entradas, F146:60).
Resultado: **169.560 fontes** (após remover 5.642 duplicatas na sobreposição), densidade ~2.100 fontes/arcmin², AB(kron) mediana 18,9 e p99 de 22,0. Cruzamento com o Gaia (0,15″, PM corrigido): 262 fontes com contraparte; os 4 skycells isolados dão 83–89% das estrelas Gaia recuperadas, 32–42σ sobre o controle, com offsets sistemáticos de −14 a −28 mas em Dec. Saída (gitignored): `outputs/catalog/gc_f158_v0.parquet` com id, ra/dec, l/b, fluxos, AB, `det_significance`, `sharpness`, `is_extended`, `dust_ebv`, flags e `gaia_source_id/G/bp_rp`.
**Cuidado:** 29% das fontes saem marcadas `is_extended` (48.513), improvável fisicamente: é blending em campo super lotado. Não tratar como galáxias.

### Catálogo multi-filtro v1 (`scripts/fetch_mast_cats.py`, `scripts/build_catalog_multiband.py`)
Baixei do MAST os catálogos L4 e previews de F062, F087, F106, F129, F184 e F213 nos mesmos 4 skycells (140 arquivos, 862 MB, fora do git). F146 (série temporal do GBTDS, 20+ épocas por skycell) **não** foi baixado. Há mais de uma visita para alguns filtros (F062, F087, F184, F213); em cada skycell/filtro uso a visita com mais fontes e descarto as parciais. O v1 parte do v0 (F158) e anexa a fonte mais próxima (≤0,1″) em cada filtro: 169.560 fontes × 48 colunas.

| Filtro | Fontes no filtro | Casadas com F158 | Sep. mediana | AB mediana (catálogo) |
|---|---|---|---|---|
| F062 | 16.411 | 3,4% | 22 mas | ~23 |
| F087 | 23.707 | 6,4% | 26 mas | ~23 |
| F106 | 113.240 | 45,9% | 21 mas | ~23 |
| F129 | 197.626 | 83,5% | 12 mas | ~21 |
| F184 | 167.423 | 76,3% | 13 mas | ~17,6 |
| F213 | 172.665 | 66,8% | 16 mas | ~17 |

107.585 fontes têm ≥4 dos 5 filtros do infravermelho próximo. Cores AB (mediana, p5–p95): F106−F158 = 4,8 (1,1–6,5); F158−F213 = 1,6 (0,6–2,8); F106−F213 = 6,4 (2,4–8,3). Cores tão vermelhas confirmam a extinção enorme na direção do centro; o azul (F062/F087) quase não detecta nada (só 3–6% das fontes F158).
**Cuidados:** as magnitudes são `kron_abmag` do catálogo e os filtros têm exposições/profundidades diferentes (as medianas não são comparáveis entre si); a separação mediana de 12–26 mas indica casamentos reais, mas em densidade de 2.100 fontes/arcmin² ainda há casamentos falsos (~2% a 0,1″) em filtros com fontes muito mais numerosas que o F158. Não apliquei correção de extinção nem verifiquei a calibração fotométrica entre visitas.

### Mapa de avermelhamento (`scripts/reddening_map.py`, figura em `docs/img/reddening_map.png`)
Mediana das cores AB por célula de 12″ (63×62 células; estrelas não extensas, erro <0,1 mag, F158<19,5 para reduzir viés de censura; ≥12 estrelas por célula) em duas cores independentes: F158−F213 e F129−F184. Como não há avermelhamento absoluto sem cor intrínseca, o mapa é **relativo** (a cor intrínseca só desloca a escala).
- F158−F213 por célula: mediana 1,52 mag (p5–p95: 1,20–1,93); o contraste vai de ~0,3 a 2,6 mag nas células mais extremas.
- As duas cores concordam: Spearman **0,88** entre os mapas. A estrutura é avermelhamento real, não ruído, e há um máximo no centro do campo (região de Sgr A*).
- **Lei de extincão:** a inclinação E(F129−F184)/E(F158−F213) vale 1,79 por total least squares (OLS 1,45, subestimada pelo ruído no eixo x), o que corresponde a **α≈2,3** em A_λ∝λ^−α usando comprimentos de onda de referência. É compatível com o intervalo da literatura para o Centro Galáctico (~2,0–2,3), mas é uma estimativa grosseira: usei λ de referência, sem integrar filtros, sem correção de efeito de banda larga sob forte extinção e sem checar a calibração fotométrica.
- **Falhas e descartes:** a primeira versão usava F106−F158 e deu inclinação negativa (α sem sentido): F106 só detecta 46% das fontes (as menos avermelhadas), viés de censura. Foi trocada por F129−F184.
- **`dust_ebv` do catálogo não serve:** vale 74–102 mag e Spearman ≈0 com a cor; provavelmente é um valor de mapa de poeira de grande escala saturado nessa direção. Ignorar.
- Correlação com densidade de fontes: Spearman 0,07 (ou seja, o avermelhamento fino não explica a densidade em escala de 12″).
**Pendente:** comparar com a teia de poeira do JPG (exige o WCS do JPG, que não temos; mas o MAST tem os `preview.png` georreferenciáveis dos skycells) e com mapas Herschel/Hi-GAL.

### Comparação com a teia de poeira do JPG: **registro não resolvido**
Para comparar pixel a pixel a poeira do JPG (sem WCS) com o mapa de avermelhamento do Roman (com WCS), tentei localizar o retalho de 4 skycells dentro do JPG 12,5% (`scripts/register_jpg.py`: correlação cruzada normalizada com máscara, paridade × rotação × escala, janela de 2600 px em torno de Sgr A*):
- **Contagem de fontes F158 × luminância do JPG:** NCC 0,31, z=3,3, rotação/escala no limite da busca, hipóteses concorrentes empatadas. Falhou.
- **Fluxo F158 × luminância do JPG:** NCC 0,50 com paridade −1 (l cresce para a esquerda, como esperado), rotação entre −5° e 0° e centro em (4830–4880, 8440±20) px do JPG 12,5%, de forma consistente entre todas as hipóteses. Mas o plateau é plano em rotação e escala (NCC 0,41–0,50 para escalas 0,78–1,00″/px e ±10°), ou seja, só o brilho em grande escala do núcleo (NSC) é casado: **dá a posição aproximada do retalho, não a orientação nem a escala**.
- **Cor F158−F213 (rastreador direto de poeira) × JPG passa-alta:** correlações de ±0,15 em posições aleatórias, sem pico consistente. Nenhuma correlação poeira-poeira detectável.
Conclusão: com o JPG (render com estiramento forte, ~3,5× menos resolução que o original) e um retalho de só 12′, não há detalhe de poeira suficiente para registrar a imagem. Fica como resultado negativo. A comparação quantitativa da teia (junções, expoente da cauda, orientação) continua só no JPG; o Roman tem o mapa de avermelhamento (acima) com WCS, e o passo seguinte natural é aplicar a mesma extração de filamentos a esse mapa e comparar as estatísticas, sem precisar de registro.

## Catálogos e levantamentos para cruzar
Verificados (aparecem na literatura recente coletada em `research/`):
- **Euclid Deep Bulge Survey**, 150 M de estrelas ([arXiv:2612.00156](https://arxiv.org/abs/2612.00156)): contagens e IMF no bulbo.
- **Chandra Legacy Survey** 4°×6° em torno de Sgr A* ([arXiv:2611.40357](https://arxiv.org/abs/2611.40357)): contrapartidas de raios X.
- **JWST NIRCam/MIRI multi-época** do Centro Galáctico ([arXiv:2611.24110](https://arxiv.org/abs/2611.24110)): morfologia/variabilidade.
- **HST, movimentos próprios em Baade's window** ([arXiv:2611.26961](https://arxiv.org/abs/2611.26961)): cinemática de referência.
- **PIGS** ([arXiv:2611.37794](https://arxiv.org/abs/2611.37794)): fotometria/metalicidade do bulbo interno.
- **Gaia DR3/DR4** (microlentes: [arXiv:2612.04044](https://arxiv.org/abs/2612.04044)).

Conhecidos por mim, mas **não verificados nesta sessão** (confirme o acesso): VVV/VVVX (VISTA, IR do bulbo), GALACTICNUCLEUS (HAWK-I, núcleo), 2MASS, Spitzer GLIMPSE, Herschel Hi-GAL (mapas de coluna de poeira: ideal para validar a "teia de poeira"), MeerKAT (rádio).
**Acesso:** o arquivo Gaia funciona via consultas **assíncronas** (a síncrona deu timeout e o limite padrão trunca em 50.000 linhas); o VizieR não respondeu daqui.

## Como cada análise seria validada
| Análise | Validação independente |
|---|---|
| Detecção/completude | Gaia (estrelas brilhantes), HST/JWST (mesma área, mais profundo) |
| Distâncias/agrupamento | mesmos catálogos, mesma máscara de completude |
| Teia de poeira | Hi-GAL / mapas de extinção (A_K) |
| Planetas (microlente) | MOA/OGLE/KMTNet, eventos de campo comum com o GBTDS |

## O Lean se aplicaria?
**Quase nada.** Lean verifica provas matemáticas, não dados nem código científico. Onde caberia: formalizar lemas estatísticos puros (ex.: não-viés do estimador de Landy-Szalay) — trabalho enorme e benefício pequeno aqui. A "validação" que importa neste projeto é empírica: **testes automatizados** (`pytest tests`), **injeção-recuperação**, **controles sintéticos** e **cruzamento com catálogos independentes**. O mérito dos episódios recentes com Lean (prova de Riemann) é o hábito de *auditoria independente e reprodutível*, que dá para copiar sem Lean.
