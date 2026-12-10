# Análise: completude, distâncias entre estrelas e teia de poeira

Tudo sobre imagens **renderizadas** (8 bits, com stretch). Valores em unidades do render e pixels, não fotometria nem distâncias físicas. Reproduza com `scripts/completeness.py`, `spatial_stats.py`, `control_poisson.py`, `dust_web.py` (testes: `pytest tests`).

## 1. Completude (injeção-recuperação, 200 estrelas por amplitude, FWHM 3 px)
Fração recuperada, já descontado o acerto por acaso (≤4%).

| Pico injetado (0–255) | HerbigHaro (esparso) | planetary_nebula1 (denso) | star-forming_region3 (denso) |
|---:|---:|---:|---:|
| 10 | 0% | 1% | 1% |
| 20 | 0% | 1% | 2% |
| 35 | 47% | 3% | 2% |
| 55 | 84% | 5% | 16% |
| 80 | 93% | 9% | 26% |
| 120 | 92% | 25% | 75% |
| 170 | 89% | 74% | 88% |

**Leitura:** 50% de completude em pico ~35 (campo esparso), ~100 a 150 (campo denso). O limiar do detector sobe com o ruído local, que em campo lotado é dominado pela própria confusão de estrelas. O platô de ~90% (e não 100%) vem de fusões com estrelas vizinhas/segmentos brilhantes. Isso **não** é pureza (falsos positivos): falta verdade de terreno.

## 2. Distâncias entre estrelas (projetadas, 2D)
Catálogo do baseline vs. Poisson na mesma janela (Clark-Evans R: 1 = aleatório, >1 = regular, <1 = agrupado):

| Imagem | N | R | ξ(<10 px) | ξ(12–50 px) | ξ(grande) |
|---|---:|---:|---:|---:|---:|
| GalaxyCenter | 56.662 | 1,40 | −0,95 | +0,03 | 0,00 |
| star-forming_region2 | 11.075 | 1,21 | −0,86 | +0,11 | +0,03 |
| star-forming_region3 | 6.704 | 1,24 | −0,92 | +0,02 | +0,05 |
| planetary_nebula1 | 2.576 | 1,27 | −1,02 | −0,06 | +0,01 |
| HerbigHaro | 1.303 | 1,22 | −1,16 | −0,03 | +0,13 |

**O detector sozinho cria esse padrão.** Controle (campo sintético 100% Poisson, mesmo detector, tamanho de star-forming_region2): R sai de 0,99 (posições reais) para **1,25** depois da detecção, e ξ(<10 px) = −1,01. Ou seja, a "repulsão" em poucos pixels é artefato (o detector não separa pares próximos), não física.

**Excesso real de agrupamento em 12–50 px:** no campo real ξ = +0,11 contra −0,11 no controle (diferença ≈ +0,2) em star-forming_region2. É o único sinal acima do detector, e pode ser tanto aglomerados/nebulosidade quanto estrutura do render; **não confirmado**.
Nas escalas grandes ξ≈0: as estrelas detectadas não mostram agrupamento acima do Poisson, *depois* de remover um fundo suave (o filtro de densidade local esconde o gradiente em grande escala, que é dominado pela poeira).

**Não há distância física** (sem paralaxe/profundidade): "relação entre distâncias" aqui é só no plano do céu.

## 3. "Teia" no centro galáctico = poeira
A teia cósmica (galáxias em escala de Mpc) não se aplica ao bulbo. A estrutura em teia que existe é a **poeira interestelar**: filamentos escuros no mosaico completo (3617×4000 px, ~3″/px, ~0,12 pc/px a 8 kpc; aproximado).
Extração: Frangi multi-escala sobre log-luminância sem estrelas, histerese, esqueleto; margem de 90 px para evitar artefato de borda.

| Medida | Valor |
|---|---|
| Esqueleto total | 59.460 px; 1.365 componentes (345 com ≥50 px) |
| Junções (≥3 ramos) | 1.706 (≈29 por 1000 px de filamento) |
| Maior componente | 1.238 px (≈6 pc) |
| Cauda do comprimento (Hill, ≥67 px) | lei de potência com α ≈ 2,9 (n=173, **sem teste formal de ajuste**) |
| Orientação vs. eixo do plano | fraca preferência (~+15%) por 40–80°; essencialmente quase isotrópico |

**Maior padrão:** a poeira se concentra no plano e forma um complexo de arcos/laços nuvem-no-topo-centro (posição ≈ x 2100–2250, y 1470–1600 px; tile de maior significância, z = 6,5). A rede é bem conectada (muitas junções de 3 ramos), em contraste com filamentos isolados longe do plano.

### 3b. Mesma extração de filamentos nos dados do Roman (com WCS): `scripts/dust_web_roman.py`
Frangi (σ=2–8 células) + histerese (percentis 93/99) + esqueleto, igual ao JPG, mas em células de 3″ do **catálogo multi-filtro v1** (retalho de 4 skycells, ~12′): campo A = densidade de fontes F158 (poeira = déficit); campo B = avermelhamento (cor F158−F213). Controles, 20 cada: (1) fase aleatória do próprio campo (mesmo espectro) e (2) Poisson sobre densidade suave (sem filamentos). Figura: `docs/img/dust_web_roman.png`.

| Campo | Esqueleto (px) | Maior filamento | Comp. ≥25 px | Junções/1000 px | Excesso de esqueleto vs nulo (fase / Poisson) |
|---|---|---|---|---|---|
| densidade | 178 | 28 px (84″) | 1 | 33,7 | z = 4,5 / 3,8 |
| avermelhamento | 215 | 34 px (102″) | 3 | 9,3 | z = 2,9 / 3,4 |

- **Resultado:** o retalho é pobre em filamentos. O esqueleto (6,6 e 10,7 px por 1000 px de área) tem só 2–4× o do nulo, e o maior filamento mede ~1,5′. Junções por 1000 px e orientação em relação ao plano (χ² e fração a <30° do plano) **não diferem** dos controles (|z| ≲ 2,4 sem correção para 24 comparações).
- **Comparação com o JPG:** no mosaico inteiro há 1.706 junções e filamentos de centenas de px, mas ali a poeira dominante são as nuvens fora do retalho. Não dá para comparar números absolutos (campo 12× menor, fora das nuvens maiores; e o JPG não tem WCS para recortar a mesma região).
- **Leitura honesta:** há um excesso modesto de estrutura linear acima do ruído nos dois traçadores (que usam as mesmas estrelas, não são independentes), mas nada que sustente "teia". Concorda com a análise topológica independente em `docs/TEIA_TOPOLOGIA.md` (efeito fraco, não confirmado). Para testar de verdade é preciso mais área (os demais skycells do programa 1054 ainda não estão no MAST) ou o mosaico completo com WCS.

## 4. Anomalias candidatas (todas a validar)
- **Densidade estelar** (star-forming_region2): 7 tiles de 100 px com z ≥ 4,3; mais forte em (3250, 1150) px, z = 5,9, 44 vs ~19 esperadas. Pode ser aglomerado ou região com menos poeira.
- **Poeira:** 15 tiles com |z| ≥ 3 em `outputs/baseline/dust_tile_anomalies.csv` (o mais forte z = 6,5).
- Duplas muito próximas (<3 px) e núcleos de nebulosas partidos em segmentos são **artefatos do detector**, não descobertas.
- Nada acima valida-se sem WCS + catálogos independentes (ver `docs/VALIDACAO.md`).

## O que falta para valer como ciência
Dados calibrados (FITS/ASDF do MAST), WCS, PSF real, fotometria em magnitudes, pureza, e comparação com Gaia/VVV/HST/Herschel.
