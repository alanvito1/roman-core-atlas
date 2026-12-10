# Catálogo Roman · Centro Galáctico (v1)

Gerado por `scripts/build_catalog.py` → `build_catalog_multiband.py` → `export_catalog.py` a partir dos catálogos L4 públicos do MAST (programa 1054, out/2026). **Cobre só o retalho público: 4 skycells (~81 arcmin², ~12′, |b|<0,14°) em torno de Sgr A\*.** Saídas (gitignored; refaça com os scripts): `outputs/catalog/release/gc_roman_v1.parquet` e `.csv.gz` (169.560 fontes × 49 colunas).

## Colunas principais
| Coluna | Significado |
|---|---|
| `id` | `roman_gc_f158_NNNNNN` (estável **só** para esta versão do catálogo) |
| `ra`, `dec`, `l`, `b` | graus (ICRS; galácticas derivadas) |
| `psf_flux`, `psf_flux_err` | fluxo PSF do F158 (unidades do MAST) |
| `ab_<f>`, `aberr_<f>`, `sep_<f>_mas` | `kron_abmag` e erro por filtro (f062 f087 f106 f129 f158 f184 f213) e separação até a fonte do filtro (≤0,1″); vazio = sem detecção |
| `col_*` | cores AB: f062−f158, f087−f158, f106−f158, f129−f184, f158−f213, f106−f213 |
| `n_nir` | quantos dos 5 filtros NIR (F106, F129, F158, F184, F213) detectaram a fonte |
| `det_significance`, `sharpness`, `roundness1`, `fwhm`, `nn_distance`, `is_extended`, `warning_flags` | direto do catálogo L4 |
| `gaia_source_id`, `gaia_G`, `gaia_bp_rp`, `gaia_sep_mas` | contraparte Gaia DR3 a ≤0,15″ (PM corrigido para 2026,8); vazio = sem contraparte |
| `quality` | máscara de bits: 1 marcada extensa (em geral blend, 29%), 2 detecção <7σ, 4 `warning_flags`≠0, 8 vizinha a <0,2″, 16 `sharpness` fora de 0,2–0,9. **0 = sem nenhum aviso** (96.322 fontes; 123.107 ignorando o bit 1) |

`dust_ebv` do catálogo L4 foi removida do release (vale 74–102 e não segue a poeira, ver `VALIDACAO.md`). `psf_gof` não foi usado para flags: não é um χ² reduzido (cresce com o fluxo).

## Listas de triagem (`outputs/catalog/release/`)
- `gc_ir_bright_no_gaia.csv`: **6.080** fontes com F158<16 e sem Gaia (de 6.331 com F158<16). O Gaia não enxerga gigantes muito avermelhadas; é lista de objetos-alvo para cores/extinção, não de "descobertas".
- `gaia_no_roman.csv`: **42** estrelas Gaia (G<17, G mediana 14,1) na área sem fonte Roman a <0,15″: provável saturação/blend; conferir caso a caso.
- `gc_color_outliers.csv`: **1.218** fontes (quality sem o bit "extensa", F158<19,5) com cor F158−F213 a >4σ robustos da mediana local (30″): 987 mais azuis (provável primeiro plano; várias têm Gaia), 231 mais vermelhas (candidatas a objetos embebidos/muito avermelhados). **Não validadas.**

## Limites conhecidos
- Fotometria `kron_abmag` do catálogo, sem checar calibração entre visitas nem correção de extinção; profundidades diferentes entre filtros.
- Casamentos entre filtros a 0,1″ em densidade de ~2.100 fontes/arcmin²: ~2% falsos.
- SIMBAD/VizieR não responderam do ambiente (404 / sem acesso): **sem cruzamento com SIMBAD** ainda.
- Localizador web: `python scripts/build_locator.py` → `locator/index.html` (arquivo único de ~16 MB, abre direto no navegador). A lógica de busca foi testada em Node com DOM simulado; **a renderização visual não foi testada em navegador**.
