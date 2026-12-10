# NAO EXECUTE ainda: publica o repositorio como PUBLICO no GitHub (acao irreversivel na pratica).
# Rode somente quando decidir lancar:  powershell -File scripts/publish.ps1
$ErrorActionPreference = "Stop"
$name = "roman-core-atlas"
gh repo create $name --public --source . --remote origin `
  --description "Open atlas of the Milky Way's center from NASA Roman Space Telescope first-light images: source detection, catalog, cross-match, locator" `
  --homepage ""
gh repo edit "alanvito1/$name" --enable-issues --enable-discussions `
  --add-topic galactic-center --add-topic milky-way --add-topic roman-space-telescope `
  --add-topic astronomy --add-topic astrophysics --add-topic astropy --add-topic photutils `
  --add-topic source-detection --add-topic crowded-field --add-topic deep-learning `
  --add-topic catalog --add-topic open-science --add-topic sagittarius-a
git push -u origin main
