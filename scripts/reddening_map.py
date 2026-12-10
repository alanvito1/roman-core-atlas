"""Mapa de avermelhamento do retalho publico do Centro Galactico (cores AB do catalogo multi-filtro v1).

Para cada celula (--cell arcsec) em (l,b): mediana de F158-F213 e F129-F184 das estrelas com erro < --maxerr, mais a
densidade de fontes e o dust_ebv do catalogo. E(cor) = cor - cor_intrinseca (suposta; so desloca o mapa, nao a forma).
Tambem estima o expoente alfa da lei de extincao (A_lambda ~ lambda^-alfa) pela inclinacao entre as duas cores.
Saidas: outputs/reddening/map.csv, docs/img/reddening_map.png. Uso: python scripts/reddening_map.py [--cell 12]
"""
import argparse, os
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats

LAM = dict(f129=1.29, f158=1.58, f184=1.84, f213=2.13)  # micron, comprimentos de onda de referencia (aprox.)


def ratio(alpha):  # E(129-184)/E(158-213) para A ~ lambda^-alpha
    a = lambda k: LAM[k] ** -alpha
    return (a("f129") - a("f184")) / (a("f158") - a("f213"))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--cell", type=float, default=12.0); ap.add_argument("--maxerr", type=float, default=0.1)
    ap.add_argument("--min-stars", type=int, default=12)
    ap.add_argument("--maxmag", type=float, default=19.5, help="so estrelas mais brilhantes que isto no F158 (reduz vies de censura)")
    a = ap.parse_args()
    d = pd.read_parquet("outputs/catalog/gc_multiband_v1.parquet")
    print("dust_ebv (catalogo): min/mediana/max =", d.dust_ebv.min().round(3), d.dust_ebv.median().round(3), d.dust_ebv.max().round(3))
    l = ((d.l + 180) % 360) - 180; b = d.b
    x = (l - l.median()) * 3600; y = (b - b.median()) * 3600  # arcsec; x cresce com l
    d["ix"] = np.floor(x / a.cell).astype(int); d["iy"] = np.floor(y / a.cell).astype(int)
    good = (~d.is_extended) & (d.ab_f158 < a.maxmag) & (d.aberr_f158 < a.maxerr) & (d.aberr_f213 < a.maxerr) & d.col_f158_f213.notna()
    g = d[good]
    nx, ny = d.ix.max() - d.ix.min() + 1, d.iy.max() - d.iy.min() + 1
    def grid(frame, col, fn, minn):
        out = np.full((ny, nx), np.nan); n = np.zeros((ny, nx))
        for (ix, iy), s in frame.groupby(["ix", "iy"]):
            n[iy - d.iy.min(), ix - d.ix.min()] = len(s)
            if len(s) >= minn: out[iy - d.iy.min(), ix - d.ix.min()] = fn(s[col])
        return out, n
    dens = np.histogram2d(d.iy, d.ix, bins=[np.arange(d.iy.min(), d.iy.max() + 2), np.arange(d.ix.min(), d.ix.max() + 2)])[0] / (a.cell / 60) ** 2
    c1, n1 = grid(g, "col_f158_f213", np.median, a.min_stars)
    g2 = d[(~d.is_extended) & (d.ab_f158 < a.maxmag) & (d.aberr_f129 < a.maxerr) & (d.aberr_f184 < a.maxerr) & d.col_f129_f184.notna()]
    c2, n2 = grid(g2, "col_f129_f184", np.median, 6)
    # lei de extincao: inclinacao entre as duas cores por celula
    ok = np.isfinite(c1) & np.isfinite(c2)
    sl = stats.linregress(c1[ok], c2[ok]); r_s = stats.spearmanr(c1[ok], c2[ok])[0]
    # MQ ordinarios subestimam a inclinacao (ruido no eixo x); usa tambem total least squares (SVD)
    X = np.column_stack([c1[ok] - c1[ok].mean(), c2[ok] - c2[ok].mean()]); v = np.linalg.svd(X, full_matrices=False)[2][0]; tls = v[1] / v[0]
    alphas = np.arange(0.8, 3.5, 0.01); al = alphas[np.argmin(abs(np.array([ratio(x_) for x_ in alphas]) - tls))]
    print(f"inclinacao TLS = {tls:.2f} (OLS {sl.slope:.2f}); lei esperada: alfa=1,5 -> {ratio(1.5):.2f}, alfa=2,0 -> {ratio(2.0):.2f}, alfa=2,3 -> {ratio(2.3):.2f}")
    print(f"celulas: {nx}x{ny} de {a.cell:.0f}\" | com F158-F213: {np.isfinite(c1).sum()} | com F129-F184: {np.isfinite(c2).sum()} | ambas: {ok.sum()}")
    print(f"F158-F213 por celula: mediana {np.nanmedian(c1):.2f} (p5 {np.nanpercentile(c1,5):.2f}, p95 {np.nanpercentile(c1,95):.2f})")
    print(f"inclinacao E(129-184)/E(158-213) = {sl.slope:.2f} +- {sl.stderr:.2f} (Spearman {r_s:.2f}) (OLS)")
    dd = np.isfinite(c1) & (dens > 0)
    print(f"Spearman(F158-F213, log densidade F158): {stats.spearmanr(c1[dd], np.log10(dens[dd]))[0]:.2f}")
    ebv = np.full((ny, nx), np.nan)
    for (ix, iy), s in d.groupby(["ix", "iy"]): ebv[iy - d.iy.min(), ix - d.ix.min()] = s.dust_ebv.median()
    ee = np.isfinite(c1) & np.isfinite(ebv)
    print(f"Spearman(F158-F213, dust_ebv do catalogo): {stats.spearmanr(c1[ee], ebv[ee])[0]:.2f}")
    os.makedirs("outputs/reddening", exist_ok=True); os.makedirs("docs/img", exist_ok=True)
    rows = [(ix + d.ix.min(), iy + d.iy.min(), c1[iy, ix], c2[iy, ix], dens[iy, ix], n1[iy, ix]) for iy in range(ny) for ix in range(nx)]
    pd.DataFrame(rows, columns=["ix", "iy", "col_f158_f213", "col_f129_f184", "dens_arcmin2", "n_good"]).to_csv("outputs/reddening/map.csv", index=False)
    ext = [x.min() / 60, x.max() / 60, y.min() / 60, y.max() / 60]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.6))
    for A_, im, t, cm in ((ax[0], np.log10(np.where(dens > 0, dens, np.nan)), "log densidade F158 (fontes/arcmin²)", "gray"),
                          (ax[1], c1, "F158−F213 mediana (AB)", "inferno"), (ax[2], c2, "F129−F184 mediana (AB)", "inferno")):
        h = A_.imshow(im, origin="lower", extent=ext, cmap=cm, aspect="equal"); A_.set_title(t, fontsize=10)
        A_.set_xlabel("Δl (arcmin)"); A_.set_ylabel("Δb (arcmin)"); fig.colorbar(h, ax=A_, shrink=.8)
    fig.suptitle(f"Roman, Centro Galáctico (4 skycells públicos do MAST, 10/2026) · células de {a.cell:.0f}″ · α_TLS≈{al:.2f}", fontsize=11)
    fig.tight_layout(); fig.savefig("docs/img/reddening_map.png", dpi=110)
    print("figura: docs/img/reddening_map.png")


if __name__ == "__main__":
    main()
