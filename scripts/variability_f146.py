"""Busca de variaveis nas epocas F146 (GBTDS inicial, programa 1054) de um skycell, com os catalogos L4 do MAST.

LIMITE CENTRAL: o psf_flux por epoca do catalogo publico NAO e fotometricamente estavel (rms intra-noite de 3-5% contra
erro formal de 0,2-0,4%; entre noites a razao de fluxos depende do brilho; 15/set e ainda pior, ~26%). Por isso NAO se usa chi2
contra o erro formal. Metodo: em cada noite com 5 epocas (29 e 30/set), excesso de rms fracionario de cada estrela sobre a
mediana do seu bin de brilho (z robusto). Uma variavel real deve se destacar nas DUAS noites; a correlacao entre os z das
noites e o excesso de coincidencias medem quanto disso e variabilidade e quanto e sistematico. Sem periodo (amostragem esparsa).
Saidas: outputs/f146/persistent_scatter.csv, docs/img/variables_f146.png. Uso: python scripts/variability_f146.py [--sky 267m27x51y29]
"""
import argparse, glob, os
import numpy as np, pandas as pd
from scipy import stats
from scipy.spatial import cKDTree
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--sky", default="267m27x51y29"); ap.add_argument("--radius", type=float, default=0.15)
    ap.add_argument("--zcut", type=float, default=5.0); ap.add_argument("--nights", nargs=2, default=["2026-09-29", "2026-09-30"])
    a = ap.parse_args(); os.makedirs("outputs/f146", exist_ok=True)
    t = pd.read_csv(f"outputs/f146/times_{a.sky}.csv"); t["day"] = t.t.str[:10]
    files = {os.path.basename(f).split("_")[2]: f for f in glob.glob(f"data/mast/mastDownload/roman/*{a.sky}_f146/*cat.parquet")}
    ep = {v: pd.read_parquet(f, columns=["ra", "dec", "psf_flux", "kron_abmag", "nn_distance", "is_extended"]) for v, f in files.items()}
    ref = ep[t[t.day == a.nights[1]].sort_values("t").visit.iloc[0]]; ra0, de0 = ref.ra.median(), ref.dec.median(); k = np.cos(np.radians(de0))
    xy = lambda c: np.column_stack([(c.ra - ra0) * k * 3600, (c.dec - de0) * 3600]); R = xy(ref)

    def night(day):
        vs = t[t.day == day].sort_values("t").visit.tolist(); F = []
        for v in vs:
            c = ep[v]; d, i = cKDTree(xy(c)).query(R, distance_upper_bound=a.radius); ok = np.isfinite(d); f = np.full(len(R), np.nan); f[ok] = c.psf_flux.to_numpy()[i[ok]]; F.append(f)
        F = np.array(F).T; F[~np.isfinite(F).all(1)] = np.nan
        return F, t[t.day == day].sort_values("t").t.tolist()
    Z, LC = {}, {}
    for day in a.nights:
        F, _ = night(day); mu = np.nanmean(F, 1); rms = np.nanstd(F, 1, ddof=1) / mu
        good = np.isfinite(mu) & (mu > np.nanpercentile(mu, 30)); q = np.quantile(np.log10(mu[good]), np.linspace(0, 1, 11)); bi = np.clip(np.digitize(np.log10(np.where(mu > 0, mu, 1)), q) - 1, 0, 9)
        med = np.array([np.median(rms[good & (bi == b)]) for b in range(10)]); mad = np.array([1.4826 * np.median(abs(rms[good & (bi == b)] - med[b])) for b in range(10)])
        z = (rms - med[bi]) / mad[bi]; z[~good] = np.nan; Z[day] = z; LC[day] = F / mu[:, None]
        print(f"{day}: {good.sum()} estrelas | rms fracionario mediano {np.median(rms[good]):.3f} (por bin: {np.round(med,3).tolist()})")
    z1, z2 = Z[a.nights[0]], Z[a.nights[1]]; ok = np.isfinite(z1) & np.isfinite(z2)
    both = ok & (z1 > a.zcut) & (z2 > a.zcut); n1 = (ok & (z1 > a.zcut)).sum(); n2 = (ok & (z2 > a.zcut)).sum()
    print(f"Spearman(z noite1, z noite2) = {stats.spearmanr(z1[ok], z2[ok])[0]:.2f} (n={ok.sum()}) | z>{a.zcut:.0f} nas duas: {both.sum()} (esperado se independentes: {n1*n2/ok.sum():.1f}; so noite1: {n1}, so noite2: {n2})")
    df = pd.DataFrame(dict(ra=ref.ra, dec=ref.dec, ab_f146=ref.kron_abmag, nn_arcsec=ref.nn_distance, is_extended=ref.is_extended, z1=z1, z2=z2))
    df["persistente"] = both
    s = df[ok]
    print(f"vizinha mais proxima (\"): persistentes mediana {s[s.persistente].nn_arcsec.median():.2f} vs resto {s[~s.persistente].nn_arcsec.median():.2f}; "
          f"AB mediana {s[s.persistente].ab_f146.median():.2f} vs {s[~s.persistente].ab_f146.median():.2f}; extensas {100*s[s.persistente].is_extended.mean():.0f}% vs {100*s[~s.persistente].is_extended.mean():.0f}%")
    # posicao no skycell: concentracao em algum canto/borda?
    sub = s[s.persistente]; print("distribuicao em x,y (quartis) persistentes:", np.round(np.percentile((sub.ra - ra0) * k * 3600, [10, 50, 90]), 0).tolist(), np.round(np.percentile((sub.dec - de0) * 3600, [10, 50, 90]), 0).tolist(), "| todos:", np.round(np.percentile((s.ra - ra0) * k * 3600, [10, 50, 90]), 0).tolist(), np.round(np.percentile((s.dec - de0) * 3600, [10, 50, 90]), 0).tolist())
    cand = df[df.persistente & (df.nn_arcsec > 0.4) & (~df.is_extended)].assign(zmin=lambda x: x[["z1", "z2"]].min(axis=1)).sort_values("zmin", ascending=False)
    cand.to_csv("outputs/f146/persistent_scatter.csv"); print(f"candidatas (persistentes, sem vizinha <0,4\", nao extensas): {len(cand)}")
    fig, ax = plt.subplots(3, 4, figsize=(16, 8))
    for A_, (ix, r) in zip(ax.ravel(), cand.head(12).iterrows()):
        for day, c in zip(a.nights, ("C0", "C1")): A_.plot(range(5), LC[day][ix], "o-", c=c, ms=3, label=day[5:])
        A_.set_title(f"({r.ra:.5f},{r.dec:.5f}) AB={r.ab_f146:.1f} z={r.zmin:.0f}", fontsize=8)
    ax[0, 0].legend(fontsize=7); fig.suptitle("fluxo normalizado por noite (5 epocas cada) das candidatas de excesso de rms persistente", fontsize=10); fig.tight_layout(); fig.savefig("docs/img/variables_f146.png", dpi=80)


if __name__ == "__main__":
    main()
