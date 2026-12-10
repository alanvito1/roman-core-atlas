"""Buscador de candidatos a planetas por microlente gravitacional (curvas de luz).

Planetas no bulbo galactico NAO aparecem em imagens estaticas: o Roman os detecta pelo
Galactic Bulge Time Domain Survey (GBTDS) como anomalias curtas sobre uma curva de microlente
de lente simples (PSPL). Este modulo:
  1) ajusta um modelo PSPL (t0, u0, tE + fluxo da fonte e do blend);
  2) varre os residuos procurando janelas curtas com excesso de chi2 (anomalia);
  3) lista candidatos com significancia.

Aviso: a anomalia sintetica do teste e um BRINQUEDO (bump gaussiano), nao uma lente binaria real.
Para analise cientifica, refine os candidatos com um modelo de lente binaria
(ex.: MulensModel, pyLIMA, VBBinaryLensing) antes de afirmar qualquer coisa.

Uso:
  python scripts/planet_search.py --selftest            # valida com curvas sinteticas
  python scripts/planet_search.py --csv curva.csv       # colunas: time,flux,err
"""
import argparse
import numpy as np
import pandas as pd
from scipy.optimize import least_squares


def pspl_mag(t, t0, u0, tE):
    u2 = u0 ** 2 + ((t - t0) / tE) ** 2
    return (u2 + 2) / np.sqrt(u2 * (u2 + 4))


def fit_pspl(t, f, e):
    """Ajusta (t0,u0,tE); fluxos fonte/blend por minimos quadrados lineares. Varios chutes iniciais."""
    def resid(p):
        A = pspl_mag(t, *p)
        M = np.vstack([A / e, 1 / e]).T
        coef, *_ = np.linalg.lstsq(M, f / e, rcond=None)
        return M @ coef - f / e, coef
    best = None
    t0g = t[np.argmax(f)]
    for u0g in (0.05, 0.3, 1.0):
        for tEg in (5.0, 20.0, 60.0):
            try:
                s = least_squares(lambda p: resid(p)[0], [t0g, u0g, tEg],
                                  bounds=([t.min(), 1e-3, 0.5], [t.max(), 3.0, 500.0]), loss="soft_l1")
            except Exception:
                continue
            if best is None or s.cost < best.cost:
                best = s
    r, coef = resid(best.x)
    return best.x, coef, -r * 1.0  # r=(modelo-dados)/e -> sinal: (dados-modelo)/e


def scan_anomalies(t, z, window_days=(0.1, 0.25, 0.5, 1.0), min_pts=5, dchi2_min=60.0):
    """z = residuos normalizados. Janelas deslizantes; retorna candidatos (sem sobreposicao)."""
    cands = []
    for w in window_days:
        j = 0
        for i in range(len(t)):
            while t[j] < t[i] - w:
                j += 1
            n = i - j + 1
            if n < min_pts:
                continue
            seg = z[j:i + 1]
            # excesso coerente: soma dos residuos de mesmo sinal (sensivel a bump/dip, imune a ruido branco)
            s = abs(seg.sum()) / np.sqrt(n)
            if s ** 2 >= dchi2_min:
                cands.append(dict(t_start=t[j], t_end=t[i], n=n, signif=round(float(s), 1),
                                  sign="+" if seg.sum() > 0 else "-"))
    if not cands:
        return []
    cands.sort(key=lambda c: -c["signif"])
    out = []
    for c in cands:
        if all(c["t_end"] < o["t_start"] or c["t_start"] > o["t_end"] for o in out):
            out.append(c)
    return out


def search(t, f, e, dchi2_min=60.0):
    p, coef, z = fit_pspl(t, f, e)
    chi2 = float(np.sum(z ** 2))
    return dict(t0=float(p[0]), u0=float(p[1]), tE=float(p[2]), chi2_red=chi2 / (len(t) - 5),
                candidates=scan_anomalies(t, z, dchi2_min=dchi2_min))


def synth(rng, planet, cadence_min=15.0, span=72.0, amp_frac=None):
    t = np.arange(0, span, cadence_min / 1440.0)
    t0, u0, tE = rng.uniform(25, 47), rng.uniform(0.02, 0.8), rng.uniform(8, 35)
    fs, fb = rng.uniform(0.2, 1.0), rng.uniform(0, 1.0)
    f = fs * pspl_mag(t, t0, u0, tE) + fb
    e = np.full_like(t, 0.006 * (fs + fb))  # ~0.6% por ponto: caso otimista de fonte brilhante
    if planet:  # anomalia curta perto do pico (brinquedo)
        tp = t0 + rng.uniform(-1.5, 1.5) * tE * 0.5
        dur = rng.uniform(0.15, 0.6)
        amp = rng.choice([-1, 1]) * (amp_frac if amp_frac else rng.uniform(0.12, 0.6)) * fs
        f = f + amp * np.exp(-0.5 * ((t - tp) / (dur / 2.5)) ** 2)
    return t, f + rng.normal(0, e), e


def selftest(n=20):
    """Recuperacao vs amplitude da anomalia (fracao do fluxo da fonte; ruido ~0.6%) + falsos alarmes."""
    rng = np.random.default_rng(1)
    print("amplitude(%fonte)  recuperadas")
    for amp in (0.005, 0.01, 0.02, 0.05, 0.2):
        hit = sum(bool(search(*synth(rng, True, amp_frac=amp))["candidates"]) for _ in range(n))
        print(f"  {100*amp:5.1f}%          {hit}/{n}")
    fa = sum(bool(search(*synth(rng, False))["candidates"]) for _ in range(3 * n))
    print(f"falsos alarmes em curvas PSPL puras: {fa}/{3*n}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--csv")
    ap.add_argument("--dchi2", type=float, default=60.0)
    a = ap.parse_args()
    if a.selftest:
        selftest()
    elif a.csv:
        d = pd.read_csv(a.csv).sort_values("time")
        r = search(d["time"].to_numpy(), d["flux"].to_numpy(), d["err"].to_numpy(), a.dchi2)
        print({k: v for k, v in r.items() if k != "candidates"})
        for c in r["candidates"]:
            print(c)
    else:
        ap.print_help()


if __name__ == "__main__":
    main()
