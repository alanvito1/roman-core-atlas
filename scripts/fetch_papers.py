"""Busca artigos recentes no arXiv (janela de dias configuravel) e mede o tamanho dos PDFs.

Uso:  python scripts/fetch_papers.py --days 90 --out research/papers.csv
Gera um CSV com tema, id, data, titulo, categorias, tamanho do PDF (MB) e link.
Somente biblioteca padrao. Respeita o limite do arXiv (1 requisicao / 3 s).
"""
import argparse, csv, datetime as dt, sys, time, urllib.parse, urllib.request
import xml.etree.ElementTree as ET

NS = {"a": "http://www.w3.org/2005/Atom"}
UA = {"User-Agent": "roman-galactic-center-research/0.1"}

# tema -> consulta arXiv. Edite livremente.
TOPICS = {
    "roman-telescope": 'all:"Roman Space Telescope" OR all:"Nancy Grace Roman"',
    "galactic-center": 'all:"Galactic center" OR all:"Galactic Centre" OR all:"Galactic bulge"',
    "crowded-field-ml": '(all:"crowded field" OR all:"source detection" OR all:deblending) AND (all:"deep learning" OR all:"neural network" OR all:"machine learning")',
    "astro-foundation-models": 'all:"foundation model" AND (cat:astro-ph.IM OR cat:astro-ph.GA)',
    "riemann-lean": 'all:"Riemann hypothesis" OR (all:Lean AND all:"formal proof")',
    "ai-math-discovery": '(all:Erdos OR all:"open problem" OR all:conjecture) AND (all:"language model" OR all:"AI-assisted" OR all:autonomous) AND cat:math.*',
}


def fetch(url, method="GET", tries=3):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA, method=method)
            return urllib.request.urlopen(req, timeout=60)
        except Exception as e:  # noqa
            if i == tries - 1:
                print(f"  falhou {url}: {e}", file=sys.stderr)
                return None
            time.sleep(5)


def pdf_mb(arxiv_id):
    r = fetch(f"https://arxiv.org/pdf/{arxiv_id}", method="HEAD")
    n = r.headers.get("Content-Length") if r else None
    return round(int(n) / 1e6, 2) if n else ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--days", type=int, default=90)
    ap.add_argument("--max", type=int, default=50, help="max por tema")
    ap.add_argument("--out", default="research/papers.csv")
    ap.add_argument("--only", help="so este tema")
    ap.add_argument("--append", action="store_true", help="acrescenta ao CSV existente")
    a = ap.parse_args()
    end = dt.datetime.now(dt.timezone.utc)
    start = end - dt.timedelta(days=a.days)
    rng = f"submittedDate:[{start:%Y%m%d}0000 TO {end:%Y%m%d}2359]"
    rows, seen = [], set()
    for topic, q in TOPICS.items():
        if a.only and topic != a.only:
            continue
        params = urllib.parse.urlencode({
            "search_query": f"({q}) AND {rng}", "max_results": a.max,
            "sortBy": "submittedDate", "sortOrder": "descending"})
        r = fetch(f"https://export.arxiv.org/api/query?{params}")
        time.sleep(3)
        if not r:
            continue
        for e in ET.fromstring(r.read()).findall("a:entry", NS):
            aid = e.find("a:id", NS).text.rsplit("/abs/", 1)[-1]
            if aid in seen:
                continue
            seen.add(aid)
            rows.append({
                "topic": topic, "id": aid,
                "date": e.find("a:published", NS).text[:10],
                "title": " ".join(e.find("a:title", NS).text.split()),
                "categories": " ".join(c.get("term") for c in e.findall("a:category", NS)),
                "pdf_mb": pdf_mb(aid),
                "url": f"https://arxiv.org/abs/{aid}",
            })
            time.sleep(1)
        print(f"{topic}: {sum(1 for x in rows if x['topic']==topic)} artigos")
    import os
    new = a.append and os.path.exists(a.out)
    with open(a.out, "a" if new else "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["topic", "id", "date", "title", "categories", "pdf_mb", "url"])
        if not new:
            w.writeheader()
        w.writerows(rows)
    tot = sum(float(r["pdf_mb"] or 0) for r in rows)
    print(f"{len(rows)} artigos, {tot:.1f} MB de PDFs -> {a.out}")


if __name__ == "__main__":
    main()
