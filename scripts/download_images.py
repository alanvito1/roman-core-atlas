"""Download the Galactic Center images (Roman first light, NASA/STScI, 2026-12-07).

Usage:  python scripts/download_images.py [--dest data/galactic_center]
Skips files that already exist with the expected size. Standard library only.
"""
import argparse, os, sys, urllib.request

BASE = "https://assets.science.nasa.gov/content/dam/science/missions/rst"
CROPS = f"{BASE}/science/first-images/galactic-center"
FILES = {  # local name -> (url, expected bytes)
    "GalaxyCenter.png": (f"{CROPS}/GalaxyCenter.png", 94232254),
    "galactic-center_mosaic_STScI-01M91239P2E7R443PXVB8R7Y3H.jpg": (
        f"{BASE}/releases/2026/12/STScI-01M91239P2E7R443PXVB8R7Y3H.jpg", 26407473),
    "star-forming_region2.png": (f"{CROPS}/star-forming_region2.png", 13389236),
    "star-forming_region3.png": (f"{CROPS}/star-forming_region3.png", 8932848),
    "planetary_nebula1.png": (f"{CROPS}/planetary_nebula1.png", 3133336),
    "planetary_nebula2.png": (f"{CROPS}/planetary_nebula2.png", 531970),
    "HerbigHaro.png": (f"{CROPS}/HerbigHaro.png", 2125730),
}
# Optional (6.4 GB, not downloaded by default):
# {BASE}/releases/2026/12/STScI-01M91239P2E7R443PXVB8R7Y3H.jpg/jcr:content/renditions/50-Full-Res-For-Print.tif


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--dest", default="data/galactic_center")
    a = ap.parse_args()
    os.makedirs(a.dest, exist_ok=True)
    for name, (url, size) in FILES.items():
        path = os.path.join(a.dest, name)
        if os.path.exists(path) and os.path.getsize(path) == size:
            print("ok   ", name); continue
        print("fetch", name, f"({size/1e6:.1f} MB)")
        req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
        with urllib.request.urlopen(req, timeout=120) as r, open(path, "wb") as f:
            while chunk := r.read(1 << 20):
                f.write(chunk)
    print("done")


if __name__ == "__main__":
    sys.exit(main())
