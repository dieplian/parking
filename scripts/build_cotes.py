"""Associe chaque poteau de stationnement à son côté de rue (Géobase double).

Produit data/cotes-ahuntsic.json, lu par troncons.html :
  {"cotes": [{"id": COTE_RUE_ID, "nom": "...", "c": [[lat, lon], ...]}, ...],
   "poteaux": {"POTEAU_ID_POT": [index_du_cote, distance_le_long_du_cote_en_m], ...}}

Les côtés de rue de la Géobase double vont d'une intersection à l'autre et
s'arrêtent avant le croisement. Un tronçon tracé le long d'un seul côté ne
traverse donc jamais une rue transversale.

Usage : python3 scripts/build_cotes.py   (bibliothèque standard seulement)
"""
import csv
import io
import json
import math
import os
import urllib.parse
import urllib.request
from collections import defaultdict

ARROND = "Ahuntsic - Cartierville"
Q = "Ahuntsic"
SIGNS_RESOURCE = "7f1d4ae9-1a12-46d7-953e-6b9c18c78680"
GEOBASE_DOUBLE = ("https://donnees.montreal.ca/dataset/88493b16-220f-4709-b57b-1ea57c5ba405/"
                  "resource/16f7fa0a-9ce6-4b29-a7fc-00842c593927/download/gbdouble.json")
MAX_SNAP_M = 12.0     # au-delà, le poteau reste un simple point
SIMPLIFY_M = 0.5      # tolérance de simplification des lignes
OUT = os.path.join(os.path.dirname(__file__), "..", "data", "cotes-ahuntsic.json")

LAT0 = 45.55
KX = 111320 * math.cos(math.radians(LAT0))
KY = 110574


def to_xy(lon, lat):
    return ((lon + 73.65) * KX, (lat - LAT0) * KY)


def to_ll(x, y):
    return (y / KY + LAT0, x / KX - 73.65)


def get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0 (parking-map build)"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return r.read()


def fetch_poles():
    params = urllib.parse.urlencode({
        "resource_id": SIGNS_RESOURCE, "q": Q, "limit": 32000,
        "fields": "POTEAU_ID_POT,Longitude,Latitude,NOM_ARROND", "records_format": "csv",
    })
    res = json.loads(get("https://donnees.montreal.ca/api/3/action/datastore_search?" + params))["result"]
    poles = {}
    for pid, lon, lat, arr in csv.reader(io.StringIO(res["records"])):
        if arr != ARROND:
            continue
        try:
            poles[pid] = to_xy(float(lon), float(lat))
        except ValueError:
            pass
    return poles


def simplify(pts, tol):
    if len(pts) < 3:
        return pts
    a, b = pts[0], pts[-1]
    dx, dy = b[0] - a[0], b[1] - a[1]
    L = math.hypot(dx, dy) or 1e-9
    i, dmax = 0, -1
    for k in range(1, len(pts) - 1):
        d = abs(dy * (pts[k][0] - a[0]) - dx * (pts[k][1] - a[1])) / L
        if d > dmax:
            i, dmax = k, d
    if dmax <= tol:
        return [a, b]
    return simplify(pts[: i + 1], tol)[:-1] + simplify(pts[i:], tol)


def project(p, a, b):
    dx, dy = b[0] - a[0], b[1] - a[1]
    L2 = dx * dx + dy * dy
    t = 0.0 if L2 == 0 else max(0.0, min(1.0, ((p[0] - a[0]) * dx + (p[1] - a[1]) * dy) / L2))
    return math.hypot(p[0] - (a[0] + t * dx), p[1] - (a[1] + t * dy)), t


def main():
    poles = fetch_poles()
    print(f"{len(poles)} poteaux")
    xs = [p[0] for p in poles.values()]
    ys = [p[1] for p in poles.values()]
    bb = (min(xs) - 100, min(ys) - 100, max(xs) + 100, max(ys) + 100)

    sides = []
    for f in json.loads(get(GEOBASE_DOUBLE))["features"]:
        g = f["geometry"]
        lines = g["coordinates"] if g["type"] == "MultiLineString" else [g["coordinates"]]
        pts = [to_xy(c[0], c[1]) for ln in lines for c in ln]
        if not any(bb[0] <= x <= bb[2] and bb[1] <= y <= bb[3] for x, y in pts):
            continue
        pts = simplify(pts, SIMPLIFY_M)
        cum = [0.0]
        for i in range(1, len(pts)):
            cum.append(cum[-1] + math.dist(pts[i - 1], pts[i]))
        pr = f["properties"]
        sides.append({"id": pr["COTE_RUE_ID"], "nom": f'{pr.get("TYPE_F") or ""} {pr.get("NOM_VOIE") or ""}'.strip(),
                      "pts": pts, "cum": cum})
    print(f"{len(sides)} côtés de rue dans la zone")

    G = 25
    grid = defaultdict(list)
    for si, s in enumerate(sides):
        for i in range(len(s["pts"]) - 1):
            (x1, y1), (x2, y2) = s["pts"][i], s["pts"][i + 1]
            for gx in range(int(min(x1, x2) // G), int(max(x1, x2) // G) + 1):
                for gy in range(int(min(y1, y2) // G), int(max(y1, y2) // G) + 1):
                    grid[(gx, gy)].append((si, i))

    snapped = {}
    for pid, p in poles.items():
        gx, gy = int(p[0] // G), int(p[1] // G)
        best = None
        for ix in range(gx - 1, gx + 2):
            for iy in range(gy - 1, gy + 2):
                for si, i in grid.get((ix, iy), ()):
                    s = sides[si]
                    d, t = project(p, s["pts"][i], s["pts"][i + 1])
                    if best is None or d < best[0]:
                        best = (d, si, s["cum"][i] + t * (s["cum"][i + 1] - s["cum"][i]))
        if best and best[0] <= MAX_SNAP_M:
            snapped[pid] = (best[1], best[2])
    print(f"{len(snapped)} poteaux rattachés à un côté de rue (≤ {MAX_SNAP_M} m)")

    used = sorted({si for si, _ in snapped.values()})
    remap = {si: k for k, si in enumerate(used)}
    out = {
        "source": "Géobase double + Signalisation (stationnement sur rue), Ville de Montréal",
        "cotes": [{"id": sides[si]["id"], "nom": sides[si]["nom"],
                   "c": [[round(v, 6) for v in to_ll(*pt)] for pt in sides[si]["pts"]]} for si in used],
        "poteaux": {pid: [remap[si], round(a, 1)] for pid, (si, a) in snapped.items()},
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, separators=(",", ":"))
    print(f"Écrit {OUT} ({os.path.getsize(OUT) // 1024} Ko, {len(used)} côtés)")


if __name__ == "__main__":
    main()
