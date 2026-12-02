"""Associe chaque poteau de stationnement à son côté de rue (Géobase double).

Produit data/cotes-ahuntsic.json, lu par troncons.html :
  {"cotes": [{"id": COTE_RUE_ID, "nom": "...", "c": [[lat, lon], ...],
              "r": [[debut_m, fin_m], ...],    # entrées de ruelles le long du côté
              "m": [[debut_m, fin_m, type], ...]}, ...],   # marges de 5 m ("i" intersection, "b" borne)
   "marges": [[type, [[lat, lon], ...]], ...],   # marges de 5 m des côtés sans poteau
   "bornes": [[lat, lon], ...]}                  # bornes d'incendie
   "poteaux": {"POTEAU_ID_POT": [index_du_cote, distance_le_long_du_cote_en_m], ...}}

Les côtés de rue de la Géobase double vont d'une intersection à l'autre et
s'arrêtent avant le croisement. Un tronçon tracé le long d'un seul côté ne
traverse donc jamais une rue transversale.

Les entrées de ruelles viennent du jeu « Condition des ruelles » (polygones,
inspection 2019, en MTM zone 8). La conversion MTM -> GPS est ajustée sur les
poteaux de signalisation, qui ont les deux systèmes (erreur ~ 5 cm).

Les marges de 5 m (Code de la sécurité routière, art. 386) sont mesurées à
partir du contour réel des intersections (Base de données des actifs de
voirie, « Intersection »), le long de chaque côté de rue.

Usage : python3 scripts/build_cotes.py   (bibliothèque standard seulement)
"""
import csv
import io
import json
import math
import os
import urllib.parse
import urllib.request
import zipfile
from collections import defaultdict

ARROND = "Ahuntsic - Cartierville"
Q = "Ahuntsic"
SIGNS_RESOURCE = "7f1d4ae9-1a12-46d7-953e-6b9c18c78680"
GEOBASE_DOUBLE = ("https://donnees.montreal.ca/dataset/88493b16-220f-4709-b57b-1ea57c5ba405/"
                  "resource/16f7fa0a-9ce6-4b29-a7fc-00842c593927/download/gbdouble.json")
RUELLES = ("https://donnees.montreal.ca/dataset/647d5c48-17d1-41c8-957e-4af4eab35b7e/"
           "resource/1c29747e-4960-446a-8ecc-087ab0cbdab2/download/condition-ruelles-2019.geojson")
RUELLE_MAX_M = 12.0   # distance max entre la bouche d'une ruelle et le côté de rue
RUELLE_MAX_LARG = 30.0
INTERSECTIONS = ("https://donnees.montreal.ca/dataset/a2810949-7335-49e2-84af-1c5da4ff6342/"
                 "resource/e24cf81c-771f-45a4-a84e-8b1828153789/download/voi_intersection_s_n12_geojson.zip")
BORNES = ("https://donnees.montreal.ca/dataset/cb4de65e-138b-4936-9d5c-2d9a0bc9b4ce/"
          "resource/75d2f1e2-b88d-4784-87df-5e7fc1e491a9/download/aqu_borneincendie_p.csv")
MARGE_M = 5.0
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
        "fields": "POTEAU_ID_POT,Longitude,Latitude,NOM_ARROND,X,Y", "records_format": "csv",
    })
    res = json.loads(get("https://donnees.montreal.ca/api/3/action/datastore_search?" + params))["result"]
    poles, samples = {}, []
    for pid, lon, lat, arr, X, Y in csv.reader(io.StringIO(res["records"])):
        if arr != ARROND:
            continue
        try:
            poles[pid] = to_xy(float(lon), float(lat))
            samples.append((float(X), float(Y), float(lat), float(lon)))
        except ValueError:
            pass
    return poles, samples


def fit_mtm(samples):
    """Quadratic fit MTM8 (X, Y) -> (lat, lon) over the area. Returns a converter to local meters."""
    X0 = sum(p[0] for p in samples) / len(samples)
    Y0 = sum(p[1] for p in samples) / len(samples)
    feats = lambda x, y: (lambda u, v: [1, u, v, u * u, u * v, v * v])((x - X0) / 1000, (y - Y0) / 1000)

    def solve(A, b):
        n = len(A[0])
        M = [[sum(r[i] * r[j] for r in A) for j in range(n)] + [sum(r[i] * bb for r, bb in zip(A, b))] for i in range(n)]
        for i in range(n):
            piv = max(range(i, n), key=lambda r: abs(M[r][i]))
            M[i], M[piv] = M[piv], M[i]
            for r in range(n):
                if r != i:
                    f = M[r][i] / M[i][i]
                    M[r] = [a - f * c for a, c in zip(M[r], M[i])]
        return [M[i][n] / M[i][i] for i in range(n)]

    A = [feats(p[0], p[1]) for p in samples]
    cl = solve(A, [p[2] for p in samples])
    co = solve(A, [p[3] for p in samples])

    def conv(x, y):
        f = feats(x, y)
        return to_xy(sum(a * b for a, b in zip(co, f)), sum(a * b for a, b in zip(cl, f)))
    return conv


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
    poles, samples = fetch_poles()
    mtm = fit_mtm(samples)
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

    # Which side of each curb line the sidewalk is on (where the poles stand)
    offs = defaultdict(list)
    for pid, (si, a) in snapped.items():
        s = sides[si]
        best = None
        for i in range(len(s["pts"]) - 1):
            d, t = project(poles[pid], s["pts"][i], s["pts"][i + 1])
            if best is None or d < best[0]:
                (x1, y1), (x2, y2) = s["pts"][i], s["pts"][i + 1]
                best = (d, math.copysign(1, (x2 - x1) * (poles[pid][1] - y1) - (y2 - y1) * (poles[pid][0] - x1)))
        offs[si].append(best[1])
    walk = {si: (1 if sum(v) >= 0 else -1) for si, v in offs.items()}

    # Alley mouths: parts of an alley polygon close to a curb line, on its sidewalk side
    mouths = defaultdict(list)
    n_alleys = 0
    for f in json.loads(get(RUELLES))["features"]:
        if "Ahuntsic" not in (f["properties"].get("arrondissement") or "") or not f["geometry"]:
            continue
        n_alleys += 1
        rings = f["geometry"]["coordinates"] if f["geometry"]["type"] == "Polygon" else [r for poly in f["geometry"]["coordinates"] for r in poly]
        dense = []
        for ring in rings:
            ring = [mtm(c[0], c[1]) for c in ring]
            for a, b in zip(ring, ring[1:]):
                n = max(1, int(math.dist(a, b)))
                dense += [(a[0] + (b[0] - a[0]) * k / n, a[1] + (b[1] - a[1]) * k / n) for k in range(n)]
        hits = defaultdict(list)
        for q in dense:
            gx, gy = int(q[0] // G), int(q[1] // G)
            for ix in range(gx - 1, gx + 2):
                for iy in range(gy - 1, gy + 2):
                    for si, i in grid.get((ix, iy), ()):
                        if si not in walk:
                            continue
                        s = sides[si]
                        (x1, y1), (x2, y2) = s["pts"][i], s["pts"][i + 1]
                        d, t = project(q, (x1, y1), (x2, y2))
                        side = math.copysign(1, (x2 - x1) * (q[1] - y1) - (y2 - y1) * (q[0] - x1))
                        if d <= RUELLE_MAX_M and side == walk[si] and 0 < t < 1:
                            hits[si].append(s["cum"][i] + t * (s["cum"][i + 1] - s["cum"][i]))
        for si, al in hits.items():
            a, b = min(al), max(al)
            if b - a <= RUELLE_MAX_LARG:
                mouths[si].append((round(a, 1), round(b, 1)))
    print(f"{n_alleys} ruelles, {sum(len(v) for v in mouths.values())} entrées de ruelle sur un côté de rue")

    # 5 m margins: parts of each curb line within 5 m of an intersection polygon (outside it)
    with zipfile.ZipFile(io.BytesIO(get(INTERSECTIONS))) as zf:
        name = next(n for n in zf.namelist() if n.lower().endswith("json"))
        inter_feats = json.loads(zf.read(name))["features"]
    polys = []
    for f in inter_feats:
        if "Ahuntsic" not in (f["properties"].get("PROPRIETAIRE_REF") or "") or not f["geometry"]:
            continue
        rings = f["geometry"]["coordinates"] if f["geometry"]["type"] == "Polygon" else [r[0] for r in f["geometry"]["coordinates"]]
        P = [to_xy(c[0], c[1]) for c in rings[0]]
        polys.append((P, min(x for x, _ in P), min(y for _, y in P), max(x for x, _ in P), max(y for _, y in P)))
    print(f"{len(polys)} intersections")

    def inside(q, P):
        n = False
        for (x1, y1), (x2, y2) in zip(P, P[1:] + P[:1]):
            if (y1 > q[1]) != (y2 > q[1]) and q[0] < x1 + (q[1] - y1) * (x2 - x1) / (y2 - y1):
                n = not n
        return n

    def dist_poly(q, P):
        if inside(q, P):
            return 0.0
        return min(project(q, a, b)[0] for a, b in zip(P, P[1:] + P[:1]))

    def point_at(s, m):
        i = 1
        while i < len(s["cum"]) - 1 and s["cum"][i] < m:
            i += 1
        (x1, y1), (x2, y2) = s["pts"][i - 1], s["pts"][i]
        L = (s["cum"][i] - s["cum"][i - 1]) or 1e-9
        t = (m - s["cum"][i - 1]) / L
        return (x1 + t * (x2 - x1), y1 + t * (y2 - y1))

    PG = 60
    pgrid = defaultdict(list)
    for k, (P, x0, y0, x1, y1) in enumerate(polys):
        for gx in range(int((x0 - 6) // PG), int((x1 + 6) // PG) + 1):
            for gy in range(int((y0 - 6) // PG), int((y1 + 6) // PG) + 1):
                pgrid[(gx, gy)].append(k)
    margins = defaultdict(list)
    STEP = 0.5
    for si, s in enumerate(sides):
        xs = [x for x, _ in s["pts"]]
        ys = [y for _, y in s["pts"]]
        cand = {k for gx in range(int(min(xs) // PG), int(max(xs) // PG) + 1)
                for gy in range(int(min(ys) // PG), int(max(ys) // PG) + 1) for k in pgrid.get((gx, gy), ())}
        total = s["cum"][-1]
        flags = {}
        for k in cand:
            P, x0, y0, x1, y1 = polys[k]
            if max(xs) < x0 - 6 or min(xs) > x1 + 6 or max(ys) < y0 - 6 or min(ys) > y1 + 6:
                continue
            al = []
            for v in P:
                d = None
                for i in range(len(s["pts"]) - 1):
                    dd, t = project(v, s["pts"][i], s["pts"][i + 1])
                    if d is None or dd < d[0]:
                        d = (dd, s["cum"][i] + t * (s["cum"][i + 1] - s["cum"][i]))
                al.append(d[1])
            a0, a1 = max(0.0, min(al) - MARGE_M - 1), min(total, max(al) + MARGE_M + 1)
            m = a0
            while m <= a1:
                key = round(m / STEP)
                if flags.get(key) != "in":
                    d = dist_poly(point_at(s, m), P)
                    if d == 0:
                        flags[key] = "in"
                    elif d <= MARGE_M:
                        flags[key] = "near"
                m += STEP
        run = None
        for key in sorted(flags) + [None]:
            if key is not None and flags[key] == "near" and run and key == run[1] + 1:
                run[1] = key
                continue
            if run and (run[1] - run[0]) * STEP >= 0.5:
                margins[si].append((round(run[0] * STEP, 1), round(min(total, run[1] * STEP), 1), "i"))
            run = [key, key] if key is not None and flags[key] == "near" else None
    print(f"{sum(len(v) for v in margins.values())} marges de {MARGE_M:g} m aux intersections")

    # Fire hydrants near the borough's intersections, with 5 m on each side along the curb
    bornes = []
    for r in csv.DictReader(io.StringIO(get(BORNES).decode("utf-8-sig"))):
        if r.get("STATUT_ACTIF") != "EXISTANT":
            continue
        try:
            lat, lon = float(r["LATITUDE"]), float(r["LONGITUDE"])
        except (TypeError, ValueError):
            continue
        q = to_xy(lon, lat)
        if not (bb[0] <= q[0] <= bb[2] and bb[1] <= q[1] <= bb[3]):
            continue
        gx, gy = int(q[0] // PG), int(q[1] // PG)
        near_ac = any(math.dist(q, ((polys[k][1] + polys[k][3]) / 2, (polys[k][2] + polys[k][4]) / 2)) < 150
                      for ix in range(gx - 2, gx + 3) for iy in range(gy - 2, gy + 3) for k in pgrid.get((ix, iy), ()))
        if not near_ac:
            continue
        bornes.append([round(lat, 6), round(lon, 6)])
        best = None
        for ix in range(int(q[0] // G) - 1, int(q[0] // G) + 2):
            for iy in range(int(q[1] // G) - 1, int(q[1] // G) + 2):
                for si, i in grid.get((ix, iy), ()):
                    sd = sides[si]
                    d, t = project(q, sd["pts"][i], sd["pts"][i + 1])
                    if best is None or d < best[0]:
                        best = (d, si, sd["cum"][i] + t * (sd["cum"][i + 1] - sd["cum"][i]))
        if best and best[0] <= MAX_SNAP_M:
            d, si, a = best
            margins[si].append((round(max(0.0, a - MARGE_M), 1), round(min(sides[si]["cum"][-1], a + MARGE_M), 1), "b"))
    print(f"{len(bornes)} bornes d'incendie")

    used = sorted({si for si, _ in snapped.values()})
    used_set = set(used)
    remap = {si: k for k, si in enumerate(used)}
    out = {
        "source": "Géobase double + Signalisation (stationnement sur rue), Ville de Montréal",
        "cotes": [{"id": sides[si]["id"], "nom": sides[si]["nom"],
                   "c": [[round(v, 6) for v in to_ll(*pt)] for pt in sides[si]["pts"]],
                   **({"r": sorted(mouths[si])} if mouths.get(si) else {}),
                   **({"m": margins[si]} if margins.get(si) else {})} for si in used],
        "marges": [[t, [[round(v, 6) for v in to_ll(*point_at(sides[si], m))] for m in sorted({a, b, *[c for c in sides[si]["cum"] if a < c < b]})]]
                   for si in sorted(margins) if si not in used_set for a, b, t in margins[si]],
        "bornes": bornes,
        "poteaux": {pid: [remap[si], round(a, 1)] for pid, (si, a) in snapped.items()},
    }
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", encoding="utf-8") as fh:
        json.dump(out, fh, ensure_ascii=False, separators=(",", ":"))
    print(f"Écrit {OUT} ({os.path.getsize(OUT) // 1024} Ko, {len(used)} côtés)")


if __name__ == "__main__":
    main()
