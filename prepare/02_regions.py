"""Step 2. Country and region (first-level administrative unit, ADM1) of every OpenAlex institution.

The region comes from the GeoNames city of the institution, or from its exact point when the city number is missing.
For eight large countries it is compared with official boundaries (NUTS, geoBoundaries); institutions where the two
sources disagree get no region. Hong Kong and Macao are treated as separate systems.

Writes WORK/compact/institution_region.pq and WORK/codes.json.
"""

import json
import sys
from pathlib import Path

import geopandas as gpd
import pandas as pd
import shapely

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from settings import GEOGRAPHY, WORK

t = pd.read_parquet(WORK / "compact" / "institutions.pq")
geo = pd.json_normalize(t.geo.apply(lambda g: g or {}))
q = pd.DataFrame(
    dict(
        i=t.id.str[22:].astype("int64"),
        name=t.display_name,
        cc=t.country_code,
        state=geo.region.values,
        gid=pd.to_numeric(geo.geonames_city_id).astype("Int64").values,
        city=geo.city.values,
        lon=geo.longitude.astype(float).values,
        lat=geo.latitude.astype(float).values,
        n=t.works_count,
        kind=t.type,
        ror=t.ror,
    )
)
assert q.i.is_unique
china = q.cc == "CN"
hong_kong = q.gid.isin([1819729, 1818920, 1818209, 1818673, 1818379, 1818446, 1819050]) | q.state.eq("Hong Kong") | q.city.eq("Hong Kong")
macao = q.gid.eq(1821274).fillna(False) | q.state.isin(["Macao", "Macau"]) | q.city.isin(["Macao", "Macau"])
q.loc[china & hong_kong, "cc"] = "HK"
q.loc[china & macao, "cc"] = "MO"

# GeoNames: cities with more than 500 inhabitants and names of the first-level units
g = pd.read_csv(
    GEOGRAPHY / "cities500.zip",
    sep="\t",
    header=None,
    quoting=3,
    keep_default_na=False,
    usecols=[0, 4, 5, 8, 10],
    dtype={0: "int64", 4: float, 5: float, 8: str, 10: str},
)
g.columns = ["gid", "lat", "lon", "cc", "unit"]
r = pd.read_csv(
    GEOGRAPHY / "admin1CodesASCII.txt", header=None, sep="\t", quoting=3, keep_default_na=False, names=["region", "name", "ascii", "gid"]
)
g["region"] = g.cc + "." + g.unit
g = g[g.region.isin(r.region)].reset_index(drop=True)
q = q.merge(
    g[["gid", "cc", "region"]].rename(columns={"region": "by_city"}).astype({"gid": "Int64"}), how="left", on=["gid", "cc"], validate="m:1"
)
for x in (q, g):
    x["point"] = x.cc + "_" + x.lat.round(4).astype(str) + "_" + x.lon.round(4).astype(str)
points = g.groupby("point").region.agg(["first", "nunique"])
q["by_point"] = q.point.map(points.loc[points["nunique"] == 1, "first"])

# boundaries: a polygon stands for the GeoNames unit in which at least 95 % of its cities lie
ASSIGNED = {  # polygons whose name settles the unit but which hold too few cities for the rule
    "CN": {
        "Anhui Province": "CN.01",
        "Guangxi Zhuang Autonomous Region": "CN.16",
        "Guizhou Province": "CN.18",
        "Hebei Province": "CN.10",
        "Hunan Province": "CN.11",
        "Sichuan Province": "CN.32",
        "Xinjiang Uyghur Autonomous Region": "CN.13",
    },
    "KR": {
        "Busan": "KR.10",
        "Daegu": "KR.15",
        "Daejeon": "KR.19",
        "Gangwon": "KR.06",
        "Gyeonggi": "KR.13",
        "Incheon": "KR.12",
        "North Chungcheong": "KR.05",
        "North Gyeongsang": "KR.14",
        "North Jeolla": "KR.03",
        "Sejong": "KR.22",
        "Seoul": "KR.11",
        "South Gyeongsang": "KR.20",
        "South Jeolla": "KR.16",
        "Ulsan": "KR.21",
    },
    "ES": {"ES63": "ES.CE", "ES64": "ES.ML"},
    "IN": {"Chandigarh": "IN.05", "Mizoram": "IN.31", "Nagaland": "IN.20", "Puducherry": "IN.22"},
}
q["by_boundary"] = None
for cc, source in {"CN": "CHN", "IN": "IND", "JP": "JPN", "KR": "KOR", "DE": 1, "FR": 1, "ES": 2, "IT": 2}.items():
    if isinstance(source, int):
        shapes = gpd.read_file(GEOGRAPHY / f"NUTS_RG_01M_2024_4326_LEVL_{source}.geojson", engine="pyogrio")
        shapes = shapes[shapes.CNTR_CODE == cc].copy()
        shapes["key"] = shapes.NUTS_ID
    else:
        shapes = gpd.read_file(GEOGRAPHY / f"{source}_ADM1.geojson", engine="pyogrio")
        shapes["key"] = shapes.shapeName
    shapes = shapes.reset_index(drop=True)
    polygons = shapes.geometry.to_numpy()
    shapely.prepare(polygons)

    def inside(x):
        a, b = shapely.STRtree(shapely.points(x.lon, x.lat)).query(polygons, predicate="contains")
        m = pd.DataFrame({"j": x.index.to_numpy()[b], "key": shapes.key.to_numpy()[a]})
        return m[~m.j.duplicated(keep=False)].set_index("j")["key"]

    c = inside(g[g.cc == cc])
    c = pd.crosstab(c, g.loc[c.index, "region"])
    clear = (c.max(axis=1) / c.sum(axis=1) >= 0.95) & (c.max(axis=1) >= 4)
    unit = c.loc[clear].idxmax(axis=1).to_dict()
    unit.update(ASSIGNED.get(cc, {}))
    if cc == "CN":
        unit = {k: v for k, v in unit.items() if "Special Administrative" not in k and "Taiwan" not in k}
    found = inside(q[q.cc == cc])
    q.loc[found.index, "by_boundary"] = found.map(unit)

names = q.by_city.fillna(q.by_point)
conflict = (names.notna() & q.by_boundary.notna() & (names != q.by_boundary)) | (
    q.by_city.notna() & q.by_point.notna() & (q.by_city != q.by_point)
)
q["region"] = names.fillna(q.by_boundary).mask(conflict)
country = {c: k + 1 for k, c in enumerate(sorted(q.cc.dropna().unique()))}
region = {c: k + 1 for k, c in enumerate(sorted(r.region.unique()))}
q["cid"] = q.cc.map(country).fillna(0).astype("int16")
q["rid"] = q.region.map(region).fillna(0).astype("int16")
# region used in the study: named by GeoNames, not only by a boundary
q["rprimary"] = q.rid.where(names.notna() & ~conflict, 0).astype("int16")
q = q.sort_values("n", ascending=False, kind="stable")
q[["i", "name", "cc", "city", "lon", "lat", "kind", "ror", "cid", "rid", "rprimary"]].to_parquet(
    WORK / "compact" / "institution_region.pq", index=False
)
(WORK / "codes.json").write_text(json.dumps(dict(country=country, region=region)))
print("institutions", len(q), "with a region", int((q.rprimary > 0).sum()))
