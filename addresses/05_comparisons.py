"""The main comparisons after the printed addresses have been read
-> results/printed_addresses.csv, printed_address_readings.csv, former_institution_in_address.csv

Readers: program (rule fixed before these cases were read), model (AI model), corrected (corrected program, groups of
organisations count as one) and corrected_names (corrected program, only the institutions themselves count).
A return through another institution (route A) is read as
  same            one side names an institution of the other side
  different       not same, and each side names its own institution
  not readable    everything else
Versions of the comparison of hubs: a  only "different" counts as route A; b  "not readable" counts too; c  people whose
addresses are not readable are left out. In C1 and C2 groups of organisations count as one, and cases read as same or not
readable count as returns to the former institution (a); in version c only people whose addresses can be read on both sides
are used, whatever their route.
"""

import sys
from pathlib import Path

sys.path[:0] = [str(Path(__file__).resolve().parents[1]), str(Path(__file__).resolve().parents[1] / "analysis")]
from common import *

from settings import ADDRESSES

READERS = ("program", "model", "corrected", "corrected_names")
readings = pd.read_parquet(ADDRESSES / "readings.pq").set_index("a")
model = pd.read_csv(ADDRESSES / "model.csv").set_index("a").outcome
returned = returns(movers())


def outcome(reader, t):
    """same, different or not readable for the rows of t"""
    if reader == "model":
        return pd.Series(t.index).map(model).fillna("not readable").values
    if reader == "program":
        same = t.former_group_L | t.new_group_before
    else:
        same = t.former_L_c | t.new_before_c
        if reader == "corrected":
            same = same | t.former_group_L_c | t.new_group_before_c | t.same_group
    return np.where(same, "same", np.where(t.new_L & t.former_before, "different", "not readable"))


def change_with_time(d, use, stay, links, seed=70):
    """as in main_comparisons.py; stay: no return to the former institution, everybody else counts as such a return"""
    S = (d.p0 == d.p1).values
    cells = []
    for q, (key, g) in enumerate(d[use].groupby(["orig", "period", "field", "late"], sort=True)):
        ids = g.index.values
        institution = 1 - stay[ids].mean() - links.pairs(ids).mean()
        rest = ids[stay[ids]]
        region = np.nan
        if len(rest) >= 2:
            p0, p1 = (d[c].values[rest].astype(np.int64) for c in ("p0", "p1"))
            region = S[rest].mean() - exchange(links.pairs(rest), p0, p1, SWEEPS, BURN, seed + q).mean()
        cells.append((*key, len(rest), 100 * institution, 100 * region))
    t = pd.DataFrame(cells, columns=["orig", "period", "field", "late", "n", "institution", "region"])
    t = t.pivot(index=["orig", "period", "field"], columns="late", values=["n", "institution", "region"])
    t = t[(t[("n", 0)] >= 2) & (t[("n", 1)] >= 2)]
    return t, np.minimum(t[("n", 0)], t[("n", 1)]).values


counts = []
for name in SAMPLES:
    d = sample(returned, name)
    x = institutions(d)
    d["late"] = (d.k >= 6).astype(int)
    S, hub = (d.p0 == d.p1).values, (d.h0 == 1).values
    identifier, group = Links(d, x, "identifier"), Links(d, x, "group")
    O, A = identifier.O & S, S & ~identifier.O
    t = readings.loc[d.a]
    readable = (t.former_before & t.new_L).values
    for reader in READERS:
        read = np.full(len(d), "", dtype=object)
        read[A] = outcome(reader, t[A])
        same, different, unclear = (read == k for k in ("same", "different", "not readable"))
        for label, m in (("all", A), ("hub", A & hub), ("other", A & ~hub), ("early", A & (d.k <= 5)), ("late", A & (d.k >= 6))):
            if m.sum():
                r = dict(sample=name, reader=reader, group=label, n=int(m.sum()))
                for k, y in (("same", same), ("different", different), ("not_readable", unclear)):
                    r[k], r["share_" + k] = int((y & m).sum()), 100 * (y & m).sum() / m.sum()
                counts.append(r)
        # hubs and other regions
        everyone = np.ones(len(d), bool)
        for version, y, use, what in (
            ("a", different, everyone, "not counted"),
            ("b", different | unclear, everyone, "counted"),
            ("c", different, ~unclear, "left out"),
        ):
            stat, level, z = hub_difference(d[use].reset_index(drop=True), y[use])
            note = "other %.2f hub %.2f" % tuple(level)
            quantity = "return through a different organisation, hubs minus other regions; not readable: " + what
            id = f"address.C3.{reader}.{version}.{name}"
            add(id, quantity, name, "identifier", stat, len(z), int(z._y.sum()), note=note, full=version == "a")
        # region without the institution, and change with time
        for version in "ac" if reader == "program" else "a":
            stay = ~(O | same | unclear) & ~group.O  # groups count as one organisation here
            use = everyone
            if version == "c":
                stay, use = stay & (readable | different), readable | different | same
            what = "not readable = former institution" if version == "a" else "only people whose addresses can be read"
            e = expected_region(d, stay, ["orig", "period", "field"], group.pairs, seed=41)
            u = ~np.isnan(e)
            stat = Stat(d.orig[u], 100 * (S[u] - e[u]), np.ones(u.sum()))
            note = "observed %.2f expected %.2f" % (100 * S[u].mean(), 100 * e[u].mean())
            quantity = "regional return without the former organisation, observed minus expected, " + what
            id = f"address.C1.{reader}.{version}.{name}"
            add(id, quantity, name, "group", stat, int(u.sum()), int(S[u].sum()), note=note, full=version == "a")
            if name != "main":
                continue
            c, w = change_with_time(d, use, stay, group)
            country, people_in_use = c.index.get_level_values(0), int(c["n"].sum().sum())
            change = {k: (c[(k, 1)] - c[(k, 0)]).values for k in ("institution", "region")}
            stat = Stat(country, w * (change["region"] - change["institution"]), w)
            quantity = "change in regional excess minus change in institutional excess, " + what
            add(f"address.C2.{reader}.{version}", quantity, name, "group", stat, people_in_use, len(c), full=version == "a")
            for k in ("region", "institution"):
                note = "early %.2f late %.2f" % tuple((w * c[(k, j)].values).sum() / w.sum() for j in (0, 1))
                quantity = f"change in excess for the {k}, late minus early, " + what
                add(
                    f"address.C2.{k}.{reader}.{version}",
                    quantity,
                    name,
                    "group",
                    Stat(country, w * change[k], w),
                    people_in_use,
                    len(c),
                    note=note,
                )
    if name != "main":
        continue

    # does the address in the year of return name the former institution when the database says so?
    named = O & t.former_group_L.values
    for label, m in (("all", O), ("early", O & (d.k <= 5)), ("late", O & (d.k >= 6))):
        stat = Stat(d.orig[m], 100 * named[m].astype(float), np.ones(m.sum()))
        quantity = "returns to a former institution whose address in the year of return names it or its group"
        add("address.O.named." + label, quantity, name, "identifier", stat, int(m.sum()), int(named[m].sum()), "percent")
    itself = t.former_itself_L.values[O]
    quantity = "the same, only the former institution itself, corrected program"
    add("address.O.named_itself.all", quantity, name, "identifier", n=int(O.sum()), unit="percent", value=100 * itself.mean())
    inside = A & group.O
    quantity = "returns through another institution that stay within one group: read as different organisations by the AI model"
    different = outcome("model", t[inside]) == "different"
    add("address.group.inside_different", quantity, name, "group", n=int(inside.sum()), unit="percent", value=100 * different.mean())
    years = [dict(years=k, people=int((O & (d.k == k)).sum()), named_percent=100 * named[O & (d.k == k)].mean()) for k in range(2, 11)]
    RESULTS.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(years).to_csv(RESULTS / "former_institution_in_address.csv", index=False)
    # return to the former institution counts only if the address names it
    c = d.assign(y=named.astype(float)).groupby(["orig", "period", "dom", "late"]).y.agg(["size", "mean"]).unstack().dropna()
    w = c["size"].min(axis=1).values
    stat = Stat(c.index.get_level_values(0), 100 * w * (c[("mean", 1)] - c[("mean", 0)]).values, w)
    note = "early %.1f late %.1f" % tuple(100 * (w * c[("mean", j)]).sum() / w.sum() for j in (0, 1))
    quantity = "return to a former institution that the address names, late minus early"
    add("address.time.O", quantity, name, "identifier", stat, int(c["size"].sum().sum()), len(c), note=note)
pd.DataFrame(counts).to_csv(RESULTS / "printed_address_readings.csv", index=False)
save("printed_addresses.csv")
