"""The program reads the addresses of all returnees with a known region -> ADDRESSES/readings.pq (private).

For every person, addresses of the year of return are searched for the former institutions, and addresses printed
before the move for the institutions of the return. Columns, for the first and (ending _c) the corrected rule:
  former_L, former_group_L     a former institution, or a member of its group, is named in the year of return
  new_before, new_group_before an institution of the return, or a member of its group, is named before the move
  new_L, former_before         each side names its own institution (first rule only)
  former_itself_L              a former institution itself is named, assigned to the address or not (corrected rule)
"""

import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np
import pandas as pd

sys.path[:0] = [str(Path(__file__).resolve().parents[1]), str(Path(__file__).resolve().parents[1] / "analysis")]
from common import SAMPLES, Links, institutions, movers, returns, sample
from program import Program, capitals
from program_corrected import find, named_corrected, split

from settings import ADDRESSES


def everyone():
    """returnees of both samples with their route, and their institutions"""
    returned = returns(movers())
    d = pd.concat([sample(returned, name) for name in SAMPLES], ignore_index=True)
    x = institutions(d)
    same = (d.p0 == d.p1).values
    d["route"] = np.where(same & Links(d, x, "identifier").O, "O", np.where(same, "A", "D"))
    return d, x


def read(part, parts):
    d, x = everyone()
    program = Program()
    q = pd.read_parquet(ADDRESSES / "key_years.pq")
    q = q[q.raw.fillna("").str.strip().ne("") & q.when.isin(["old", "L"])]
    d = d.iloc[part::parts]
    printed = {k: g for k, g in q[q.a.isin(d.a)].groupby(["a", "when"])}
    former_of = x[x.old].groupby("a").i.agg(set).to_dict()
    new_of = x[x.new].groupby("a").i.agg(set).to_dict()
    known, itself, out = {}, {}, []

    def corrected(wanted, address, assigned):
        key = (tuple(sorted(wanted)), address, tuple(sorted(assigned)))
        if key not in known:
            known[key] = named_corrected(program.names, wanted, address, list(assigned), program.city)
        return known[key]

    def printed_itself(i, address):
        if (i, address) not in itself:
            acronyms = program.names.acronyms.get(i) or set()
            itself[i, address] = bool(find(program.names, i, split(address), program.city.get(i)) or acronyms & capitals(address))
        return itself[i, address]

    for a, route, region in zip(d.a, d.route, d.p1):
        before, after = printed.get((a, "old")), printed.get((a, "L"))
        strings = [list(g.raw.unique()) if g is not None else [] for g in (before, after)]
        former = former_of[a]
        new = {i for i in new_of[a] if program.region.get(i) == region} or new_of[a]
        former_group, new_group = program.group(former), program.group(new)
        r = dict(a=a, route=route, with_address_L=bool(strings[1]))
        r["former_L"], r["former_group_L"] = program.any(former, strings[1]), program.any(former_group, strings[1])
        r["new_before"], r["new_group_before"] = program.any(new, strings[0]), program.any(new_group, strings[0])
        r["new_L"], r["former_before"] = program.any(new, strings[1]), program.any(former, strings[0])
        r["same_group"] = bool({program.family.get(i, -i) for i in former} & {program.family.get(i, -i) for i in new})
        for g, wanted, group, own, name, name_group in (
            (after, former, former_group, new, "former_L_c", "former_group_L_c"),
            (before, new, new_group, former, "new_before_c", "new_group_before_c"),
        ):
            pairs = [(raw, [int(i) for i in inst]) for raw, inst in zip(g.raw, g.inst)] if g is not None else []
            r[name] = any(corrected(wanted, raw, inst) for raw, inst in pairs)
            others = set(group) - own  # members of the group that are not one of the person's institutions on this side
            r[name_group] = route != "O" and any(
                corrected(others, raw, [i for i in inst if i not in set(group) or i in own]) for raw, inst in pairs
            )
        r["former_itself_L"] = route == "O" and any(printed_itself(i, raw) for raw in strings[1] for i in former)
        out.append(r)
    return pd.DataFrame(out)


if __name__ == "__main__":
    parts = int(sys.argv[1]) if len(sys.argv) > 1 else 6
    with ProcessPoolExecutor(parts) as pool:
        t = pd.concat(pool.map(read, range(parts), [parts] * parts), ignore_index=True)
    t.to_parquet(ADDRESSES / "readings.pq", compression="zstd", index=False)
    print("people", len(t), "with an address in the year of return", int(t.with_address_L.sum()))
