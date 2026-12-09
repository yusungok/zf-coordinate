"""Enumerate distinct two-site substitution cycles in a manually verified panel."""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

from run_pilot import compare


def cycles(path):
    groups = defaultdict(dict)
    with path.open(encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            # panel_id fixes the scaffold, the atom-mapped site pair and background substitutions.
            fields = ("source", "panel_id", "solvent", "thermal_C", "band", "kinetic_direction",
                      "site1_group", "site2_group", "id")
            if any(not r[field].strip() for field in fields):
                raise ValueError("Missing condition or site annotation")
            for field in ("thermal_C", "lambda_nm", "half_life_h"):
                from math import isfinite
                r[field] = float(r[field])
                if not isfinite(r[field]) or (field != "thermal_C" and r[field] <= 0):
                    raise ValueError(f"Invalid {field}")
            key = tuple(r[field] for field in fields[:6])
            sites = (r["site1_group"], r["site2_group"])
            if sites in groups[key]:
                raise ValueError(f"Resolve duplicate before counting: {key}, {sites}")
            groups[key][sites] = r
    results = []
    for key, panel in groups.items():
        for (a,b), both in panel.items():
            if "H" in (a,b) or not all(x in panel for x in [("H","H"), (a,"H"), ("H",b)]):
                continue
            four = [panel["H","H"], panel[a,"H"], panel["H",b], both]
            if len({r["id"] for r in four}) != 4:
                raise ValueError("Symmetry-repeated compound in distinct-site panel")
            results.append(dict(source=key[0],panel_id=key[1], solvent=key[2], thermal_C=key[3],
                                band=key[4], kinetic_direction=key[5],
                                **compare(four, "distinct_two_site")))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv_file", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    rows = cycles(args.csv_file)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fields = ("source panel_id solvent thermal_C band kinetic_direction design base A B AB "
              "optical_interaction_eV thermal_status predicted_additive_h observed_h interaction_ln_k").split()
    with args.out.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} complete observed four-compound cycles.")
