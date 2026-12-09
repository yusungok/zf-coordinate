"""Reproduce within-series contrasts from Averdunk et al., Table 1. Python 3.9+."""
import argparse
import csv
from itertools import combinations
from math import isfinite, log
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HC = 1239.841984  # eV nm


def load(path):
    with path.open(encoding="utf-8", newline="") as f:
        rows = list(csv.DictReader(f))
    indexed = {}
    for row in rows:
        for name in ("lambda_nm", "half_life_h", "reported_pm_h", "thermal_C"):
            row[name] = float(row[name])
            if not isfinite(row[name]):
                raise ValueError(f"Nonfinite {name} in {row['id']}")
        if min(row["lambda_nm"], row["half_life_h"]) <= 0 or row["id"] in indexed:
            raise ValueError(f"Invalid measurement or duplicate ID {row['id']}")
        indexed[row["id"]] = row
    return indexed


def compare(rows, kind):
    # Order: reference, edit A, edit B, both edits.
    base, a, b, ab = rows
    same_temp = len({row["thermal_C"] for row in rows}) == 1
    optical = sum(sign * HC / row["lambda_nm"] for sign, row in zip((1,-1,-1,1), rows))
    result = dict(design=kind, base=base["id"], A=a["id"], B=b["id"], AB=ab["id"],
                  optical_interaction_eV=round(optical, 6), thermal_status="mixed_temperature",
                  predicted_additive_h="", observed_h=ab["half_life_h"], interaction_ln_k="")
    if same_temp:
        predicted = a["half_life_h"] * b["half_life_h"] / base["half_life_h"]
        result.update(thermal_status="matched", predicted_additive_h=round(predicted, 5),
                      interaction_ln_k=round(log(predicted / ab["half_life_h"]), 6))
    return result


def analyze(index):
    grid = {(r["position"], r["group"]): r for r in index.values() if r["group"]}
    output = []
    for p, q in combinations(("o", "m", "p"), 2):
        for g, h in combinations(("Me", "Et", "iPr", "tBu"), 2):
            output.append(compare([grid[p,g], grid[q,g], grid[p,h], grid[q,h]], "position_x_group"))
    for ids, name in [(("4a","4f","4f","4p"), "symmetric_3_5_Me"),
                      (("4a","4b","4b","4n"), "symmetric_2_6_Me"),
                      (("4a","4j","4n","4o"), "para_Me_x_ortho_pair")]:
        output.append(compare([index[i] for i in ids], name))
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=ROOT / "results")
    args = parser.parse_args()
    rows = analyze(load(ROOT / "data/averdunk_table1.csv"))
    args.out.mkdir(parents=True, exist_ok=True)
    target = args.out / "contrasts.csv"
    with target.open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    print(f"{len(rows)} descriptive contrasts from one scaffold -> {target}")
    for row in rows:
        if row["design"].startswith("symmetric"):
            print(row["design"], row["thermal_status"], row["predicted_additive_h"], row["observed_h"])


if __name__ == "__main__":
    main()
