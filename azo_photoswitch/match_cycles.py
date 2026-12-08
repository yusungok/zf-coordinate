"""Level 3: structural designs (matched pairs, position x group squares, symmetric 3-structure cycles,
distinct 4-structure two-site cycles) over the normalized table, checked against measurement
conditions at three tiers.

Tiers (a design is 'complete' for an axis at a tier when every member molecule has a value under
one shared condition key):
  T1  same resolved primary table; thermal solvent and temperature stated and equal
  T2  same dataset and same source subset/reference label and same solvent label; temperature may be unstated
  T3  same dataset only (structural upper bound; conditions unverified)
Datasets are never mixed inside one design. Only T1 designs enter the panel_template schema,
because enumerate_cycles.py requires a numeric temperature.
"""
import csv
from collections import defaultdict
from itertools import combinations
from pathlib import Path

import numpy as np

from normalize_sources import OUT, ROOT

RESULTS = ROOT / "results"
TIERS = ("T1", "T2", "T3")


def load():
    with (OUT / "measurements.csv").open(encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    with (OUT / "molecules.csv").open(encoding="utf-8") as f:
        mols = {m["mol_id"]: m for m in csv.DictReader(f)}
    return rows, mols


def condition_key(r, tier):
    """None when the row cannot take part at this tier."""
    ds, ref = r["dataset"], r["primary_ref"]
    resolved = ds == "averdunk2026"
    if r["property"] == "E_abs":
        if not ((r["isomer"] == "E" and r["band"] == "pipi") or r["band"] == "unassigned"):
            return None
        if tier == "T1":
            return (ds, ref, "E_pipi") if resolved else None
        if tier == "T2":
            return (ds, ref if ds != "griffiths2022" else "", r["band"], r["solvent_norm"])
        return (ds, "optical")
    if tier == "T1":
        if not resolved or r["temperature_C"] == "" or r["solvent_norm"] == "미기재":
            return None
        return (ds, ref, r["solvent_norm"], float(r["temperature_C"]))
    if tier == "T2":
        if r["solvent_norm"] == "미기재":
            return None
        return (ds, ref if ds != "griffiths2022" else "", r["solvent_norm"], r["temperature_C"])
    return (ds, "thermal")


def index_values(rows):
    """values[tier][axis][mol_id][key] = list of (value, meas_id)."""
    values = {t: {"E_abs": defaultdict(lambda: defaultdict(list)), "ln_k": defaultdict(lambda: defaultdict(list))}
              for t in TIERS}
    for r in rows:
        if r["exclusion"]:
            continue
        for t in TIERS:
            k = condition_key(r, t)
            if k is not None:
                values[t][r["property"]][r["mol_id"]][k].append((float(r["value_norm"]), r["meas_id"]))
    return values


def evaluate(design_ids, coeffs, values, tier, axis):
    """Interaction (sum of coeff*value) under the first shared key, else None.
    Within-key duplicates (same structure re-listed) are averaged and reported."""
    keys = None
    for m in set(design_ids):
        ks = set(values[tier][axis].get(m, {}))
        keys = ks if keys is None else keys & ks
    if not keys:
        return None
    key = sorted(keys, key=str)[0]
    total, used = 0.0, []
    for m, c in zip(design_ids, coeffs):
        vals = values[tier][axis][m][key]
        total += c * float(np.mean([v for v, _ in vals]))
        used += [mid for _, mid in vals]
    return total, key, sorted(set(used))


def parent_of(ctx):
    """Context with its dummy turned back into H (canonical); the context itself if that fails."""
    from rdkit import Chem
    m = Chem.RWMol(Chem.MolFromSmiles(ctx))
    for a in m.GetAtoms():
        if a.GetAtomicNum() == 0:
            a.SetAtomicNum(1)
            a.SetIsotope(0)
    try:
        mol = m.GetMol()
        Chem.SanitizeMol(mol)
        return Chem.MolToSmiles(Chem.RemoveHs(mol))
    except Exception:
        return ctx


def structural_designs(mols, rows):
    """Enumerate designs over molecules that have at least one usable measurement, per dataset."""
    from azo_map import contexts, map_azo
    usable = defaultdict(set)
    for r in rows:
        if not r["exclusion"]:
            usable[r["dataset"]].add(r["mol_id"])
    designs, near_cycles = [], []
    for ds, ids in sorted(usable.items()):
        single, double, symmetric = defaultdict(dict), defaultdict(dict), {}
        for mid in sorted(ids):
            info = map_azo(mols[mid]["canonical_smiles"])
            for k, ctx, subs, labels, sym in contexts(info):
                if k == 1:
                    single[ctx].setdefault(subs[0], (mid, labels[0]))
                else:
                    symmetric[ctx] = sym
                    double[ctx].setdefault(subs, (mid, labels))
                    if sym:
                        double[ctx].setdefault(subs[::-1], (mid, labels[::-1]))
        seen = set()

        def add(kind, members, coeffs, context, note):
            ids_ = [m for m, _ in members]
            key = (kind, frozenset(ids_))
            if key in seen:
                return
            seen.add(key)
            designs.append(dict(dataset=ds, design=kind, context=context, members=ids_,
                                coeffs=coeffs, note=note, scaffold=mols[ids_[0]]["scaffold"]))

        # matched pairs: same single-site context, two substituents
        for ctx, d in single.items():
            for (s1, a), (s2, b) in combinations(sorted(d.items()), 2):
                if a[0] != b[0]:
                    add("matched_pair", [a, b], [-1, 1], ctx, f"{s1}->{s2} @ {a[1]}")
        # position x group squares: two positions of the same parent, two non-H groups at both
        from rdkit import Chem
        by_parent = defaultdict(list)
        for ctx, d in single.items():
            parent = parent_of(ctx)
            by_parent[parent].append((ctx, d))
        for parent, lst in by_parent.items():
            for (c1, d1), (c2, d2) in combinations(lst, 2):
                shared = sorted(set(d1) & set(d2) - {"H"})
                for g, h in combinations(shared, 2):
                    four = [d1[g], d2[g], d1[h], d2[h]]
                    if len({m for m, _ in four}) == 4:
                        add("position_x_group", four, [1, -1, -1, 1], parent,
                            f"{g},{h} @ {d1[g][1]} vs {d2[g][1]}")
        # two-site cycles
        for ctx, d in double.items():
            near_cycles.extend(three_corner(ds, ctx, d, symmetric.get(ctx, False)))
            s1 = sorted({a for a, _ in d})
            s2 = sorted({b for _, b in d})
            for a, a2 in combinations(s1, 2):
                for b, b2 in combinations(s2, 2):
                    corners = [(a, b), (a2, b), (a, b2), (a2, b2)]
                    if not all(c in d for c in corners):
                        continue
                    # orient so the base is the H,H corner when present
                    if ("H", "H") in corners and corners[0] != ("H", "H"):
                        i = corners.index(("H", "H"))
                        corners = {0: corners, 1: [corners[1], corners[0], corners[3], corners[2]],
                                   2: [corners[2], corners[3], corners[0], corners[1]],
                                   3: [corners[3], corners[2], corners[1], corners[0]]}[i]
                    members = [d[c] for c in corners]
                    n = len({m for m, _ in members})
                    if n == 4:
                        add("distinct_two_site", members, [1, -1, -1, 1], ctx, f"{corners}")
                    elif n == 3 and members[1][0] == members[2][0]:
                        add("symmetric_3", members, [1, -1, -1, 1], ctx, f"{corners} (A = B, coefficient -2)")
    return designs, near_cycles


def three_corner(ds, ctx, d, sym):
    """2x2 grids in a two-site context with exactly one corner unmeasured (the missing AB-type edge)."""
    s1 = sorted({a for a, _ in d})
    s2 = sorted({b for _, b in d})
    out = []
    for a, a2 in combinations(s1, 2):
        for b, b2 in combinations(s2, 2):
            corners = [(a, b), (a2, b), (a, b2), (a2, b2)]
            present = [c for c in corners if c in d]
            if len(present) != 3:
                continue
            missing = next(c for c in corners if c not in d)
            ids = [d[c][0] for c in present]
            if len(set(ids)) != 3:
                continue
            out.append(dict(dataset=ds, context=ctx, missing=missing, measured=ids, symmetric_context=sym))
    return out


def write_missing(near, values):
    """Rank unmeasured corners by how many both-axis cycles (same T2 key) they would complete."""
    from rdkit import Chem
    tally = defaultdict(lambda: dict(n=0, contexts=set(), datasets=set()))
    for n in near:
        ok = all(evaluate(n["measured"], [1] * 3, values, "T2", ax) is not None for ax in ("E_abs", "ln_k"))
        if not ok:
            continue
        smi = n["context"].replace("[1*]", "[1*:1]").replace("[2*]", "[2*:2]")
        m = Chem.MolFromSmiles(smi)
        try:
            sub = {1: n["missing"][0], 2: n["missing"][1]}
            for lab in (1, 2):
                frag = "[H]" if sub[lab] == "H" else sub[lab].replace("*", f"[*:{lab}]", 1)
                if frag == "[H]":
                    for a in m.GetAtoms():
                        if a.GetAtomicNum() == 0 and a.GetAtomMapNum() == lab:
                            a.SetAtomicNum(1); a.SetAtomMapNum(0); a.SetIsotope(0)
                else:
                    m = Chem.molzip(m, Chem.MolFromSmiles(frag))
            m = Chem.RemoveHs(m)
            for a in m.GetAtoms():
                a.SetAtomMapNum(0); a.SetIsotope(0)
            key = Chem.MolToSmiles(m)
        except Exception:
            key = f"{n['context']} + {n['missing']}"
        t = tally[key]
        grid = frozenset(n["measured"])
        if grid in t.setdefault("grids", set()):
            continue  # the same three measured corners reached through a symmetry-equivalent labeling
        t["grids"].add(grid)
        t["n"] += 1
        t["contexts"].add(n["context"])
        t["datasets"].add(n["dataset"])
        t.setdefault("measured", set()).update(n["measured"])
    rows = [dict(missing_compound=k, n_cycles_completed=v["n"], datasets=";".join(sorted(v["datasets"])),
                 measured_partners=";".join(sorted(v["measured"]))) for k, v in tally.items()]
    rows.sort(key=lambda r: -r["n_cycles_completed"])
    with (RESULTS / "missing_corners.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["missing_compound", "n_cycles_completed", "datasets", "measured_partners"])
        w.writeheader()
        w.writerows(rows)


def contrast_rank(designs):
    """Number of linearly independent contrasts among designs (molecule-level design matrix)."""
    if not designs:
        return 0
    ids = sorted({m for d in designs for m in d["members"]})
    pos = {m: i for i, m in enumerate(ids)}
    X = np.zeros((len(designs), len(ids)))
    for r, d in enumerate(designs):
        for m, c in zip(d["members"], d["coeffs"]):
            X[r, pos[m]] += c
    return int(np.linalg.matrix_rank(X))


def run():
    rows, mols = load()
    values = index_values(rows)
    designs, near = structural_designs(mols, rows)
    write_missing(near, values)
    out = []
    for d in designs:
        rec = dict(dataset=d["dataset"], design=d["design"], scaffold=d["scaffold"], context=d["context"],
                   members=";".join(d["members"]), note=d["note"])
        best = {}
        for axis in ("E_abs", "ln_k"):
            for t in TIERS:
                res = evaluate(d["members"], d["coeffs"], values, t, axis)
                rec[f"{axis}_{t}"] = "" if res is None else round(res[0], 6)
                if res is not None and axis not in best:
                    best[axis] = (t, res)
        rec["optical_tier"] = best.get("E_abs", ("none",))[0]
        rec["thermal_tier"] = best.get("ln_k", ("none",))[0]
        rec["both_tier"] = next((t for t in TIERS if rec[f"E_abs_{t}"] != "" and rec[f"ln_k_{t}"] != ""), "none")
        rec["meas_ids"] = ";".join(sorted(set(sum((best[a][1][2] for a in best), []))))
        rec["also_in_other_dataset"] = ""
        out.append(rec)
    sets = defaultdict(set)
    for d in designs:
        sets[(d["design"], frozenset(d["members"]))].add(d["dataset"])
    for d, rec in zip(designs, out):
        rec["also_in_other_dataset"] = ";".join(sorted(sets[(d["design"], frozenset(d["members"]))] - {d["dataset"]}))
    RESULTS.mkdir(exist_ok=True)
    fields = list(out[0]) if out else []
    with (RESULTS / "cycle_candidates.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(out)
    summary = summarize(designs, out)
    write_coverage(rows, mols, summary)
    write_exclusions(rows)
    write_panel(rows, mols)
    return designs, out, summary


def summarize(designs, out):
    lines = []
    by = defaultdict(list)
    seen = set()
    for d, rec in zip(designs, out):
        by[(rec["dataset"], rec["design"])].append((d, rec))
        key = (rec["design"], frozenset(d["members"]))
        if key not in seen:  # same molecule set listed by both 2022 and 2025 tables counts once
            seen.add(key)
            by[("ALL_dedup", rec["design"])].append((d, rec))
    for (ds, kind), lst in sorted(by.items()):
        for label, pick in [("structural", lambda r: True),
                            *[(f"optical_{t}", lambda r, t=t: r[f"E_abs_{t}"] != "") for t in TIERS],
                            *[(f"thermal_{t}", lambda r, t=t: r[f"ln_k_{t}"] != "") for t in TIERS],
                            *[(f"both_{t}", lambda r, t=t: r[f"E_abs_{t}"] != "" and r[f"ln_k_{t}"] != "") for t in TIERS]]:
            sel = [d for d, r in lst if pick(r)]
            lines.append(dict(dataset=ds, design=kind, availability=label, n_designs=len(sel),
                              n_unique_mol=len({m for d in sel for m in d["members"]}),
                              n_scaffolds=len({d["scaffold"] for d in sel}),
                              n_independent_contrasts=contrast_rank(sel)))
    with (RESULTS / "design_counts.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=list(lines[0]))
        w.writeheader()
        w.writerows(lines)
    return lines


def write_coverage(rows, mols, summary):
    import pandas as pd
    M = pd.DataFrame(rows)
    raw_rows = {"griffiths2022": 405, "byadi2025": 811, "averdunk2026": 18}
    recs = []

    def stage(name, df, ds):
        opt = df[df.property == "E_abs"]
        th = df[df.property == "ln_k"]
        if ds == "byadi2025":  # one Excel row carries both values under one solvent label
            both = set(opt.source_row) & set(th.source_row)
            both_mol = df[df.source_row.isin(both)].mol_id.nunique()
        else:
            both_mol = len(set(opt.mol_id) & set(th.mol_id))
        refs = df.primary_ref.unique()
        recs.append(dict(dataset=ds, stage=name, n_rows=len(df), n_unique_mol=df.mol_id.nunique(),
                         n_mol_optical=opt.mol_id.nunique(), n_mol_thermal=th.mol_id.nunique(),
                         n_mol_both=both_mol,
                         n_independent_DOI=("1 (미확인 DOI)" if ds == "averdunk2026" else "미확인"),
                         n_source_labels=len(refs), n_scaffolds=df[df.scaffold != ""].scaffold.nunique()))

    for ds, df in M.groupby("dataset"):
        recs.append(dict(dataset=ds, stage="0_raw_table_rows", n_rows=raw_rows[ds]))
        stage("1_normalized_measurements", df, ds)
        ok = df[df.exclusion == ""]
        stage("2_azo_mapped_not_excluded", ok, ds)
        ok = ok[~((ok.property == "E_abs") & ~(((ok.isomer == "E") & (ok.band == "pipi")) | (ok.band == "unassigned")))]
        stage("3_E_pipi_or_unassigned_lambda_and_thermal", ok, ds)
        if ds == "byadi2025":
            ok = ok[ok.duplicate_of == ""]
            stage("3b_minus_rows_relisted_from_griffiths2022", ok, ds)
        th_ok = ok[(ok.property == "E_abs") | (ok.solvent_norm != "미기재")]
        stage("4_thermal_solvent_stated", th_ok, ds)
        t_ok = th_ok[(th_ok.property == "E_abs") | (th_ok.temperature_C != "")]
        stage("5_thermal_temperature_stated", t_ok, ds)
        r_ok = t_ok[t_ok.dataset == "averdunk2026"]
        stage("6_primary_table_resolved", r_ok, ds)
    for s in summary:
        recs.append(dict(dataset=s["dataset"], stage=f"7_{s['design']}_{s['availability']}",
                         n_rows=s["n_designs"], n_unique_mol=s["n_unique_mol"], n_scaffolds=s["n_scaffolds"],
                         n_independent_DOI="", n_source_labels="",
                         n_mol_both=f"rank={s['n_independent_contrasts']}"))
    fields = ["dataset", "stage", "n_rows", "n_unique_mol", "n_mol_optical", "n_mol_thermal", "n_mol_both",
              "n_independent_DOI", "n_source_labels", "n_scaffolds"]
    with (RESULTS / "coverage.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(recs)


def write_exclusions(rows):
    recs = []
    for r in rows:
        reasons = [x for x in r["exclusion"].split(";") if x]
        if not reasons:
            if r["property"] == "E_abs" and not ((r["isomer"] == "E" and r["band"] == "pipi") or r["band"] == "unassigned"):
                reasons.append(f"band_not_E_pipi ({r['isomer']}-{r['band']}): kept, not used in E-pipi designs")
            if r["duplicate_of"]:
                reasons.append(f"relisted_2022_row: {r['duplicate_of']}")
            if r["property"] == "ln_k" and r["solvent_norm"] == "미기재":
                reasons.append("thermal_solvent_unstated")
            if r["property"] == "ln_k" and r["temperature_C"] == "":
                reasons.append("thermal_temperature_unstated")
            if r["property"] == "E_abs" and r["solvent_norm"] == "미기재" and r["dataset"] != "averdunk2026":
                reasons.append("optical_medium_unstated (same-medium check impossible)")
            if r["dataset"] != "averdunk2026":
                reasons.append("primary_reference_unresolved")
        for reason in reasons:
            recs.append(dict(dataset=r["dataset"], meas_id=r["meas_id"], source_row=r["source_row"],
                             mol_id=r["mol_id"], property=r["property"], reason=reason))
    with (RESULTS / "exclusions.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=["dataset", "meas_id", "source_row", "mol_id", "property", "reason"])
        w.writeheader()
        w.writerows(recs)


def write_panel(rows, mols):
    """T1 panel in data/panel_template.csv schema. The only resolved table is Averdunk Table 1; its
    two-site panel is the 2,6-pair (site1) x position 4 (site2) block, which spans 20 and 40 °C."""
    header = (ROOT / "data" / "panel_template.csv").read_text().strip().split(",")
    av = {r["primary_row"]: r for r in rows if r["dataset"] == "averdunk2026" and r["property"] == "ln_k"}
    lam = {r["primary_row"]: r for r in rows if r["dataset"] == "averdunk2026" and r["property"] == "E_abs"}
    layout = {"4a": ("H", "H"), "4j": ("H", "Me"), "4n": ("2,6-Me2", "H"), "4o": ("2,6-Me2", "Me")}
    out = []
    for i, (s1, s2) in layout.items():
        out.append(dict(source="Averdunk2026_Table1", panel_id="4-OC6H13-azobenzene|site1=2,6-pair|site2=4",
                        solvent="MeCN", thermal_C=av[i]["temperature_C"], band="E-pipi", kinetic_direction="Z->E",
                        site1_group=s1, site2_group=s2, id=i, lambda_nm=lam[i]["value_orig"],
                        half_life_h=av[i]["value_orig"]))
    with (OUT / "matched_panel.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=header)
        w.writeheader()
        w.writerows(out)


if __name__ == "__main__":
    designs, out, summary = run()
    for s in summary:
        if s["availability"] in ("structural", "both_T1", "both_T2", "both_T3", "thermal_T2", "optical_T2"):
            print(s)
