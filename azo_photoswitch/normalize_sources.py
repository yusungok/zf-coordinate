"""Raw tables -> normalized measurement table (one row per measured value) + molecule table.

Levels: data/raw (untouched, hashed) -> data/normalized/measurements.csv -> matched panels
(match_cycles.py). Every normalized row keeps dataset, commit, file, sheet, original row, original
column, original value and unit. Unknowns stay explicit ('미상', '미기재', '미확인') and are never
filled with defaults: no temperature is assumed for rows that do not state one.
"""
import csv
import json
import re
from math import isfinite, log
from pathlib import Path

ROOT = Path(__file__).resolve().parent
HC = 1239.841984  # eV nm
RAW = ROOT / "data" / "raw"
OUT = ROOT / "data" / "normalized"

SOLVENTS = {"mecn": "MeCN", "acetonitrile": "MeCN", "acn": "MeCN", "ethanol": "EtOH", "etoh": "EtOH",
            "dimethyl sulfoxide": "DMSO", "dmso": "DMSO", "water": "H2O", "toluene": "toluene",
            "dmso/mecn": "DMSO/MeCN (ratio 미기재)"}

GRIFFITHS_BANDS = {
    "E isomer pi-pi* wavelength in nm": ("E", "pipi"),
    "E isomer n-pi* wavelength in nm": ("E", "npi"),
    "Z isomer pi-pi* wavelength in nm": ("Z", "pipi"),
    "Z isomer n-pi* wavelength in nm": ("Z", "npi"),
}
GRIFFITHS_K = "rate of thermal isomerisation from Z-E in s-1"
GRIFFITHS_K_SOLV = "Solvent used for thermal isomerisation rates"

AVERDUNK_GROUPS = {"Me": "C", "Et": "CC", "iPr": "C(C)C", "tBu": "C(C)(C)C", "F": "F", "OMe": "OC"}

FIELDS = ("meas_id dataset source_commit source_file source_sheet source_row source_column primary_ref "
          "primary_row smiles_raw property isomer band value_orig unit_orig value_norm unit_norm "
          "solvent_orig solvent_norm temperature_C temperature_status kinetic_direction kinetics_order "
          "measurement_type method uncertainty_orig uncertainty_type flags").split()


def parse_solvent(text):
    """Return (solvent_norm, temperature_C or '', temperature_status). 'RT' is kept apart from 25 °C."""
    if text is None or (isinstance(text, float) and not isfinite(text)) or str(text).strip() == "":
        return "미기재", "", "미상"
    s = str(text).strip()
    temp, status = "", "미상"
    m = re.search(r"\bat\s*(\d+(?:\.\d+)?)\s*°?\s*C\b", s, flags=re.I)
    if m:
        temp, status = float(m.group(1)), "solvent_field"
        s = s[:m.start()].strip()
    elif re.search(r"\bRT\b|room temp", s, flags=re.I):
        status = "RT (not equated to 25 °C)"
        s = re.sub(r"\bRT\b|room temp\w*", "", s, flags=re.I).strip(" ,;")
    return SOLVENTS.get(s.lower(), s), temp, status


def ln_k_from_half_life(t_half, unit):
    """ln k [s^-1] from a first-order half-life. Units: s, min, h."""
    scale = {"s": 1.0, "min": 60.0, "h": 3600.0}[unit]
    if not (isfinite(t_half) and t_half > 0):
        raise ValueError(f"invalid half-life {t_half}")
    return log(log(2) / (t_half * scale))


def averdunk_smiles(position_code):
    """p-hexyloxy fixed on ring A; ring B substituted at azo-relative positions 2..6."""
    subs = {}
    if position_code:
        locs, group = position_code.split("-")
        for loc in locs.split(";"):
            subs[int(loc)] = AVERDUNK_GROUPS[group]
    ring = "c1" + "".join(f"c({subs[p]})" if p in subs else "c" for p in (2, 3, 4, 5)) + "c1" + (subs.get(6, ""))
    return "CCCCCCOc1ccc(cc1)N=N" + ring


def _row(**kw):
    r = {f: "" for f in FIELDS}
    r.update(kw)
    return r


def _source_meta(key, commit_prefix, filename):
    folder = next(p for p in (RAW / key).iterdir() if p.name.startswith(commit_prefix))
    meta = json.loads((folder / "source.json").read_text())
    return folder / filename, meta["commit"]


def load_griffiths():
    import pandas as pd
    path, commit = _source_meta("griffiths", "e30d682", "photoswitches.csv")
    df = pd.read_csv(path)
    rows = []
    for i, r in df.iterrows():
        base = dict(dataset="griffiths2022", source_commit=commit, source_file="dataset/photoswitches.csv",
                    source_sheet="", source_row=int(r["Unnamed: 0"]),
                    primary_ref="미확인 (CSV has no per-row reference)", smiles_raw=r["SMILES"],
                    measurement_type="미상", method="미상", uncertainty_orig="", uncertainty_type="미기재")
        for col, (iso, band) in GRIFFITHS_BANDS.items():
            v = r[col]
            if isfinite(v):
                rows.append(_row(**base, meas_id=f"G{i:03d}:{iso}_{band}", source_column=col, property="E_abs",
                                 isomer=iso, band=band, value_orig=v, unit_orig="nm", value_norm=HC / v,
                                 unit_norm="eV", solvent_orig="", solvent_norm="미기재",
                                 temperature_status="미상", flags=""))
        k = r[GRIFFITHS_K]
        if isfinite(k):
            solv, temp, status = parse_solvent(r[GRIFFITHS_K_SOLV])
            rows.append(_row(**base, meas_id=f"G{i:03d}:k", source_column=GRIFFITHS_K, property="ln_k",
                             isomer="Z", band="", value_orig=k, unit_orig="s^-1", value_norm=log(k),
                             unit_norm="ln(k/s^-1)", solvent_orig=r[GRIFFITHS_K_SOLV] if isinstance(r[GRIFFITHS_K_SOLV], str) else "",
                             solvent_norm=solv, temperature_C=temp, temperature_status=status,
                             kinetic_direction="Z->E (column label)", kinetics_order="rate constant reported; order 미기재",
                             flags=""))
    return rows


def load_byadi():
    import pandas as pd
    path, commit = _source_meta("byadi", "44c0d59", "Photoswitch data.xls")
    df = pd.read_excel(path, sheet_name="Full set")
    rows = []
    for i, r in df.iterrows():
        solv, temp, status = parse_solvent(r["solvent"])
        base = dict(dataset="byadi2025", source_commit=commit, source_file="Photoswitches SI/Photoswitch data.xls",
                    source_sheet="Full set", source_row=i + 2,  # Excel row (header = row 1)
                    primary_ref=f"subset {int(r['subset'])} (reference 미확인: article not reachable)",
                    smiles_raw=r["SMILES"], solvent_orig=r["solvent"] if isinstance(r["solvent"], str) else "",
                    solvent_norm=solv, temperature_C=temp, temperature_status=status,
                    measurement_type="미상", method="미상", uncertainty_orig="", uncertainty_type="미기재")
        if isfinite(r["lambda"]):
            rows.append(_row(**base, meas_id=f"B{i:03d}:lambda", source_column="lambda", property="E_abs",
                             isomer="미상", band="unassigned", value_orig=r["lambda"], unit_orig="nm",
                             value_norm=HC / r["lambda"], unit_norm="eV", flags="band_unassigned;isomer_unassigned"))
        if isfinite(r["t12"]):
            rows.append(_row(**base, meas_id=f"B{i:03d}:t12", source_column="t12", property="ln_k", isomer="미상",
                             value_orig=r["t12"], unit_orig="s (inferred: log10 column and Griffiths k overlap)",
                             value_norm=ln_k_from_half_life(r["t12"], "s"), unit_norm="ln(k/s^-1)",
                             kinetic_direction="미상 (thermal back-reaction)",
                             kinetics_order="first order assumed for ln2/t12", flags="isomer_unassigned"))
    return rows


def load_averdunk():
    path = ROOT / "data" / "averdunk_table1.csv"
    rows = []
    with path.open(encoding="utf-8", newline="") as f:
        for i, r in enumerate(csv.DictReader(f)):
            code = r["R"] if r["R"] != "H" else ""
            base = dict(dataset="averdunk2026", source_commit="kit", source_file="data/averdunk_table1.csv",
                        source_sheet="Table 1", source_row=i + 2,
                        primary_ref="Averdunk et al. 2026, Table 1 (DOI 10.1002/anie.8543657 미확인; values from kit)",
                        primary_row=r["id"], smiles_raw=averdunk_smiles(code), measurement_type="미상",
                        method="미상")
            rows.append(_row(**base, meas_id=f"A:{r['id']}:lambda", source_column="lambda_nm", property="E_abs",
                             isomer="E", band="pipi", value_orig=r["lambda_nm"], unit_orig="nm",
                             value_norm=HC / float(r["lambda_nm"]), unit_norm="eV", solvent_norm="미기재",
                             temperature_status="미기재", uncertainty_type="미기재", flags=""))
            rows.append(_row(**base, meas_id=f"A:{r['id']}:t12", source_column="half_life_h", property="ln_k",
                             isomer="Z", value_orig=r["half_life_h"], unit_orig="h",
                             value_norm=ln_k_from_half_life(float(r["half_life_h"]), "h"), unit_norm="ln(k/s^-1)",
                             solvent_orig="ACN", solvent_norm="MeCN", temperature_C=float(r["thermal_C"]),
                             temperature_status="table" + (" footnote" if r["thermal_C"] != "20" else ""),
                             kinetic_direction="Z->E", kinetics_order="first order assumed for ln2/t12",
                             uncertainty_orig=r["reported_pm_h"], uncertainty_type="± h as reported (SD/SE/CI 미기재)",
                             flags=""))
    return rows


def classify_duplicate(r, candidates):
    """Compare a 2025 row with the 2022 rows of the same structure/property.
    Returns (status, closest 2022 row). Optical tolerance 0.5 nm; thermal tolerance 10 % in k;
    a k ratio within 5 % of 60 or 3600 is reported as a probable time-unit conflict."""
    from math import exp, log as ln
    v = float(r["value_norm"])
    best = min(candidates, key=lambda c: abs(float(c["value_norm"]) - v))
    if r["property"] == "E_abs":
        d_nm = float(r["value_orig"]) - float(best["value_orig"])
        return ("same value" if abs(d_nm) <= 0.5 else f"value differs ({d_nm:+.0f} nm)"), best
    ratio = exp(v - float(best["value_norm"]))
    if abs(ln(ratio)) <= ln(1.1):
        return "same value", best
    for factor, name in ((60, "min/s"), (3600, "h/s")):
        for f in (factor, 1 / factor):
            if abs(ln(ratio * f)) <= ln(1.05):
                return f"time-unit conflict x{factor} ({name})", best
    return f"value differs (k ratio {ratio:.3g})", best


def build():
    from azo_map import map_azo
    rows = load_griffiths() + load_byadi() + load_averdunk()
    molecules, exclusions = {}, []
    for r in rows:
        info = map_azo(r["smiles_raw"])
        key = info.get("inchikey", "PARSE_FAIL:" + r["smiles_raw"])
        if key not in molecules:
            molecules[key] = dict(inchikey=key, canonical_smiles=info.get("canonical_smiles", ""),
                                  scaffold=info.get("scaffold", ""), map_error=info.get("error", ""),
                                  struct_flags=";".join(info.get("flags", [])),
                                  ring_atomic_numbers=";".join(",".join(map(str, rr["atomic_numbers"])) for rr in info.get("rings", [])))
        r["inchikey"] = key
    for n, key in enumerate(sorted(molecules)):
        molecules[key]["mol_id"] = f"M{n:04d}"
    for r in rows:
        m = molecules[r["inchikey"]]
        r["mol_id"], r["scaffold"] = m["mol_id"], m["scaffold"]
        r["flags"] = ";".join(x for x in (r["flags"], m["struct_flags"]) if x)
        reasons = []
        if m["map_error"]:
            reasons.append("azo_mapping:" + m["map_error"])
        for f in ("cyclic_azo_inverted_stability", "salt_or_charged", "azo_hydrazone_tautomer_possible"):
            if f in r["flags"]:
                reasons.append(f)
        r["exclusion"] = ";".join(reasons)
        for reason in reasons:
            exclusions.append(dict(stage="normalized", dataset=r["dataset"], meas_id=r["meas_id"],
                                   source_row=r["source_row"], mol_id=r["mol_id"], property=r["property"], reason=reason))
    # cross-dataset duplicates of the same structure and property (2022 rows re-listed in 2025)
    for r in rows:
        r["duplicate_of"] = ""
    g_index = {}
    for r in rows:
        if r["dataset"] == "griffiths2022" and (r["property"] == "ln_k" or (r["isomer"], r["band"]) == ("E", "pipi")):
            g_index.setdefault((r["inchikey"], r["property"]), []).append(r)
    by_id = {r["meas_id"]: r for r in rows}
    for r in rows:
        if r["dataset"] != "byadi2025" or (r["inchikey"], r["property"]) not in g_index:
            continue
        status, partner = classify_duplicate(r, g_index[(r["inchikey"], r["property"])])
        r["duplicate_of"] = f"{partner['meas_id']} ({status})"
        if status != "same value":
            for x in (r, by_id[partner["meas_id"]]):
                reason = f"cross_dataset_conflict:{status}"
                x["exclusion"] = ";".join(v for v in (x["exclusion"], reason) if v)
                exclusions.append(dict(stage="normalized", dataset=x["dataset"], meas_id=x["meas_id"],
                                       source_row=x["source_row"], mol_id=x["mol_id"], property=x["property"],
                                       reason=reason))
    OUT.mkdir(parents=True, exist_ok=True)
    fields = list(FIELDS) + ["inchikey", "mol_id", "scaffold", "exclusion", "duplicate_of"]
    with (OUT / "measurements.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)
    with (OUT / "molecules.csv").open("w", newline="", encoding="utf-8") as f:
        mfields = ["mol_id", "inchikey", "canonical_smiles", "scaffold", "map_error", "struct_flags", "ring_atomic_numbers"]
        w = csv.DictWriter(f, fieldnames=mfields)
        w.writeheader()
        w.writerows(sorted(molecules.values(), key=lambda m: m["mol_id"]))
    return rows, molecules, exclusions


if __name__ == "__main__":
    rows, molecules, excl = build()
    print(f"{len(rows)} measurements, {len(molecules)} unique structures, {len(excl)} exclusion records")
