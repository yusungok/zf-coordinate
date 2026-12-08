"""Consolidate distinct four-structure and symmetric three-structure cycles that have both axes
(after cross-dataset de-duplication) into results/distinct_cycles.csv, and run the strict
enumerator (enumerate_cycles.py) on the T1 panel in the template schema."""
import csv

import pandas as pd

from enumerate_cycles import cycles
from match_cycles import RESULTS
from normalize_sources import OUT, ROOT

FIELDS = ("cycle_id design tier status dataset source_label scaffold context corners members smiles "
          "I_abs_eV sd_I_abs_eV_at_1nm I_ln_k sd_I_ln_k also_in_other_dataset meas_ids caveat").split()


def main():
    C = pd.read_csv(RESULTS / "cycle_candidates.csv", keep_default_na=False)
    M = pd.read_csv(OUT / "measurements.csv", keep_default_na=False).set_index("meas_id")
    mol = pd.read_csv(OUT / "molecules.csv", keep_default_na=False).set_index("mol_id")
    U = pd.read_csv(RESULTS / "pilot_uncertainty.csv", keep_default_na=False)
    sel = C[C.design.isin(["distinct_two_site", "symmetric_3"]) & C.both_tier.isin(["T1", "T2"])]
    out, seen = [], set()
    for r in sel.itertuples():
        key = (r.design, frozenset(r.members.split(";")))
        if key in seen:
            continue
        seen.add(key)
        tier = r.both_tier
        refs = sorted({M.loc[i, "primary_ref"].split(" (")[0] for i in r.meas_ids.split(";")})
        rec = dict(design=r.design, tier=tier, dataset=r.dataset, source_label=";".join(refs), scaffold=r.scaffold,
                   context=r.context, corners=r.note, members=r.members,
                   smiles=";".join(mol.loc[m, "canonical_smiles"] for m in r.members.split(";")),
                   I_abs_eV=getattr(r, f"E_abs_{tier}"), I_ln_k=getattr(r, f"ln_k_{tier}"),
                   also_in_other_dataset=r.also_in_other_dataset, meas_ids=r.meas_ids)
        if r.dataset == "averdunk2026":
            u = U[U.design == "symmetric_3_5_Me"].iloc[0]
            rec.update(status="observed (T1)", sd_I_abs_eV_at_1nm=u["sd_I_abs_eV@1.0nm"], sd_I_ln_k=u["sd_I_lnk(±=1sd)"],
                       caveat="± treated as 1 sd; optical sd assumes 1 nm; DOI 10.1002/anie.8543657 exists (Wiley, PMC13749359) but Table 1 not read here (values from kit); see results/averdunk_crosscheck.csv")
        else:
            rec.update(status="candidate (T2)", sd_I_abs_eV_at_1nm="", sd_I_ln_k="미기재",
                       caveat="temperature 미상; primary DOI 미확인; lambda band unassigned in 2025 table; "
                              "no uncertainty -> no 'near zero' verdict")
        out.append(rec)
    # mixed-temperature cycles from the verified table, kept visible but excluded from thermal analysis
    for name in ("symmetric_2_6_Me", "para_Me_x_ortho_pair"):
        u = U[U.design == name].iloc[0]
        out.append(dict(design="symmetric_3" if name.startswith("sym") else "distinct_two_site (2,6-pair x 4)",
                        tier="T1 optical only", status="thermal excluded: 20/40 °C mixed", dataset="averdunk2026",
                        source_label="Averdunk et al. 2026 Table 1", scaffold="c1ccccc1|c1ccccc1",
                        corners=f"{u['base']},{u['A']},{u['B']},{u['AB']}", I_abs_eV=u["I_abs_eV"],
                        sd_I_abs_eV_at_1nm=u["sd_I_abs_eV@1.0nm"], I_ln_k="", sd_I_ln_k="",
                        caveat="see results/temperature_artifact.csv"))
    for n, rec in enumerate(out, 1):
        rec["cycle_id"] = f"C{n:02d}"
    with (RESULTS / "distinct_cycles.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=FIELDS)
        w.writeheader()
        w.writerows(out)
    draw(out, U)
    strict = cycles(OUT / "matched_panel.csv")
    with (RESULTS / "distinct_cycles_T1_enumerator.csv").open("w", newline="", encoding="utf-8") as f:
        fields = ("source panel_id solvent thermal_C band kinetic_direction design base A B AB "
                  "optical_interaction_eV thermal_status predicted_additive_h observed_h interaction_ln_k").split()
        w = csv.DictWriter(f, fieldnames=fields)
        w.writeheader()
        w.writerows(strict)
    return out, strict


OFFSETS = {"C05": (18, 22), "C06": (30, -6), "C07": (-10, -26)}


def draw(out, U):
    from pilot_stats import scatter
    pts = [dict(I_abs=float(r["I_abs_eV"]), I_lnk=float(r["I_ln_k"]), label=r["cycle_id"],
                offset=OFFSETS.get(r["cycle_id"])) for r in out if r["status"] == "candidate (T2)"]
    unc = [{k: (float(v) if k.startswith(("I_", "sd_")) and v != "" else v) for k, v in r.items()} for r in U.to_dict("records")]
    scatter(unc, pts, RESULTS / "interaction_scatter.png")


if __name__ == "__main__":
    out, strict = main()
    print(f"{len(out)} rows in distinct_cycles.csv; strict enumerator on T1 panel: {len(strict)} cycles")
    for r in out:
        print(r["cycle_id"], r["design"], r["tier"], r["status"], r["dataset"], r["source_label"], r["I_abs_eV"], r["I_ln_k"])
