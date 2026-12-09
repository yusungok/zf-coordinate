"""job_info.json for a zero-shot run of azo_barriers (Axelrod et al. 2023; github.com/learningmatter-mit/azo_barriers).

    python make_job_info.py [--stages P B] [--device cpu] > job_info.json

Keys follow the azo_barriers README (smiles_list; optional weightpath, triplet_weightpath, s0_s1_weightpath,
device, num_parallel). The README asks for one cis or trans SMILES per molecule: trans is written here.
Weight paths are left at the repo defaults; set them to the models/*exclude_specs_w_exp* directories for a
test that is blind to the experimental training species (check first whether our molecules were in that set).
"""
import argparse
import json
from pathlib import Path

import pandas as pd
from rdkit import Chem

HERE = Path(__file__).resolve().parent


def trans_smiles(smi):
    s = smi.replace("N=N", "/N=N/", 1)
    m = Chem.MolFromSmiles(s)
    b = [b for b in m.GetBonds() if b.GetBondType() == Chem.BondType.DOUBLE
         and b.GetBeginAtom().GetSymbol() == b.GetEndAtom().GetSymbol() == "N"][0]
    assert b.GetStereo() == Chem.BondStereo.STEREOE, smi
    return Chem.MolToSmiles(m)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--stages", nargs="+", default=["P", "B"])
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--num_parallel", type=int, default=1)
    a = ap.parse_args()
    M = pd.read_csv(HERE.parent / "dft" / "molecules.csv")
    M = M[M.stage.isin(a.stages)]
    info = dict(smiles_list=[trans_smiles(s) for s in M.smiles], device=a.device, num_parallel=a.num_parallel)
    print(json.dumps(info, indent=1))
    with open(HERE / "smiles_labels.csv", "w", newline="\n") as f:
        f.write("label,trans_smiles\n" + "".join(f"{l},{s}\n" for l, s in zip(M.label, info["smiles_list"])))


if __name__ == "__main__":
    main()
