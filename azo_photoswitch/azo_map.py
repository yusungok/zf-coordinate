"""RDKit mapping of the azo unit: azo bond, the two attached ring systems, substitution sites,
structural flags, and symmetry-aware single/double-site contexts for matched-pair enumeration.

A *context* is the molecule with the substituent(s) at one (two) site(s) cut off and replaced by
dummy atoms. Canonical SMILES of the context absorbs ring-flip and ring-swap symmetry, so two
molecules that differ only at one site share a single-site context whatever atom numbering
their SMILES used.
"""
from itertools import combinations

from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

AZO = Chem.MolFromSmarts("[#6,#7]-[NX2]=[NX2]-[#6,#7]")
# azo-hydrazone tautomerism: OH or NH on an aromatic atom ortho or para to the azo carbon
TAUTOMER = [Chem.MolFromSmarts(s) for s in (
    "[OX2H1]-c:c-[NX2]=[NX2]",
    "[OX2H1]-c:c:c:c-[NX2]=[NX2]",
)]
AMINO_OP = [Chem.MolFromSmarts(s) for s in (
    "[NX3H1,NX3H2;!$(N-C=O)]-c:c-[NX2]=[NX2]",
    "[NX3H1,NX3H2;!$(N-C=O)]-c:c:c:c-[NX2]=[NX2]",
)]
NH_HETEROARYL = Chem.MolFromSmarts("[nH]")
POS6 = {1: "o", 2: "m", 3: "p"}  # ring-path distance from ipso -> label on a 6-ring


def ring_systems(mol):
    """Fused ring systems (rings sharing a bond) as frozensets of atom indices."""
    systems = []
    for ring in mol.GetRingInfo().BondRings():
        atoms = set()
        for b in ring:
            bond = mol.GetBondWithIdx(b)
            atoms |= {bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()}
        merged = [s for s in systems if len(s & atoms) >= 2]
        for s in merged:
            systems.remove(s)
            atoms |= s
        systems.append(atoms)
    return [frozenset(s) for s in systems]


def _ring_path_distance(mol, ring_atoms, a, b):
    path = Chem.GetShortestPath(mol, a, b) if a != b else (a,)
    return len(path) - 1 if all(i in ring_atoms for i in path) else None


def map_azo(smiles):
    """Return a dict describing the azo unit, or a dict with 'error'."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return dict(error="smiles_parse_failure")
    # identity ignores double-bond (E/Z) stereo: tables report E bands and Z->E kinetics of one compound,
    # and the 2022 table writes /N=N/ while the 2025 table does not
    had_stereo = any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in mol.GetBonds())
    Chem.RemoveStereochemistry(mol)
    out = dict(canonical_smiles=Chem.MolToSmiles(mol), inchikey=Chem.MolToInchiKey(mol),
               flags=["stereo_removed"] if had_stereo else [])
    if "." in smiles or any(a.GetFormalCharge() for a in mol.GetAtoms()):
        out["flags"].append("salt_or_charged")
    matches = {tuple(sorted((m[1], m[2]))): m for m in mol.GetSubstructMatches(AZO)}
    if len(matches) != 1:
        out["error"] = f"azo_count_{len(matches)}"
        return out
    c1, n1, n2, c2 = next(iter(matches.values()))
    out["azo_atoms"] = (c1, n1, n2, c2)
    nn = mol.GetBondBetweenAtoms(n1, n2)
    if nn.IsInRing():
        out["flags"].append("cyclic_azo_inverted_stability")
    systems = ring_systems(mol)
    rings = []
    for c in (c1, c2):
        sys_ = next((s for s in systems if c in s), None)
        if sys_ is None or not mol.GetAtomWithIdx(c).GetIsAromatic():
            out["error"] = "azo_not_on_aromatic_ring"
            return out
        rings.append(sys_)
    if rings[0] == rings[1]:
        out["error"] = "both_azo_ends_in_one_ring_system"
        return out
    if any(mol.HasSubstructMatch(p) for p in TAUTOMER):
        out["flags"].append("azo_hydrazone_tautomer_possible")
    if any(mol.HasSubstructMatch(p) for p in AMINO_OP):
        out["flags"].append("amino_o_or_p_NH (flag only)")
    if mol.HasSubstructMatch(NH_HETEROARYL):
        out["flags"].append("NH_heteroaryl_tautomer_possible")
    ring_info = []
    for c, ring in zip((c1, c2), rings):
        core = Chem.MolFragmentToSmiles(mol, atomsToUse=sorted(ring), canonical=True, kekuleSmiles=False)
        core = Chem.MolToSmiles(Chem.MolFromSmiles(core.replace("[nH]", "n"), sanitize=False))
        nrings = sum(1 for r in mol.GetRingInfo().AtomRings() if set(r) <= ring)
        sites = []
        for i in sorted(ring):
            if i == c:
                continue
            atom = mol.GetAtomWithIdx(i)
            heavy_out = [n.GetIdx() for n in atom.GetNeighbors() if n.GetIdx() not in ring]
            if not heavy_out and atom.GetTotalNumHs() == 0:
                continue  # fusion atom or bare aromatic N
            d = _ring_path_distance(mol, ring, c, i)
            label = POS6.get(d) if (len(ring) == 6 and nrings == 1) else None
            sites.append(dict(atom=i, Z=atom.GetAtomicNum(), ring_distance=d, label=label or f"d{d}Z{atom.GetAtomicNum()}"))
        ring_info.append(dict(ipso=c, core=core, n_rings=nrings, atoms=tuple(sorted(ring)),
                              atomic_numbers=tuple(mol.GetAtomWithIdx(i).GetAtomicNum() for i in sorted(ring)),
                              sites=sites))
        if nrings > 1:
            out["flags"].append("fused_ring_system")
    out["rings"] = ring_info
    out["scaffold"] = "|".join(sorted(r["core"] for r in ring_info))
    out["mol"] = mol
    return out


def _cut(mol_h, cuts):
    """Cut the bonds (site_atom, substituent_atom) and return (context_smiles, [substituent_smiles])
    or None when a substituent loops back to the core (bridged/annulated)."""
    bonds = [mol_h.GetBondBetweenAtoms(a, n).GetIdx() for a, n in cuts]
    if any(mol_h.GetBondWithIdx(b).IsInRing() for b in bonds):
        return None
    labels = [(k + 1, k + 1) for k in range(len(cuts))]
    frag = Chem.FragmentOnBonds(mol_h, bonds, addDummies=True, dummyLabels=labels)
    pieces = Chem.GetMolFrags(frag, asMols=False, sanitizeFrags=False)
    if len(pieces) != len(cuts) + 1:
        return None
    site_atoms = {a for a, _ in cuts}
    ctx_atoms = next(p for p in pieces if site_atoms & set(p))
    subs = []
    for a, n in cuts:
        piece = next(p for p in pieces if n in p)
        smi = Chem.MolFragmentToSmiles(frag, atomsToUse=list(piece), canonical=True)
        sub = Chem.MolFromSmiles(smi)
        if sub is not None:
            sub = Chem.RemoveHs(sub)
            smi = Chem.MolToSmiles(sub)
        smi = "H" if smi in ("[1*][H]", "[2*][H]", "[H][1*]", "[H][2*]") else smi.replace("[1*]", "*").replace("[2*]", "*")
        subs.append(smi)
    ctx_smi = Chem.MolFragmentToSmiles(frag, atomsToUse=list(ctx_atoms), canonical=True)
    ctx = Chem.MolFromSmiles(ctx_smi)
    if ctx is None:
        return None
    return Chem.MolToSmiles(Chem.RemoveHs(ctx)), subs


def _site_bond(mol_h, site_atom, core_atoms):
    """The single off-core bond partner at a site (an H atom or the first heavy substituent atom)."""
    partners = [n.GetIdx() for n in mol_h.GetAtomWithIdx(site_atom).GetNeighbors() if n.GetIdx() not in core_atoms]
    heavy = [p for p in partners if mol_h.GetAtomWithIdx(p).GetAtomicNum() != 1]
    if len(heavy) > 1:
        return None
    return heavy[0] if heavy else (partners[0] if partners else None)


def contexts(info, max_sites=2):
    """Yield (n_sites, context_smiles, substituents, site_labels, symmetric) for every single site
    and every pair of sites on the two azo-attached ring systems."""
    mol_h = Chem.AddHs(info["mol"])
    core = set(info["rings"][0]["atoms"]) | set(info["rings"][1]["atoms"]) | set(info["azo_atoms"][1:3])
    sites = []
    for r_i, ring in enumerate(info["rings"]):
        for s in ring["sites"]:
            partner = _site_bond(mol_h, s["atom"], core)
            if partner is not None:
                sites.append((s["atom"], partner, f"r{r_i}:{s['label']}"))
    for k in range(1, max_sites + 1):
        for combo in combinations(sites, k):
            cut = _cut(mol_h, [(a, n) for a, n, _ in combo])
            if cut is None:
                continue
            ctx, subs = cut
            labels = [lab for _, _, lab in combo]
            symmetric = False
            if k == 2:
                swapped = ctx.replace("[1*]", "[X*]").replace("[2*]", "[1*]").replace("[X*]", "[2*]")
                swapped = Chem.MolToSmiles(Chem.MolFromSmiles(swapped))
                symmetric = swapped == ctx
                if swapped < ctx:
                    ctx, subs, labels = swapped, subs[::-1], labels[::-1]
            yield k, ctx, tuple(subs), tuple(labels), symmetric
