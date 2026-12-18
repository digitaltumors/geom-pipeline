import shutil
import time
from collections import defaultdict
from itertools import combinations
from pathlib import Path
from urllib.request import Request, urlopen

import pandas as pd
from damply import dirs
from rdkit import Chem
from rdkit.Chem import EnumerateStereoisomers as es
from rdkit.Chem.EnumerateStereoisomers import StereoEnumerationOptions
from tqdm import tqdm

from download_utils import download_to_path
from mol_utils import *

SMILES_COL = "GEOM.Source.SMILES"
MAX_ISOMERS = 1024 # entries that may exceed this are sampled and reported


def canonical(smi):
    return Chem.CanonSmiles(smi)


def mirror(smi):
    mol = Chem.MolFromSmiles(smi)
    for atom in mol.GetAtoms():
        atom.InvertChirality()
    return canonical(Chem.MolToSmiles(mol))


def constitution(mol):
    """SMILES without stereochemistry. Only entries sharing this can be related."""
    flat = Chem.Mol(mol)
    Chem.RemoveStereochemistry(flat)
    return canonical(Chem.MolToSmiles(Chem.RemoveHs(flat)))


def stereoisomers(smi):
    """Return (isomer set, possibly_truncated). Specified stereochemistry is kept."""
    mol = Chem.MolFromSmiles(smi)
    opts = StereoEnumerationOptions(maxIsomers=MAX_ISOMERS)
    isomers = {
        canonical(Chem.MolToSmiles(m))
        for m in es.EnumerateStereoisomers(mol, options=opts)
    }
    return isomers, es.GetStereoisomerCount(mol, options=opts) > MAX_ISOMERS


def save(records, name, columns):
    pd.DataFrame(records, columns=columns).to_csv(dirs.PROCDATA / name, index=False)


path = dirs.RAWDATA / "GEOM" / "colData.tsv"
df = pd.read_csv(path, sep="\t")

smiles = df[SMILES_COL].tolist()

# --- Isomeric information in the index ---
source_isomerics = sorted(
    s for s in tqdm(smiles, desc="Isomeric check")
    if isinstance(s, str) and is_plausibly_isomeric(s)
)
(dirs.PROCDATA / "isomeric_mols.txt").write_text("".join(s + "\n" for s in source_isomerics))
(dirs.PROCDATA / "isomeric_counts.txt").write_text(
    "Fraction of molecules with isomeric information in the index is: "
    f"{len(source_isomerics) / len(smiles)}\n"
)

# --- Parse once and group by constitution ---
canon, groups, invalid = {}, defaultdict(list), []
for row, smi in enumerate(tqdm(smiles, desc="Parsing")):
    mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
    if mol is None:
        invalid.append(row)
        continue
    canon[row] = canonical(Chem.MolToSmiles(mol))
    groups[constitution(mol)].append(row)

# --- Exact duplicates ---
by_canon = defaultdict(list)
for row, smi in canon.items():
    by_canon[smi].append(row)
duplicates = {smi: rows for smi, rows in by_canon.items() if len(rows) > 1}

# --- Overlapping stereoisomers and enantiomer pairs ---
overlaps, enantiomers, truncated = [], [], []
cache = {}
for rows in tqdm([g for g in groups.values() if len(g) > 1], desc="Comparing"):
    isomers = {}
    for row in rows:
        smi = canon[row]
        if smi not in cache:
            cache[smi] = stereoisomers(smi)
        isomers[row], is_truncated = cache[smi]
        if is_truncated:
            truncated.append(row)
    mirrors = {s: mirror(s) for s in set().union(*isomers.values())}

    for a, b in combinations(rows, 2):
        pair = dict(row_a=a, row_b=b, smiles_a=smiles[a], smiles_b=smiles[b])
        shared = isomers[a] & isomers[b]
        for s in sorted(shared):
            overlaps.append({
                **pair,
                "shared_isomer": s,
                "exact_duplicate": canon[a] == canon[b],
            })

        as_written = canon[a] != canon[b] and mirror(canon[a]) == canon[b]
        seen = set()
        for s in sorted(isomers[a]):
            m = mirrors[s]
            if m != s and m in isomers[b] and frozenset((s, m)) not in seen:
                seen.add(frozenset((s, m)))
                enantiomers.append({
                    **pair,
                    "isomer_a": s,
                    "isomer_b": m,
                    "as_written": as_written,
                    "share_isomers": bool(shared),
                })

# --- Output ---
pair_cols = ["row_a", "row_b", "smiles_a", "smiles_b"]
save(
    [{"canonical_smiles": s, "count": len(r), "rows": ";".join(map(str, r))}
     for s, r in duplicates.items()],
    "duplicates.csv",
    ["canonical_smiles", "count", "rows"],
)
save(
    overlaps,
    "overlapping_stereoisomers.csv",
    pair_cols + ["shared_isomer", "exact_duplicate"],
)
save(
    enantiomers,
    "enantiomer_pairs.csv",
    pair_cols + ["isomer_a", "isomer_b", "as_written", "share_isomers"],
)
save(
    [{"row": r, "smiles": smiles[r]} for r in truncated],
    "truncated_entries.csv",
    ["row", "smiles"],
)
save(
    [{"row": r, "smiles": smiles[r]} for r in invalid],
    "invalid_smiles.csv",
    ["row", "smiles"],
)


def n_pairs(records):
    return len({(r["row_a"], r["row_b"]) for r in records})


print("Total entries:", len(smiles))
print("Unparseable entries:", len(invalid))
print("Unique molecules:", len(by_canon))
print("Duplicate groups:", len(duplicates))
print("Excess duplicate entries:", sum(len(r) - 1 for r in duplicates.values()))
print("Pairs with overlapping stereoisomers:", n_pairs(overlaps))
print("Pairs with enantiomeric stereoisomers:", n_pairs(enantiomers))
print("Pairs that are enantiomers as written:",
      n_pairs([r for r in enantiomers if r["as_written"]]))
print("Possibly truncated entries:", len(truncated))