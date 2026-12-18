from collections import defaultdict
import numpy as np
import pandas as pd
from damply import dirs
from rdkit import Chem
from tqdm import tqdm

enantiomers = pd.read_csv(dirs.PROCDATA / "enantiomer_pairs.csv")
isomers = pd.read_csv(dirs.PROCDATA / "overlapping_stereoisomers.csv")

whim_dfs = {
    "Highest Prob": pd.read_parquet(dirs.RAWDATA / "GEOM" / "WHIM_hp.parquet"),
    "Average": pd.read_parquet(dirs.RAWDATA / "GEOM" / "WHIMS_avg.parquet"),
    "Weighted Average": pd.read_parquet(dirs.RAWDATA / "GEOM" / "WHIMS_wavg.parquet"),
}


def canonicalize(smi: str) -> str | None:
    if not isinstance(smi, str) or not smi:
        return None
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, canonical=True)


# Map raw or canonicalized SMILES -> exact GEOM.Source.SMILES index string
index_lookup: dict[str, str] = {}
for df in whim_dfs.values():
    for geom_smi in df["GEOM.Source.SMILES"].dropna().unique():
        index_lookup.setdefault(geom_smi, geom_smi)
        c_smi = canonicalize(geom_smi)
        if c_smi:
            index_lookup.setdefault(c_smi, geom_smi)


def to_geom_index_smiles(smi: str) -> str | None:
    if smi in index_lookup:
        return index_lookup[smi]
    c_smi = canonicalize(smi)
    if c_smi and c_smi in index_lookup:
        return index_lookup[c_smi]
    return None


# Build {whim_type: {geom_index_smiles: 1D_float_array}}
whim_maps: dict[str, dict[str, np.ndarray]] = {}
for kind, df in whim_dfs.items():
    emb_cols = [c for c in df.columns if c.startswith("WHIM")]
    lookup: dict[str, np.ndarray] = {}
    for smi, grp in df.groupby("GEOM.Source.SMILES", sort=False):
        arr = grp[emb_cols].to_numpy(dtype=np.float64)
        lookup[smi] = arr[0]
    whim_maps[kind] = lookup


def compare_same_whim_type(pairs_df: pd.DataFrame) -> pd.DataFrame:
    out = defaultdict(list)

    for _, row in tqdm(pairs_df.iterrows(), total=len(pairs_df)):
        idx_s1 = to_geom_index_smiles(row["smiles_a"])
        idx_s2 = to_geom_index_smiles(row["smiles_b"])
        if idx_s1 is None or idx_s2 is None:
            continue

        for kind, lookup in whim_maps.items():
            v1 = lookup.get(idx_s1)
            v2 = lookup.get(idx_s2)
            if v1 is None or v2 is None or v1.shape != v2.shape:
                continue
            if np.array_equal(v1, v2):
                out["smiles_a"].append(idx_s1)
                out["smiles_b"].append(idx_s2)
                out["WHIM Type"].append(kind)

    if not out:
        return pd.DataFrame(columns=["smiles_a", "smiles_b", "WHIM Type"])

    return (
        pd.DataFrame(out)
        .drop_duplicates(subset=["smiles_a", "smiles_b", "WHIM Type"])
        .reset_index(drop=True)
    )


en_pairs = (
    compare_same_whim_type(enantiomers)
    .drop_duplicates(subset=["smiles_a", "smiles_b", "WHIM Type"])
    .reset_index(drop=True)
)
en_pairs.to_csv(dirs.PROCDATA / "enantiomer_whims.csv", index=False)

iso_pairs = (
    compare_same_whim_type(isomers)
    .drop_duplicates(subset=["smiles_a", "smiles_b", "WHIM Type"])
    .reset_index(drop=True)
)
iso_pairs.to_csv(dirs.PROCDATA / "isomer_whims.csv", index=False)