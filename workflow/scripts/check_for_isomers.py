### to check for different types of isomer we need:

## Constitutional isomers ==> same atom connectivity, different 
## Stereoisomers ==> same atoms, same connectivity 
## subclasses of stereoisomers 
    ## if it counts as breaking bonds then configurational isomers
    ## else conformers


import shutil
import time
from pathlib import Path
from urllib.request import Request, urlopen
from damply import dirs 
from download_utils import download_to_path
import pandas as pd
from itertools import combinations
from mol_utils import *
import sys
import tqdm
import math
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers


#Check the colData 
print("reading int data")
path = dirs.RAWDATA / "GEOM"/ "colData.tsv"
df = pd.read_csv(path, sep="\t")

total_combinations = math.comb(len(df['GEOM.Source.SMILES'].values), 2)


mol_pairs = combinations(df['GEOM.Source.SMILES'].values,2)

# mol_pairs = combinations(df['GEOM.Source.SMILES'].values,2)
source_isomerics = []
TOTAL_MOLS = len(df['GEOM.Source.SMILES'].values)

for smi in tqdm.tqdm(df['GEOM.Source.SMILES'].values,total= TOTAL_MOLS):
    if is_plausibly_isomeric(smi):
        source_isomerics.append(smi)

    # mol = Chem.MolFromSmiles(m1)

source_isomerics = sorted(list(source_isomerics))

with open(dirs.PROCDATA / "isomeric_mols.txt","w") as ostream:
    ostream.writelines([x+"\n" for x in source_isomerics])


with open(dirs.PROCDATA / "isomeric_counts.txt","w") as ostream:
    ostream.writelines(f"Percentage of molecules with isomeric information in the index is: {len(source_isomerics)/TOTAL_MOLS}")



from rdkit import Chem
from collections import defaultdict
from tqdm import tqdm
from collections import Counter

canonical_smiles = []

for smi in tqdm(df['GEOM.Source.SMILES'].values):
    mol = Chem.MolFromSmiles(smi)

    if mol is None:
        continue

    canonical = Chem.MolToSmiles(
        mol,
        canonical=True,
        isomericSmiles=True
    )

    canonical_smiles.append(canonical)

counts = Counter(canonical_smiles)

duplicates = {
    smiles: count
    for smiles, count in counts.items()
    if count > 1
}

print("Total entries:", len(df['GEOM.Source.SMILES'].values))
print("Unique molecules:", len(counts))
print("Duplicate groups:", len(duplicates))
print("Excess duplicate entries:", sum(v - 1 for v in duplicates.values()))



isomer_to_parents = defaultdict(set)

for idx, smiles in tqdm(enumerate(df['GEOM.Source.SMILES'].values),total=len(df['GEOM.Source.SMILES'].values)):
    mol = Chem.MolFromSmiles(smiles)

    if mol is None:
        continue

    isomers = EnumerateStereoisomers(mol)

    for iso in isomers:
        canonical = Chem.MolToSmiles(
            iso,
            canonical=True,
            isomericSmiles=True
        )

        isomer_to_parents[canonical].add(idx)

# Find pairs sharing at least one stereoisomer
overlapping_pairs = set()

for parents in isomer_to_parents.values():
    if len(parents) > 1:
        overlapping_pairs.update(combinations(sorted(parents), 2))

print("Overlapping pairs:", len(overlapping_pairs))
print(overlapping_pairs)

