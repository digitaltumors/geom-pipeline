import rdkit
from rdkit import Chem
from rdkit.Chem import Draw, Descriptors, Crippen, rdMolDescriptors
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
import re 


def canonicalize_smiles(smiles):
    m = Chem.MolFromSmiles(smiles)
    return  Chem.MolToSmiles(m) if m is not None else None


def is_plausibly_isomeric(smi):
    pattern = r'[/\\]|,@|@@|\[\d+[A-Za-z]\]'
    return re.search(pattern, smi) is not None



def are_enantiomers(smi1, smi2):
    #https://github.com/rdkit/rdkit/discussions/7169
    mol1 = Chem.MolFromSmiles(smi1)
    assert mol1
    mol2 = Chem.MolFromSmiles(smi2)
    assert mol2
    can_smi1 = Chem.MolToSmiles(mol1)
    can_smi2 = Chem.MolToSmiles(mol2)
    return ("@" in can_smi1 and "@" in can_smi2
        and can_smi1.replace(
            "@@", "__DOUBLE_AT__"
        ).replace("@", "@@").replace(
            "__DOUBLE_AT__", "@"
        ) == can_smi2)
