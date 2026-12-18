import pandas as pd
from damply import dirs



ent = pd.read_csv(dirs.PROCDATA / "enantiomer_whims.csv")
iso = pd.read_csv(dirs.PROCDATA / "isomer_whims.csv")

colData = pd.read_csv(dirs.RAWDATA / "HDD"/ "colData.tsv",sep="\t")

for idx, row in ent.iterrows():
    t = colData[colData['GEOM.Source.SMILES']==row['smiles_a']]
    s = colData[colData['GEOM.Source.SMILES']==row['smiles_b']]
    print(t)
    print(s)