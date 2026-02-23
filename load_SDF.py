# loadSDF class loads different section in an .SDF (i.e., attributes) onto a SQLite database
import sqlite3
from rdkit import Chem
from rdkit.Chem import Descriptors, Crippen, Lipinski, rdMolDescriptors

# load() function reads an .SDF file, extracts relevant information (i.e., attributes), and loads them onto a SQLite database.
class loadSDF:
    def __init__(self, db_path, sdf_path):
        self.db_path = db_path # database path
        self.sdf_path = sdf_path # file path

    def load(self):
        conn = sqlite3.connect(self.db_path) # connect to the SQLite database
        cursor = conn.cursor()
        # read all molecules from .SDF file
        molecules = Chem.SDMolSupplier(self.sdf_path)
        # loop through each molecule in molecules (line 15)
        for mol in molecules:
            if mol is None: # skip the molecule if invalid or unreadable
                continue
            # extract the compound name of the molecule
            compound_name = (
                mol.GetProp("_Name")
                if mol.HasProp("_Name")
                else "Unknown"
            )
            # extract the mol_ID from the molecule
            if mol.HasProp("Mol_ID"):
                raw_id = mol.GetProp("Mol_ID").strip() 
                clean_id = raw_id.replace(",", "") # remove "," from the mol_ID (1,891 becomes 1891)
                mol_id = int(clean_id) # convert the cleaned mol_ID into an integer 
            else:
                print(f"Mol_ID missing for {compound_name}") # notify the user that the mol_ID is missing
                continue # skip to the next molecule
            # extract the molecular structure in the MolBlock format
            mol_block = Chem.MolToMolBlock(mol)
            # extract and compute the attributes for each molecule
            formula = rdMolDescriptors.CalcMolFormula(mol) # formula
            mol_weight = round(Descriptors.MolWt(mol), 2) # MW
            logp = round(Crippen.MolLogP(mol), 2) # LogP
            logd = round(float(mol.GetProp("LogD").strip()), 2) # logD
            ring_count = rdMolDescriptors.CalcNumRings(mol) # ring count 
            rotatable_bonds = rdMolDescriptors.CalcNumRotatableBonds(mol) # rotatable bonds
            tpsa = round(rdMolDescriptors.CalcTPSA(mol), 2) # TPSA
            hbd = Lipinski.NumHDonors(mol) # HBD
            hba = Lipinski.NumHAcceptors(mol) # HDA
            # inter the extracted information of each molecule into the Compound entity within the database
            cursor.execute("""
                INSERT OR REPLACE INTO Compound
                (CompoundName, MolID, MolStructure, Formula,
                 MolWeight, LogD, LogP, RingCount,
                 RotatableBond, TPSA, HBD, HBA)
                VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
            """, (
                compound_name,
                mol_id,
                mol_block,
                formula,
                mol_weight,
                logd,
                logp,
                ring_count,
                rotatable_bonds,
                tpsa,
                hbd,
                hba
            ))
        # save all changes to the database
        conn.commit()
        # close database connection
        conn.close()