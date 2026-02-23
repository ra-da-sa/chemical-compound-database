import streamlit as st # import streamlit library which will be used to build a GUI
import sqlite3
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Draw
import io

# -----------------------------
# part 1: page configuration
# set up the page configuration
st.set_page_config(page_title="Chemical Compound Database", layout="wide")

# add the title to the page
st.title("Chemical Compound Database")

# load the database using sqlite3
conn = sqlite3.connect("3174555.db") # the database should be the same working directory
# import all columns from the database (all attributes of the compound entity)
query = """
SELECT MolID, CompoundName, MolStructure, Formula,
       MolWeight, LogD, LogP,
       RingCount, RotatableBond, TPSA, HBD, HBA
FROM Compound
"""
df = pd.read_sql(query, conn)
conn.close()

# -----------------------------
# part 2: search bar
# add the search bar
search_query = st.text_input(
    " ", 
    placeholder="🔍 Search by compound name or formula" # add text to the search bar
)
# add search functions for the search bar
if search_query:
    df = df[
        df['CompoundName'].str.contains(search_query, case=False, na=False) | # function 1: search by compound name e.g. diazepam
        df['Formula'].str.contains(search_query, case=False, na=False) # function 2:  search by compound formula C16H13ClN2O
    ]

# -----------------------------
# part 3: sidebar
# add the "Sort Compounds" section header
st.sidebar.header("Sort Compounds") 
# create a list of parameters that can be used to sort the compounds
sort_options = {
    "MW": "MolWeight",
    "LogD": "LogD",
    "LogP": "LogP",
    "Rings": "RingCount",
    "RotB": "RotatableBond",
    "TPSA": "TPSA",
    "HBD": "HBD",
    "HBA": "HBA"
}
# create a dropdown menu to select sorting parameter
selected_label = st.sidebar.selectbox("Sort by", list(sort_options.keys()))
sort_column = sort_options[selected_label]
# create a button that allows users to sort the selected parameter in ascending or descending order
sort_order = st.sidebar.radio("Order", ["Ascending", "Descending"])
ascending = sort_order == "Ascending"

# -----------------------------
# add the "Quick Filters" section header
st.sidebar.header("Quick Filters")
# initialise session state for each filter
for rule in ["lipinski_active", "lead_active", "veber_active"]:
    if rule not in st.session_state:
        st.session_state[rule] = False

# create a sidebar button for Lipinski's Rule of Five
if st.sidebar.button("Lipinski's Rule of 5"):
    st.session_state.lipinski_active = not st.session_state.lipinski_active
# conditions for Lipinski's Rule of Five
if st.session_state.lipinski_active:
    st.sidebar.success("Lipinski's Rule of 5 Applied")
    df = df[
        (df["HBD"] <= 5) &
        (df["HBA"] <= 10) &
        (df["MolWeight"] < 500) &
        (df["LogP"] <= 5)
    ]

# create a sidebar button for Lead-likeness
if st.sidebar.button("Lead-likeness"):
    st.session_state.lead_active = not st.session_state.lead_active
# conditions for Lead-likeness
if st.session_state.lead_active:
    st.sidebar.success("Lead-likeness Applied")
    df = df[
        (df["MolWeight"] < 300) &
        (df["LogP"] < 3) &
        (df["HBD"] <= 3) &
        (df["HBA"] <= 3)
    ]

# create a sidebar button for Verber's Rule
if st.sidebar.button("Veber's Rule"):
    st.session_state.veber_active = not st.session_state.veber_active
# conditions for Verber's Rule
if st.session_state.veber_active:
    st.sidebar.success("Veber's Rule Applied")
    df = df[
        (df["RotatableBond"] <= 10) &
        (df["TPSA"] <= 140)
    ]

# -----------------------------
# add the "Custom Range Filters" section header (sliders)
st.sidebar.header("Custom Range Filters")
# float_range_filter() function generates a dynamic float range slider
def float_range_filter(df, column, label):
    if df[column].dropna().empty:
        return (0.0, 0.0)
    min_val = float(df[column].dropna().min())
    max_val = float(df[column].dropna().max())
    if min_val == max_val:
        min_val -= 0.5
        max_val += 0.5
    return st.sidebar.slider(label, min_val, max_val, (min_val, max_val))
# int_range_filter() function generates a dynamic integer range slider
def int_range_filter(df, column, label):
    if df[column].dropna().empty:
        return (0, 0)
    min_val = int(df[column].dropna().min())
    max_val = int(df[column].dropna().max())
    if min_val == max_val:
        min_val = max(0, min_val - 1)
        max_val += 1
    return st.sidebar.slider(label, min_val, max_val, (min_val, max_val))

# create sliders for each parameter
mw_range = float_range_filter(df, "MolWeight", "MW")
logd_range = float_range_filter(df, "LogD", "LogD")
logp_range = float_range_filter(df, "LogP", "LogP")
ring_range = int_range_filter(df, "RingCount", "Rings")
rotb_range = int_range_filter(df, "RotatableBond", "RotB")
tpsa_range = float_range_filter(df, "TPSA", "TPSA")
hbd_range = int_range_filter(df, "HBD", "HBD")
hba_range = int_range_filter(df, "HBA", "HBA")
# implement sliders
df = df[
    (df["MolWeight"].between(*mw_range)) &
    (df["LogD"].between(*logd_range)) &
    (df["LogP"].between(*logp_range)) &
    (df["RingCount"].between(*ring_range)) &
    (df["RotatableBond"].between(*rotb_range)) &
    (df["TPSA"].between(*tpsa_range)) &
    (df["HBD"].between(*hbd_range)) &
    (df["HBA"].between(*hba_range))
]

# -----------------------------
# part 4: show compound counts
df = df.sort_values(by=sort_column, ascending=ascending)
# display "Showing ... compounds" function under the search bar
st.write(f"Showing {len(df)} compounds")
st.markdown("<br>", unsafe_allow_html=True)

# -----------------------------
# part 5: RDKit image rendering
# mol_to_image() function converts MolBlock string into an RDKit image (image rendering)
def mol_to_image(mol_block, size=(250, 250)):
    mol = Chem.MolFromMolBlock(mol_block)
    if mol:
        return Draw.MolToImage(mol, size=size)
    return None

# -----------------------------
# part 6: download each molecule into .SDF file 
# molblock_to_sdf_bytes() function convert MolBlock and properties into downloadable .SDF file
def molblock_to_sdf_bytes(row):
    mol = Chem.MolFromMolBlock(row["MolStructure"])
    if not mol:
        return None

    # add the attributes' values into the .SDF
    mol.SetProp("_Name", row["CompoundName"])
    mol.SetProp("Formula", str(row["Formula"]))
    mol.SetProp("MolWeight", str(row["MolWeight"]))
    mol.SetProp("LogD", str(row["LogD"]))
    mol.SetProp("LogP", str(row["LogP"]))
    mol.SetProp("RingCount", str(row["RingCount"]))
    mol.SetProp("RotatableBond", str(row["RotatableBond"]))
    mol.SetProp("TPSA", str(row["TPSA"]))
    mol.SetProp("HBD", str(row["HBD"]))
    mol.SetProp("HBA", str(row["HBA"]))

    buffer = io.StringIO()
    writer = Chem.SDWriter(buffer)
    writer.write(mol)
    writer.close()

    return buffer.getvalue().encode("utf-8")

# -----------------------------
# part 7: display table headers on a GUI
cols = st.columns(13)
headers = [
    "ID", "Name", "Structure", "Formula",
    "MW", "LogD", "LogP",
    "Rings", "RotB", "TPSA", "HBD", "HBA", "Download"
]
for col, header in zip(cols, headers):
    col.markdown(f"**{header}**")

st.markdown("---")

# -----------------------------
# part 8: display filtered rows on a GUI
for _, row in df.iterrows():
    cols = st.columns(13) # total column numbers 

    cols[0].markdown(str(row['MolID']))
    cols[1].markdown(row['CompoundName'])
    # render and display the image of compound's structure
    mol_img = mol_to_image(row['MolStructure'], size=(200, 200))
    if mol_img:
        cols[2].image(mol_img)

    cols[3].markdown(row['Formula'])
    cols[4].markdown(f"{row['MolWeight']:.2f}")
    cols[5].markdown(f"{row['LogD']:.2f}")
    cols[6].markdown(f"{row['LogP']:.2f}")
    cols[7].markdown(str(row['RingCount']))
    cols[8].markdown(str(row['RotatableBond']))
    cols[9].markdown(f"{row['TPSA']:.2f}")
    cols[10].markdown(str(row['HBD']))
    cols[11].markdown(str(row['HBA']))

    # implement download button
    sdf_bytes = molblock_to_sdf_bytes(row)
    if sdf_bytes:
        cols[12].download_button(
            label="↓",
            data=sdf_bytes,
            file_name=f"{row['CompoundName']}.sdf",
            mime="chemical/x-mdl-sdfile",
            key=f"download_{row['MolID']}",
            help="Download SDF",
            use_container_width=False
)