import numpy as np
from Bio.PDB import PDBParser
import sys
import os
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
from tmtools.io import get_structure, get_residue_data
from tmtools import tm_align


# ------- User settings - adjust these! -------
folder_name = "five_musks_et_al_og"
desired_order = ["1DUJ", "cluster_087", "cluster_019", "cluster_027", "cluster_055", "cluster_081", "1S2H"]
output_name = "mad2_tm_lapptäcke"
protein_name = "Mad2"
# ---------------------------------------------


# Create a function for calculating tm score using tmtools
def calc_tm_score(model_path, reference_path):
    model_structure = get_structure(model_path)
    ref_structure = get_structure(reference_path)

    model_chain = next(model_structure.get_chains())
    ref_chain = next(ref_structure.get_chains())

    model_coords, model_seq = get_residue_data(model_chain)
    ref_coords, ref_seq = get_residue_data(ref_chain)

    res = tm_align(model_coords, ref_coords, model_seq, ref_seq)

    tm_score = max(res.tm_norm_chain2, res.tm_norm_chain1) # Ta det högsta av de två normaliserade TM-scorerna
    return tm_score

if __name__ == "__main__":
    folder_path = Path(folder_name)

    # Hitta alla .pdb-filer i mappen
    pdb_files = sorted([f for f in folder_path.glob("*.pdb")])

    if not pdb_files:
        print(f"Inga PDB-filer hittades i {folder_path}")
        sys.exit(1)

    num_files = len(pdb_files)
    file_names = [f.name for f in pdb_files]
    
    # Skapa en tom matris för poängen
    matrix = np.zeros((num_files, num_files))

    print(f"Analyserar {num_files} filer... Det här kan ta en stund.")

    for i in range(num_files):
        for j in range(num_files):
            if i == j:
                matrix[i, j] = 1.0 # Identiska filer har 1.0 i TM Score
            elif i < j:
                tm_score = calc_tm_score(pdb_files[i], pdb_files[j])
                matrix[i, j] = tm_score
                matrix[j, i] = tm_score # Matrisen är symmetrisk

        # Skapa en snygg DataFrame för utskrift
        df = pd.DataFrame(matrix, index=file_names, columns=file_names)

    # Make TM matrix  
    print("\nGenererar PNG-fil...")
    sns.set_theme(style="white")
    
    short_names = [f.removesuffix(".pdb") for f in file_names]
    df.index = short_names
    df.columns = short_names

    # 2. Skala storleken efter antal filer
    scale = max(8, num_files * 0.4)
    fig, ax = plt.subplots(figsize=(scale, scale))

    df_sorted = df.loc[desired_order, desired_order]
    # 3. Heatmap-inställningar för hög densitet
    sns.heatmap(
        df_sorted, 
        annot=num_files < 15, # Siffror bara om det är få filer
        cmap="magma",         # Magma ger ofta bättre kontrast än Viridis för lDDT
        vmin=0, vmax=1.0, 
        square=True,
        cbar_kws={"shrink": .8, "label": "TM Score"},
        xticklabels=True, yticklabels=True,)
        #dendrogram_ratio=None) # Hide the column tree
    

    # 4. Rotera namnen så de tar mindre plats horisontellt
    plt.xticks(rotation=45, ha='right', fontsize=8)
    plt.yticks(fontsize=8)
    
    plt.title(f"TM Matrix: {num_files} {protein_name} Models", fontsize=16)

    # output path
    png_output_path = folder_path / f"{output_name}.png"
    csv_output_path = folder_path / f"{output_name}.csv"
    # Save the figure and the matrix
    plt.savefig(png_output_path, dpi=300, bbox_inches='tight') 
    df_sorted.to_csv(csv_output_path)

    print(f"Klart! Matris sparad som: {output_name}")