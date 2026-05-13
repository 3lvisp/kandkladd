import numpy as np
from Bio.PDB import PDBParser
import sys
import os
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


# ------- User settings - adjust these! -------
folder_name = "five_musks_et_al_og"
desired_order = ["1DUJ", "cluster_087", "cluster_019", "cluster_027", "cluster_055", "cluster_081", "1S2H"]
output_name = "mad2_lddt_lapptäcke"
protein_name = "Mad2"
# ---------------------------------------------


def get_coords(pdb_file):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('p', pdb_file)

    coords = {}
    model = structure[0]
    target_chain = list(model.get_chains())[0]
    for residue in target_chain:
        # Kontrollera att det är en vanlig aminosyra och har CA
        if "CA" in residue:
            res_num = residue.get_id()[1] # Hämtar sekvensnumret
            coords[res_num] = residue["CA"].get_coord()
    return coords


def fast_lddt(coords1_dict, coords2_dict, cutoff=15.0, thresholds=[0.5, 1.0, 2.0, 4.0]):
    # Hitta de restnummer som finns i BÅDA filerna
    common_res = sorted(set(coords1_dict.keys()) & set(coords2_dict.keys()))
    
    if not common_res: # completely wacky
        return np.nan

    # Skapa arrayer med koordinater för bara de gemensamma resterna
    coords1 = np.array([coords1_dict[r] for r in common_res])
    coords2 = np.array([coords2_dict[r] for r in common_res])

    diff1 = coords1[:, None, :] - coords1[None, :, :]
    dist1 = np.sqrt(np.sum(diff1**2, axis=-1))
    
    diff2 = coords2[:, None, :] - coords2[None, :, :]
    dist2 = np.sqrt(np.sum(diff2**2, axis=-1))
    
    mask = (dist1 < cutoff) & (dist1 > 0)
    dist_diff = np.abs(dist1 - dist2)
    
    results = []
    for t in thresholds:
        n_preserved = np.sum((dist_diff < t) & mask)
        n_total = np.sum(mask)
        results.append(n_preserved / n_total)
    
    return np.mean(results)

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

    # Cache för koordinater så vi inte läser samma fil 100 gånger
    coord_cache = {f: get_coords(f) for f in pdb_files}

    for i in range(num_files):
        for j in range(num_files):
            if i == j:
                matrix[i, j] = 1.0  # Identiska filer har 1.0 i lDDT
            elif i < j:
                score = fast_lddt(coord_cache[pdb_files[i]], coord_cache[pdb_files[j]])
                matrix[i, j] = score
                matrix[j, i] = score # Matrisen är symmetrisk

    # Skapa en snygg DataFrame för utskrift
    df = pd.DataFrame(matrix, index=file_names, columns=file_names)
    
    print("\n--- lDDT Korrelationsmatris ---")
    print(df.round(3).to_string())

    # Generera en matris i png-format   
    print("\nGenererar PNG-fil...")
    sns.set_theme(style="white")
    
    # 1. Korta ner namnen (tar bara de första 15 tecknen + modellnummer)
    #short_names = sorted([f"{n.removesuffix('.pdb')[-3:]}" for n in file_names if ])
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
        cbar_kws={"shrink": .8, "label": "lDDT Similarity"},
        xticklabels=True, yticklabels=True,)
        #dendrogram_ratio=None) # Hide the column tree
    

    # 4. Rotera namnen så de tar mindre plats horisontellt
    plt.xticks(rotation=45, ha='right', fontsize=8)
    plt.yticks(fontsize=8)
    
    plt.title(f"lDDT Matrix: {num_files} {protein_name} Models", fontsize=16)

    # output path
    png_output_path = folder_path / f"{output_name}.png"
    csv_output_path = folder_path / f"{output_name}.csv"
    # Save the figure and the matrix
    plt.savefig(png_output_path, dpi=300, bbox_inches='tight') 
    df_sorted.to_csv(csv_output_path)

    print(f"Klart! Matris sparad som: {output_name}")