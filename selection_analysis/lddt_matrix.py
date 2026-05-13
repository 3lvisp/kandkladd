# This script generates a matrix of lDDT-similarities between all .pdb files in a folder, 
# and saves it as both a dataframe in a .csv and an image as .png.

# ------- User settings - adjust these! -------
folder_name = "five_musks_et_al_og"
desired_order = ["1DUJ", "cluster_087", "cluster_019", "cluster_027", "cluster_055", "cluster_081", "1S2H"]
output_name = "mad2_lddt_lapptäcke"
protein_name = "Mad2"
# ---------------------------------------------


import numpy as np
from Bio.PDB import PDBParser
from pathlib import Path
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns


def get_coords(pdb_file):
    parser = PDBParser(QUIET=True)
    structure = parser.get_structure('p', pdb_file)

    coords = {}
    model = structure[0]
    target_chain = list(model.get_chains())[0]
    for residue in target_chain:
        # Make sure it is a standard amino acid with a CA atom
        if "CA" in residue:
            res_num = residue.get_id()[1] # Fetch the residue number
            coords[res_num] = residue["CA"].get_coord()
    return coords


def fast_lddt(coords1_dict, coords2_dict, cutoff=15.0, thresholds=[0.5, 1.0, 2.0, 4.0]):
    # Locate residue numbers that are present in both structures
    common_res = sorted(set(coords1_dict.keys()) & set(coords2_dict.keys()))
    
    if not common_res: # In case nothing seems to match, return NaN
        return np.nan

    # Create coordinate arrays for the common residues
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

    # Locate all .pdb files in the input folder
    pdb_files = sorted([f for f in folder_path.glob("*.pdb")])

    if not pdb_files:
        raise FileNotFoundError(f"No .pdb files found in {folder_path}")
        
    num_files = len(pdb_files)
    file_names = [f.name for f in pdb_files]
    
    # Create a blank matrix for the scores
    matrix = np.zeros((num_files, num_files))

    print(f"Analyzing {num_files} files...")

    # Cache for coordinates so we don't read the same file multiple times
    coord_cache = {f: get_coords(f) for f in pdb_files}

    for i in range(num_files):
        for j in range(num_files):
            if i == j:
                matrix[i, j] = 1.0  # Identical structures get an lDDT score of 1
            elif i < j:
                score = fast_lddt(coord_cache[pdb_files[i]], coord_cache[pdb_files[j]])
                matrix[i, j] = score
                matrix[j, i] = score # The matrix is symmetric

    # Create a dataframe
    df = pd.DataFrame(matrix, index=file_names, columns=file_names)
    
    print("\n--- lDDT Correlation Matrix ---")
    print(df.round(3).to_string())

    # Create the image of the matrix  
    print("\nGenerating PNG file...")
    sns.set_theme(style="white")
    
    short_names = [f.removesuffix(".pdb") for f in file_names] # Remove the file extension for nicer labels
    df.index = short_names
    df.columns = short_names

    # Plot settings
    scale = max(8, num_files * 0.4)
    fig, ax = plt.subplots(figsize=(scale, scale))

    df_sorted = df.loc[desired_order, desired_order]
    # Plot the heatmap, alternatively sns.clustermap can be used and "desired order" (at the top) can be left out
    sns.heatmap(
        df_sorted, 
        annot=num_files < 15, # Siffror bara om det är få filer
        cmap="magma",         # Magma ger ofta bättre kontrast än Viridis för lDDT
        vmin=0, vmax=1.0, 
        square=True,
        cbar_kws={"shrink": .8, "label": "lDDT Similarity"},
        xticklabels=True, yticklabels=True,)
    
    # More plot settings
    plt.xticks(rotation=45, ha='right', fontsize=8)
    plt.yticks(fontsize=8)
    
    plt.title(f"lDDT Matrix: {num_files} {protein_name} Models", fontsize=16)

    # output path
    png_output_path = folder_path / f"{output_name}.png"
    csv_output_path = folder_path / f"{output_name}.csv"

    # Save the figure and the matrix
    plt.savefig(png_output_path, dpi=300, bbox_inches='tight') 
    df_sorted.to_csv(csv_output_path)

    print(f"Done! Matrix saved as: {output_name}")