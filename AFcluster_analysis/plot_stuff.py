# ------ Input file names and the categories in your csv file ------
csv_file = "../KaiB_AFcluster_analysis.csv"
rmsd1_name = "rmsd_4KSOchainA"
rmsd2_name = "rmsd_5N8YchainG"
tm1_name = "tm_4KSOchainA"
tm2_name = "tm_5N8YchainG"
lddt1_name = "lddt_4KSOchainA"
lddt2_name = "lddt_5N8YchainG"
# ------------------------------------------------------------------
# !!!You will need to change the plot titles down below as well, otherwise they will be misleading!!!


import pandas as pd
import matplotlib.pyplot as plt


df = pd.read_csv(csv_file)

def make_plots():
    # Plot stuff
    cmap = "viridis" 
    alpha = 0.7  # Opaqueness of scatters
    vmin = 50
    vmax = 90

    df = pd.read_csv(csv_file) # Read in the data

    # ----- Plot tm1 vs tm2 -----
    fig1, ax1 = plt.subplots(figsize=(12,6))
    sc = ax1.scatter(df[tm1_name], df[tm2_name], c=df["mean_plddt"], cmap=cmap, alpha=alpha, vmin=vmin, vmax=vmax)
    # Annotate the top entries
    top_tm1 = df.loc[df[tm1_name].idxmax()]
    top_tm2 = df.loc[df[tm2_name].idxmax()]
    ax1.annotate(top_tm1["idx"], xy=(top_tm1[tm1_name], top_tm1[tm2_name]), xytext=(3,3), textcoords="offset points")
    ax1.annotate(top_tm2["idx"], xy=(top_tm2[tm1_name], top_tm2[tm2_name]), xytext=(3,3), textcoords="offset points")

    fig1.colorbar(sc, ax=ax1, label="Mean pLDDT")
    ax1.grid(True)
    ax1.axline((0, 0), slope=1, color="grey", linestyle=":", alpha=0.5) # x=y helper-line
    ax1.set_xlim(0, 1)
    ax1.set_ylim(0, 1)

    ax1.set_xlabel("TM score on 4KSO chain A")
    ax1.set_ylabel("TM score on 5N8Y chain G")
    ax1.set_title("TM scores of AFcluster predictions on two different folds of KaiB")
    fig1.savefig(f"KaiB_TM_all.png")

    # ----- Plot rmsd1 vs rmsd2 -----
    fig2, ax2 = plt.subplots(figsize=(12,6))
    sc = ax2.scatter(df[rmsd1_name], df[rmsd2_name], c=df["mean_plddt"], cmap=cmap, alpha=alpha, vmin=vmin, vmax=vmax)
    # Annotate the top entries
    top_rmsd1 = df.loc[df[rmsd1_name].idxmin()]
    top_rmsd2 = df.loc[df[rmsd2_name].idxmin()]
    ax2.annotate(top_rmsd1["idx"], xy=(top_rmsd1[rmsd1_name], top_rmsd1[rmsd2_name]), xytext=(-20,0), textcoords="offset points")
    ax2.annotate(top_rmsd2["idx"], xy=(top_rmsd2[rmsd1_name], top_rmsd2[rmsd2_name]), xytext=(0,-10), textcoords="offset points")

    fig2.colorbar(sc, ax=ax2, label="Mean pLDDT")
    ax2.grid(True)
    ax2.axline((0, 0), slope=1, color="grey", linestyle=":", alpha=0.5) # x=y helper-line
    ax2.set_xlim(0, 14)
    ax2.set_ylim(0, 14)

    ax2.set_xlabel("RMSD against 4KSO chain A [Å]")
    ax2.set_ylabel("RMSD against 5N8Y chain G [Å]")
    ax2.set_title("RMSD of AFcluster predictions against two different folds of KaiB")
    fig2.savefig(f"KaiB_RMSD_all.png") 

    # ----- Plot lddt1 vs lddt2 -----
    fig3, ax3 = plt.subplots(figsize=(12,6))
    sc = ax3.scatter(df[lddt1_name], df[lddt2_name], c=df["mean_plddt"], cmap=cmap, alpha=alpha, vmin=vmin, vmax=vmax)
    # Annotate the top entries
    top_lddt1 = df.loc[df[lddt1_name].idxmax()]
    top_lddt2 = df.loc[df[lddt2_name].idxmax()]
    ax3.annotate(top_lddt1["idx"], xy=(top_lddt1[lddt1_name], top_lddt1[lddt2_name]), xytext=(3,3), textcoords="offset points")
    ax3.annotate(top_lddt2["idx"], xy=(top_lddt2[lddt1_name], top_lddt2[lddt2_name]), xytext=(3,3), textcoords="offset points")

    fig3.colorbar(sc, ax=ax3, label="Mean pLDDT")
    ax3.grid(True)
    ax3.axline((0, 0), slope=1, color="grey", linestyle=":", alpha=0.5) # x=y helper-line
    ax3.set_xlim(0, 1)
    ax3.set_ylim(0, 1)

    ax3.set_xlabel("lDDT against 4KSO chain A")
    ax3.set_ylabel("lDDT against 5N8Y chain G")
    ax3.set_title("lDDT of AFcluster predictions against two different folds of KaiB")
    fig3.savefig(f"KaiB_lDDT_all.png") 
#make_plots()


def plot_selection(df, selection_idxs):
    # Plot stuff
    cmap = "viridis" 
    alpha = 0.7  # Opaqueness of scatters
    vmin = 50
    vmax = 90
    df_selection = df[df["idx"].isin(selection_idxs)] # <-- The selection
    print(df_selection.shape)
    # ----- Plot RMSD for a selection -----
    fig3, ax3 = plt.subplots(figsize=(12,6))
    sc = ax3.scatter(df_selection[rmsd1_name], df_selection[rmsd2_name], c=df_selection["mean_plddt"], cmap=cmap, alpha=alpha, vmin=vmin, vmax=vmax)
    for i, row in df_selection.iterrows():
        xy = [row[rmsd1_name], row[rmsd2_name]]
        offset = -8 if i % 2==0 else 3
        ax3.annotate(row["idx"], xy, xytext=(3, offset), textcoords="offset points")

    fig3.colorbar(sc, ax=ax3, label="Mean pLDDT")
    ax3.grid(True)
    ax3.axline((0, 0), slope=1, color="grey", linestyle=":", alpha=0.5) # x=y helper-line
    #ax2.set_xlim(0, 14)
    #ax2.set_ylim(0, 14)

    ax3.set_xlabel("RMSD against 4KSO chain A [Å]")
    ax3.set_ylabel("RMSD against 5N8Y chain G [Å]")
    ax3.set_title("RMSD of top AFcluster predictions against two different folds of KaiB")
    fig3.savefig(f"KaiB_extended_rmsd.png") 

        # ----- Plot tm for a selection -----
    fig4, ax4 = plt.subplots(figsize=(12,6))
    sc = ax4.scatter(df_selection[tm1_name], df_selection[tm2_name], c=df_selection["mean_plddt"], cmap=cmap, alpha=alpha, vmin=vmin, vmax=vmax)
    for _, row in df_selection.iterrows():
        xy = [row[tm1_name], row[tm2_name]]
        offset = -8 if i % 2==0 else 3
        ax4.annotate(row["idx"], xy, xytext=(2, offset), textcoords="offset points")

    fig4.colorbar(sc, ax=ax4, label="Mean pLDDT")
    ax4.grid(True)
    ax4.axline((0, 0), slope=1, color="grey", linestyle=":", alpha=0.5) # x=y helper-line
    ax4.set_xlim(0, 1)
    ax4.set_ylim(0, 1)

    ax4.set_xlabel("TM score on 4KSO chain A")
    ax4.set_ylabel("TM score on 5N8Y chain G")
    ax4.set_title("TM scores of top AFcluster predictions on two different folds of KaiB")
    fig4.savefig(f"KaiB_extended_tm.png") 

    # ----- Plot lddt for a selection-----
    fig5, ax5 = plt.subplots(figsize=(12,6))
    sc = ax5.scatter(df_selection[lddt1_name], df_selection[lddt2_name], c=df_selection["mean_plddt"], cmap=cmap, alpha=alpha, vmin=vmin, vmax=vmax)
    for _, row in df_selection.iterrows():
        xy = [row[lddt1_name], row[lddt2_name]]
        ax5.annotate(row["idx"], xy, xytext=(3, 3), textcoords="offset points")

    fig5.colorbar(sc, ax=ax5, label="Mean pLDDT")
    ax5.grid(True)
    ax5.axline((0, 0), slope=1, color="grey", linestyle=":", alpha=0.5) # x=y helper-line
    ax5.set_xlim(0, 1)
    ax5.set_ylim(0, 1)

    ax5.set_xlabel("lDDT score on 4KSO chain A")
    ax5.set_ylabel("lDDT score on 5N8Y chain G")
    ax5.set_title("lDDT scores of top AFcluster predictions on two different folds of KaiB")
    fig5.savefig(f"KaiB_extended_lddt.png") 

#plot_selection(df, [33, 48, 72, 94, 102, 114])


# ----- Print the best predictions for each value -----
print("Best ranking in RMSD vs 4KSO:\n")
print(df.sort_values(rmsd1_name)[:5], end="\n\n")

print("Best ranking in RMSD vs 5N8Y:\n")
print(df.sort_values(rmsd2_name)[:5], end="\n\n")

print("Best ranking in TM vs 4KSO:\n")
print(df.sort_values(tm1_name, ascending=False)[:5], end="\n\n")

print("Best ranking in TM vs 5N8Y:\n")
print(df.sort_values(tm2_name, ascending=False)[:5], end="\n\n")

print("Best ranking in lDDT vs 4KSO:\n")
print(df.sort_values(lddt1_name, ascending=False)[:5], end="\n\n")

print("Best ranking in lDDT vs 5N8Y:\n")
print(df.sort_values(lddt2_name, ascending=False)[:5], end="\n\n")