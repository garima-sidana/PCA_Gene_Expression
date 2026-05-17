#PCA on Breast Cancer Gene Expression Data (GEO: GSE5325)

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA


#Loading the required data
gene_expression_matrix = pd.read_csv("data/filtered.tsv", sep="\t")   #here, rows=patients and columns=gene IDs

gene_expression_matrix.columns = gene_expression_matrix.columns.str.strip().astype(int)  #cleanup

#labels: 1 = ER+ (estrogen receptor positive), 0 = ER- (negative)
patient_labels = pd.read_csv(
    "data/class.tsv", sep="\t", header=None, names=["er_status"]
)

#gene ID -> gene name mapping
gene_annotation = pd.read_csv("data/columns.tsv", sep="\t", comment="#",usecols=["ID", "GeneSymbol"]).set_index("ID")

print(f"Expression matrix: {gene_expression_matrix.shape[0]} patients, "f"{gene_expression_matrix.shape[1]} genes")
print(f"ER+ patients: {(patient_labels['er_status'] == 1).sum()}, "f"ER- patients: {(patient_labels['er_status'] == 0).sum()}")


#from the file: XBP1 -> gene ID 4404, GATA3 -> gene ID 4359
XBP1_GENE_ID  = 4404
GATA3_GENE_ID = 4359

xbp1_expression  = gene_expression_matrix[XBP1_GENE_ID].values   
gata3_expression = gene_expression_matrix[GATA3_GENE_ID].values   
er_status        = patient_labels["er_status"].values              

# Separate indices for coloring two classes
er_positive_idx = er_status == 1   #ER+ (red)
er_negative_idx = er_status == 0   #ER- (black)


#PCA from 2D space to 1D
two_gene_matrix = np.column_stack([gata3_expression, xbp1_expression])

#step1: center the data around mean
scaler = StandardScaler()
two_gene_matrix_scaled = scaler.fit_transform(two_gene_matrix)

#step2: apply pca with 2 components
pca_2d = PCA(n_components=2)
pca_2d.fit(two_gene_matrix_scaled)

#step3: project every patient onto the 2D PCA space
projections_2d = pca_2d.transform(two_gene_matrix_scaled)

#PC1 projection that is the axis of maximum variance
pc1_projections = projections_2d[:, 0]

print(f"\nVariance explained : \n PC1: {pca_2d.explained_variance_ratio_[0]*100:.1f}%, "
      f"PC2: {pca_2d.explained_variance_ratio_[1]*100:.1f}%")


#Scatter plot
fig, axes = plt.subplots(1, 3, figsize=(18, 5))

ax_scatter = axes[0]

ax_scatter.scatter(gata3_expression[er_negative_idx], xbp1_expression[er_negative_idx], color="black", marker="s", s=30, label="ER−", zorder=2)
ax_scatter.scatter(gata3_expression[er_positive_idx], xbp1_expression[er_positive_idx], color="red",   marker="s", s=30, label="ER+",  zorder=2)

ax_scatter.set_xlabel("GATA3", fontstyle="italic", fontsize=12)
ax_scatter.set_ylabel("XBP1",  fontstyle="italic", fontsize=12)
ax_scatter.set_title("Figure 1a — GATA3 vs XBP1 Expression")
ax_scatter.legend(frameon=False)
ax_scatter.spines["top"].set_visible(False)
ax_scatter.spines["right"].set_visible(False)


#Scatter plot with PC axis
ax_b = axes[1]

ax_b.scatter(gata3_expression[er_negative_idx], xbp1_expression[er_negative_idx], c="black", marker="s", s=22)
ax_b.scatter(gata3_expression[er_positive_idx], xbp1_expression[er_positive_idx], c="red",   marker="s", s=22)

#converting PC direction from standardized space back to original gene units
centroid = np.array([gata3_expression.mean(), xbp1_expression.mean()])
std_vals  = np.array([gata3_expression.std(),  xbp1_expression.std()])

for pc_vec, label in zip(pca_2d.components_, ["PC1", "PC2"]):
    direction = pc_vec * std_vals                             
    direction = direction / np.linalg.norm(direction) * 3.0   
    tip, tail = centroid + direction, centroid - direction
    ax_b.annotate("", xy=tip, xytext=tail,arrowprops=dict(arrowstyle="->", color="black", lw=1.8))
    ax_b.text(*(centroid + direction * 1.25), label,fontsize=9, ha="center", va="center", fontweight="bold")

ax_b.set_xlabel("GATA3", fontstyle="italic", fontsize=12)
ax_b.set_ylabel("XBP1",  fontstyle="italic", fontsize=12)
ax_b.set_title("Figure 1b — PCA Biplot")
ax_b.spines["top"].set_visible(False)
ax_b.spines["right"].set_visible(False)


#Projection onto PC1 split by classes
ax_dot = axes[2]

rng = np.random.default_rng(seed=42)
jitter_strength = 0.08

#All patients
y_all = np.zeros(105) + rng.uniform(-jitter_strength, jitter_strength, 105)
ax_dot.scatter(pc1_projections[er_negative_idx], y_all[er_negative_idx], color="black", marker=".", s=30, zorder=2)
ax_dot.scatter(pc1_projections[er_positive_idx], y_all[er_positive_idx], color="red",   marker=".", s=30, zorder=2)

#ER- strip
y_er_neg = np.full(105, -1.0) + rng.uniform(-jitter_strength, jitter_strength, 105)
ax_dot.scatter(pc1_projections[er_negative_idx], y_er_neg[er_negative_idx], color="black", marker=".", s=30, zorder=2)

#ER+ strip
y_er_pos = np.full(105, -2.0) + rng.uniform(-jitter_strength, jitter_strength, 105)
ax_dot.scatter(pc1_projections[er_positive_idx], y_er_pos[er_positive_idx], color="red",   marker=".", s=30, zorder=2)


#horizontal reference lines for each strip
for y_level, label in zip([0, -1, -2], ["All", "ER−", "ER+"]):
    ax_dot.axhline(y=y_level, color="gray", linewidth=0.8, zorder=1)
    ax_dot.text(-5.5, y_level, label, va="center", ha="right", fontsize=10)

ax_dot.set_xlabel("Projection onto PC1", fontsize=12)
ax_dot.set_yticks([])
ax_dot.set_title("Figure 1c — PC1 Projections by ER Status")
ax_dot.spines["top"].set_visible(False)
ax_dot.spines["right"].set_visible(False)
ax_dot.spines["left"].set_visible(False)

plt.tight_layout()
plt.savefig("pca_figures_1a_1b_1c.png", dpi=150, bbox_inches="tight")
plt.show()
print("\nFigure saved to pca_figures_1a_1b_1c.png")


#PCA on the full expression matrix (all 16174 genes) instead of just considering two genes XBP1 and GATA3 for more accurate projection

#Scale all genes and run PCA
full_matrix_scaled = StandardScaler().fit_transform(gene_expression_matrix.values)

#keeping the first 2 PCs to capture maximum variance across data
pca_full = PCA(n_components=2)
full_projections = pca_full.fit_transform(full_matrix_scaled)

print(f"\nPCA on all 16174 genes features \n Variance explained: \n"
      f"PC1 = {pca_full.explained_variance_ratio_[0]*100:.2f}%, "
      f"PC2 = {pca_full.explained_variance_ratio_[1]*100:.2f}%")