# PCA on Breast Cancer Gene Expression Data (GEO: GSE5325)

I worked with gene expression data from 105 breast cancer patients (45 ER+, 60 ER−) from GEO dataset GSE5325.

---

## Part 1 : 2-gene PCA (GATA3 and XBP1)

I extracted expression levels of GATA3 and XBP1, ran PCA on this 2D space, and projected all 105 patients onto PC1. PC1 explained **77.9%** of the variance and PC2 explained the remaining **22.1%**. 

From the plot, it is easily visible that this single axis was enough to visibly separate ER+ from ER− patients.

![Figures 1a, 1b, 1c](pca_figures_1a_1b_1c.png)

---

## Part 2 — Full matrix PCA (16,174 genes)

I then ran PCA on all 16,174 genes. This took much more time to compute but gave much more accurate results. Here PC1 explained only **10.20%** and PC2 **7.38%** of the variance. The drop compared to Part 1 is expected. With thousands of genes the variance is spread across many biological signals, not just ER status.

![Terminal output](pca_results.png)