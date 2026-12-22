# Cell-cell communication in human kidney from scRNA-seq

An R script that finds likely ligand-receptor signalling between kidney cell types with [CellChat](https://github.com/sqjin/CellChat). This was a course project from spring 2023.

![Project overview](https://user-images.githubusercontent.com/117299113/235289265-29dc277d-6278-407f-9a2d-2fd5abb5c180.png)

## What it does

1. Loads a kidney dataset from CELLxGENE with its published cell type labels.
2. Uses Seurat for quality plots, normalisation, clustering, marker genes and UMAP.
3. Runs CellChat between the labelled cell types and saves a plot for every pathway it finds.
4. Makes closer plots of the EGF and KIT pathways.

## Run it

You need R 4.2.3. `signal.R` installs the packages it uses.

```bash
git clone https://github.com/supriyabidanta/Cell_Signaling.git
cd Cell_Signaling
./fetch_data.sh "<h5ad link>" "<rds link>"
```

CELLxGENE download links expire, so copy fresh ones from the [dataset page](https://cellxgene.cziscience.com). Then open `signal.R` and run it from the repository folder. Plots are saved in `Signaling/Images/`.

## Limitations

- CellChat scores come from gene expression. They suggest which cells might signal to each other and do not show that they do.
- The script was written step by step and is meant to be run in sections. It uses the Seurat v4 object layout (`@assays$RNA@counts`), so it needs changes for Seurat v5.
- The steps up to the CellChat plots were checked on made-up data, not on the kidney dataset. Clustering and the SingleCellSignalR section were not checked, and SingleCellSignalR gave no results in the original project.
- Small cell groups are not filtered out (`filterCommunication`), so signals from rare cell types need care.
- The last section only extracts the HuBMAP marker genes. They are not used further.

## Author

Supriya Bidanta, Indiana University Bloomington
