# Single-nuclei RNA-seq pseudobulk analysis pipeline for RE vs controls

This repository contains a complete pseudobulk RNA-seq analysis workflow developed for the analysis of single-nuclei RNA sequencing datasets from Refractory Epilepsy (RE) and external control datasets.

The pipeline performs:

    - Quality control of raw single-cell datasets.
    - Cell-type annotation integration.
    - Pseudobulk generation.
    - Exploratory batch-effect assessment using ComBat-seq.
    - Cell type-specific differential expression analysis with DESeq2.
    - Functional enrichment analysis (GO, KEGG, Hallmark MSigDB and GSEA).
    - Cell–cell communication analysis with CellChat v2.0.

The workflow was designed to analyze neuronal and glial populations independently while preserving cell type-specific biological variation.


## Workflow

```text
                            Raw 10X matrices
                                   │
                                   ▼
        00_runBasicPreprocessingSeurat.R
             • mitochondrial filtering
             • cell QC
             • doublet removal
             • normalization (QC only)
             • variable feature detection
                                   │
                                   ▼
             Processed Seurat objects (.rds)
                                   │
               ┌───────────────────┴───────────────────┐
               ▼                                       ▼
01_runGlialAnnotation...                  02_runNeuronsAnnotation...
               │                                       │
               │                                       │
               ▼                                       ▼
       Glial pseudobulk                     Neuronal pseudobulk
      (raw integer counts)                 (raw integer counts)
               │                                       │
               └───────────────────┬───────────────────┘
                                   ▼
              03/04_run*_ComBatSeq.R
            Exploratory batch correction
                                   │
                      Raw counts or ComBat counts
                                   │
                                   ▼
                 05_runCellTypeDESeq2.R
             Cell type-specific differential expression
                                   │
               ┌───────────────────┴───────────────────┐
               ▼                                       ▼
    Functional enrichment             06_runCellChat.R / 07_CellChat_Filtering_bidirectional.R
(GO / KEGG / Hallmark / GSEA)                Cell–cell communication
```

## Repository structure

```text
.
├── Metadata/
├── Scripts/
│   ├── Analysis/
│   │   ├── 00_runBasicPreprocessingSeurat.R
│   │   ├── 01_runGlialAnnotationFromSeurat_with_pseudobulk.R
│   │   ├── 02_runNeuronsAnnotationFromSeurat_with_pseudobulk.R
│   │   ├── 03_runGlialComBatSeq.R
│   │   ├── 04_runNeuronalComBatSeq.R
│   │   ├── 05_runCellTypeDESeq2.R
│   │   ├── 06_runCellChat.R
│   │   └── 07_CellChat_Filtering_bidirectional.R
│   ├── Figures/
│   └── Output/
└── README.md
```

## Pipeline description

### 00_runBasicPreprocessingSeurat.R

#### Purpose 
    
    Performs quality control independently for each RE sample.

#### Operations

    calculates mitochondrial percentage
    filters low-quality cells
    removes predicted doublets using scDblFinder
    normalizes data (LogNormalize)
    identifies highly variable genes
    generates QC figures
    exports processed Seurat objects

Output/
    RE_preprocessing/
        Processed_objects/
            RE_processed_datasets.rds

This object is the input for all downstream analyses.

### 01_runGlialAnnotationFromSeurat_with_pseudobulk.R

#### Input 

    Processed RE objects
    HCA/SCNNC glial controls
    cell annotation table

#### Operations

    maps annotated cells
    reconstructs glial populations
    separates SCNNC into individual samples
    creates one combined Seurat object
    generates pseudobulk counts by sample x glial cell type (Astrocytes, Microglial, Oligodendrocyte Precursor Cells, Oligodendrocytes)

#### Output
    
    glia_combined_pseudobulk_counts.tsv

### 02_runNeuronsAnnotationFromSeurat_with_pseudobulk.R

#### Input

    Processed RE datasets
    TLE/control pseudobulk reference
    neuronal annotation table

#### Operations

    maps annotated cells
    reconstructs neuronal populations
    separates TLE into individual samples
    creates one combined Seurat object
    generates pseudobulk counts by sample x neuronal cell type (Excitatory, Inhibitory)

#### Output
    
    neurons_combined_pseudobulk_counts.tsv

### 03_runGlialComBatSeq.R / 04_runNeuronalComBatSeq.R

#### Purpose

    Evaluate whether systematic batch effects are present between RE and external datasets.

#### Input

    Combined pseudobulk matrices.

#### Outputs

    Raw matrix
    Corrected matrix
    Metadata
    PCA before correction: colored by biological group, colored by cell type
    PCA after correction: colored by biological group, colored by cell type
    Diagnostic tables

### 05_runCellTypeDESeq2.R

#### Input 
    
    Raw or ComBat-seq-corrected matrix count
    Metadata for experimental design

#### Operations
    
    Each cell type is analyzed independently.
    Log2 fold-change shrinkage using apeglm.
    Functional enrichment (For every differential expression comparison, genes are separated into upregulated and downregulated).
        Gene Ontology.
        KEGG.
        MSigDB Hallmark
        Gene Set Enrichment Analysis (GSEA)


#### Outputs 

    Normalized counts
    DESeq2 results
    Annotated tables
    MA plots
    Volcano plots
    Summary tables
    RDS objects

### 06_runCellChat.R 

#### Purpose

    Infer intercellular communication networks across all annotated cell populations using CellChat.
    Unlike the previous pseudobulk analyses, this step operates on the single-cell expression matrix after quality control and cell-type annotation.

    The script builds:

        one global CellChat object containing all RE samples;
        one CellChat object per biological replicate;
        one merged CellChat object for cross-sample comparisons.

    These objects constitute the input for downstream prioritization analyses.



#### Input
    
    Processed Seurat objects (Normalized counts matrix): RE_FullHPA.csv
    cell-type annotation file

#### Operations
    
    normalization
    CellChat database assignment
    overexpressed ligand identification
    overexpressed receptor identification
    ligand–receptor interaction detection
    PPI-network smoothing
    communication probability inference
    permutation testing
    Benjamini–Hochberg multiple-testing correction
    pathway inference
    network aggregation

    The analysis uses

        population-size correction
        PPI smoothing
        1,000 bootstrap permutations
        Benjamini–Hochberg FDR correction

    before generating communication networks


#### Output 

    CellChat_RE_global.rds
    CellChat_RE_by_replicate.rds
    CellChat_RE_merged_replicates.rds
    
### 07_CellChat_Filtering_bidirectional.R

#### Purpose

    Prioritize biologically meaningful communication events after CellChat inference.
    Rather than relying exclusively on CellChat output tables, this script summarizes communication at multiple biological levels and identifies robust neuron–glia interactions recurring across independent RE samples.

    Detected pathways are automatically classified into functional categories, including

        Synaptic adhesion
        Axon guidance
        Extracellular matrix remodeling
        Immune signaling
        Neurotransmission
        Growth-factor signaling

#### Analyses performed
    
    Cell-type communication strength:

        For every sender-receiver pair it summarizes outgoing signaling, incoming signaling, total communication probability, and interaction counts. Outputs include summary tables and communication heatmaps.

    Pathway-level communication:

        Ranks signaling pathways according to total communication probability, functional class, and interaction frequency. This generates pathway summary plots.

    Recurrent bidirectional neuron–glia interactions:

        The script separates glia→neuron interactions, separates neuron→glia interactions, measures recurrence across biological replicates, computes communication strength, computes robustness scores, and ranks ligand–receptor interactions according to reproducibility. Only statistically significant communications passing the selected threshold are retained.

    Pathway recurrence:

        This evaluates recurrence of signaling pathways across RE samples, recurrence of neuron–glia interactions, and communication matrices summarizing all biological replicates. Outputs include ranked pathway tables and recurrence heatmaps.



