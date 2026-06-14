# CJD Prion Disease — Bioinformatics Pipeline

**Comparative pathway analysis of PrPC → PrPSc conversion in Creutzfeldt-Jakob Disease**

> M.Tech Research Project | IIT Kharagpur | Arjun Babu S B  
> Department of Biotechnology & Biochemical Engineering

---

## Overview

Creutzfeldt-Jakob Disease (CJD) is a fatal prion disease caused by the misfolding of the normal cellular prion protein **PrPC** into its pathological isoform **PrPSc**. This repository presents a computational bioinformatics pipeline that:

1. Retrieves and analyses the human prion disease pathway from **KEGG** (hsa05020)
2. Maps the key genes differentially active in **PrPC (normal)** vs **PrPSc (disease)**
3. Constructs a **Protein-Protein Interaction (PPI) network** using curated STRING database interactions (confidence > 0.7)
4. Identifies **hub proteins** and **molecular targets** central to prion pathogenesis

The core biological question: *which signalling pathways are activated or silenced when PrPC converts to PrPSc — and which proteins are most central to disease progression?*

---

## Key Findings

| Finding | Detail |
|---|---|
| **Hub protein** | PRNP (degree 5) is the most connected node in the PPI network — expected, as it is the direct substrate of misfolding |
| **UPR activation** | GRP78, HSPA5, EIF2AK3, ATF6 are strongly upregulated in PrPSc — the Unfolded Protein Response is a major response to misfolded prion accumulation |
| **Apoptosis cascade** | BAX, CASP9, CASP3, DDIT3 are upregulated in disease; BCL2 (anti-apoptotic) is downregulated — indicating a shift toward neuronal death |
| **Autophagy suppression** | BECN1, MAP1LC3B, SQSTM1 are downregulated in PrPSc — impaired autophagy fails to clear misfolded protein aggregates |
| **Synaptic loss** | NCAM1 and APLP1 are downregulated in PrPSc — consistent with synaptic dysfunction and neurodegeneration |

---

## Figures

### 1. Pathway Activity — PrPC vs PrPSc
![Pathway comparison](Figures/01_pathway_comparison.png)

*Side-by-side comparison of gene expression levels in normal PrPC state (left) vs disease PrPSc state (right). Colour encodes functional category.*

---

### 2. STRING PPI Network
![PPI Network](Figures/02_ppi_network.png)

*Protein-protein interaction network for 20 key prion pathway genes. Node size represents connectivity (degree); edge thickness represents STRING interaction confidence score. Hub proteins (PRNP, HSPA5, DDIT3) are visible as larger nodes.*

---

### 3. Differential Expression Heatmap
![Heatmap](Figures/03_expression_heatmap.png)

*Relative expression levels across both prion states. Red = high expression, blue = low expression.*

---

### 4. Log2 Fold Change (PrPSc vs PrPC)
![Log2FC](Figures/04_log2fc_plot.png)

*Genes to the right (red) are upregulated in disease; genes to the left (blue) are downregulated. CSTB, GRP78, ATF6, TMEM106B show the strongest upregulation in PrPSc.*

---

## Methodology

```
KEGG REST API (hsa05020)
        │
        ▼
Gene list + functional annotation
        │
        ▼
Differential activity mapping (PrPC vs PrPSc)
        │
        ▼
STRING PPI network construction (confidence > 0.700)
        │
        ▼
Hub protein identification (degree centrality)
        │
        ▼
Visualisation: pathway bar charts, PPI network, heatmap, log2FC
```

**Databases used:**
- [KEGG](https://www.genome.jp/kegg/) — pathway hsa05020 (Prion disease, Homo sapiens)
- [STRING](https://string-db.org/) — protein interaction scores for Homo sapiens

---

## Repository Structure

```
cjd-prion-bioinformatics/
│
├── analysis.py                  # Main pipeline script (run this)
│
├── data/
│   ├── prion_pathway_genes.csv  # 20 key genes with roles and expression values
│   ├── ppi_edges.csv            # STRING interaction pairs and confidence scores
│   └── network_statistics.csv   # Hub proteins ranked by network degree
│
├── figures/
│   ├── 01_pathway_comparison.png
│   ├── 02_ppi_network.png
│   ├── 03_expression_heatmap.png
│   └── 04_log2fc_plot.png
│
└── README.md
```

---

## How to Run

### 1. Clone the repository
```bash
git clone https://github.com/arjunbabusb/cjd-prion-bioinformatics.git
cd cjd-prion-bioinformatics
```

### 2. Install dependencies
```bash
pip install -r requirements.txt
```

### 3. Run the pipeline
```bash
python analysis.py
```

All figures and data files will be generated automatically.

---

## Requirements

```
requests
pandas
numpy
matplotlib
networkx
seaborn
```

Install with:
```bash
pip install requests pandas numpy matplotlib networkx seaborn
```

---

## Biological Background

### PrPC → PrPSc Conversion
The prion protein PRNP encodes both isoforms. PrPC is a GPI-anchored glycoprotein with a predominantly α-helical structure, expressed in neurons. In CJD, it undergoes conformational change to PrPSc — a β-sheet-rich, protease-resistant, aggregation-prone isoform. This conversion is the central molecular event in all prion diseases.

### Downstream Consequences Mapped in This Pipeline
- **Unfolded Protein Response (UPR):** ER stress from misfolded PrPSc accumulation activates HSPA5/GRP78, EIF2AK3/PERK, and ATF6, leading to translational reprogramming.
- **Apoptosis:** Chronic UPR and mitochondrial stress activate the intrinsic apoptosis cascade — BAX → CASP9 → CASP3 — while anti-apoptotic BCL2 is suppressed.
- **Autophagy failure:** BECN1-mediated autophagy, which normally clears protein aggregates, is downregulated — allowing PrPSc to accumulate further.
- **Synaptic dysfunction:** Loss of NCAM1 and APLP1 expression reflects the synaptic and cognitive deterioration characteristic of CJD.

---

## Author

**Arjun Babu S B**  
M.Tech — Biotechnology & Biochemical Engineering  
Indian Institute of Technology Kharagpur  
GATE-BT 2025 Rank: 252 / 20,048

📧 arjunbabusb24@gmail.com  
🔗 [LinkedIn](https://linkedin.com/in/arjun-babu-s-b-b5628b206)

---

## Related Publication

> Arjun Babu S B et al. *Biohydrogen Production From Lignocellulosic Biomass Using Escherichia coli.*  
> Cureus Journal of Engineering, 2025.  
> DOI: [10.7759/s44388-025-04064-3](https://doi.org/10.7759/s44388-025-04064-3)
