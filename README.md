# Berau Archipelago *Mastigias* sp. Mitogenomics & Low-Coverage WGS

Reproducible analysis scripts, BEAST2 XML configuration, conda environment manifests, and final derived summary files supporting:

> Budi T, Bulan DE, Yadi, Nurfadilah, Klangnurak W. *Exploration of genome skimming for mitogenome-based population level study and divergence time estimation in marine lake jellyfish (Mastigias sp.).*

## Data Availability
- **NCBI GenBank (15 single-assembler linear mitogenomes):** `QB518936–QB518950` (DKK4–DKK18, *n* = 8; DKB1–DKB15 excl. DKB7, *n* = 7).
- **Primary cohort:** All population-level, phylogenomic, and molecular-dating analyses use the strict single-assembler GetOrganelle cohort (*n* = 15; 30-taxon Discomedusae datasets). Specimen `DKB7` (NOVOPlasty rescue) was retained solely for assembly QC, annotation, and read-mapping audit.

## Repository Structure & Output Mapping

| Folder | Contents | Published Outputs |
| :--- | :--- | :--- |
| `01_read_qc/` | `fastp` array scripts, parsers, Table S1 verification | Table S1 |
| `02_de_novo_assembly/` | GetOrganelle, NOVOPlasty, MitoFinder assembly QC & depth scripts | Table S2, Table S3 |
| `03_annotation_genbank/` | MITOS2 annotation, curation, and GenBank `.tbl`/`.fsa` scripts | Table 1, Fig. 2 |
| `04_popgen_kb7_audit/` | `DKB7` read-mapping audit, *n* = 15 diversity, exact permutation FST, MK test, codon usage, nuclear ANGSD/PCAngsd | Table 2, Fig. 3 stats, Table S4 |
| `05_phylogenomics/` | 30-taxon *n* = 15 IQ-TREE v3.1.4 ML workflow | Fig. S6 |
| `06_molecular_dating/` | `Mastigias_30taxa_Strategy3_BEAST2.xml` & two-run SLURM scripts | Fig. 4, Table 3, Table S6 |
| `07_figures_tables/` | Final plotting scripts (`plot_figure1_clean.py`, `plot_pop_codon_selection.R`, `plot_figure4b_mcc_30taxa.py`, `plot_figure_s1–s4_*.py`, `plot_fig_s5_haplotype_network.R`, `plot_figure4a_phylogram.py`) | Figs. 1, 3, 4, S1–S6 |
| `manifests/` | Sample lists & conda environment exports (`mitogenome_env.yml`, `popgen_env.yml`) | Reproducibility |
| `results_summary/` | Final small outputs (`Mastigias_30taxa_combined_ess.txt`, `Mastigias_30taxa_combined_MCC.tree`, `Discomedusae_30taxa_n15_ml.treefile`, fastp table, mitogenome `.fsa`/`.tbl`) | Table S1, Table S6, Figs. 4 & S6 |

## Notes
- In `06_molecular_dating/Mastigias_30taxa_Strategy3_BEAST2.xml`, `monophyletic="true"` priors are enforced on `Discomedusae_Crown`, `Rhizostomeae_Mono`, and `Semaeostomeae_Mono` to anchor the 403.6 Mya (σ = 15.0 Myr) crown Discomedusae normal calibration; all internal *Mastigias* and Berau nodes are unconstrained.
- Run 1 and Run 2 logs/trees were combined with `logcombiner -b 25` (15,213 combined post-burnin states/trees), summarized with `loganalyser -burnin 0` (all 19 parameters ESS > 200; lowest `ucldStdev` = 266.3), and annotated with `treeannotator -burnin 0 -height median`.
- Script filename mapping: `plot_figure4b_mcc_30taxa.py` generates **Figure 4**, and `plot_figure4a_phylogram.py` generates **Figure S6**.
- Reference accession `OZ025288` (deposited in GenBank as *Mastigias papua*) is displayed as *M. albipunctata* (`OZ025288*`) following Tan et al. (2024; doi:10.1080/23802359.2024.2429644).

## License
MIT License (or update if preferred).
