# Panaroo Pangenome Analysis Pipeline

This repository contains a workflow for performing pangenome analysis using **Panaroo**.

The pipeline includes genome annotation, pangenome construction, and visualization of results.

---

# Study Organism

This analysis was performed on **six strains of Staphylococcus aureus**.

Staphylococcus aureus is a Gram-positive bacterium associated with hospital and community infections.

### Strains used

- Staphylococcus aureus ACCC12600
- Staphylococcus aureus DSM20231
- Staphylococcus aureus FDAARGOS773
- Staphylococcus aureus MRSA107
- Staphylococcus aureus NCTC8325
- Staphylococcus aureus TUM9643

---

# Pipeline Overview

The workflow consists of:

1. Genome annotation using **Prokka**
2. Pangenome construction using **Panaroo**
3. Generation of gene presence/absence matrices
4. Visualization of pangenome results

---

# Repository Structure

panaroo_pipeline/

scripts for running the pipeline

results/  
Panaroo output files

publication_ready_results/  
Processed outputs and visualization results

---

# Running the Pipeline

### Step 1 — Annotate genomes
Check the installation_script.sh and genome.annotation.sh 

### Step 2 — Run Panaroo
bash panaroo_run.sh


---

# Results

The repository contains the **Panaroo output files** and processed results.

These include:

- gene presence/absence matrices
- summary statistics
- pangenome reference sequences
- structural variant matrices

---

# Data Availability

Genome FASTA files and Prokka annotation outputs are not included due to file size.

However, the Panaroo analysis outputs are provided.