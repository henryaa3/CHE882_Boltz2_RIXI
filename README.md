# CHE882_Boltz2_RIXI
Runs for Boltz2 on RIXI Protein
# Boltz-2 RIXI–Xylanase Complex Workflow on MSU HPCC

This repository documents the full workflow used to:

1. extract xylanase amino acid sequences from an Excel supplemental table
2. build Boltz-2 monomer inputs for xylanases
3. identify the top 5 RIXI mutants from a redesign campaign
4. extract the mutant amino acid sequences from RFdiffusion mmCIF outputs
5. build all xylanase–RIXI complex YAML inputs for Boltz-2
6. submit those complexes as a GPU batch job on MSU HPCC
7. extract interface confidence scores such as ipTM
8. rank the predicted complexes from best to worst
9. generate summary plots and heat maps

---

## Project goal

The goal of this project was to test whether a redesigned RIXI protein could form favorable complexes with a panel of xylanases.

The xylanase sequences came from a supplemental Excel file. The RIXI mutants came from a redesign workflow focused on residues 144–153, which were treated as the candidate binding region.

Boltz-2 was used to predict protein–protein complexes between:

- each xylanase sequence
- each of the top 5 RIXI redesign mutants

This produced a matrix of predicted complexes that could later be ranked using interface confidence metrics such as `protein_iptm` and `iptm`.

---

## Folder layout used on HPCC

Main working directory:

```bash
/mnt/scratch/henryaa3/boltz/mnt/scratch/henryaa3/boltz/xylanase_inputs/input_yaml
/mnt/scratch/henryaa3/boltz/xylanase_inputs/input_fasta
/mnt/scratch/henryaa3/boltz/rixi_top5/input_fasta
/mnt/scratch/henryaa3/boltz/complex_inputs/input_yaml
/mnt/scratch/henryaa3/boltz/complex_outputs/xylanase_rixi_array
/mnt/scratch/henryaa3/boltz/logs/mnt/home/henryaa3/rfdiffusion3_rixi/logs/rixi_104_designs/mnt/home/henryaa3/rfdiffusion3_rixi/logs/rixi_104_designsStep 1. Generate xylanase Boltz inputs from Excel

The xylanase sequences were stored in an Excel file named:

/mnt/scratch/henryaa3/boltz/Xylanase Data_Copy of pp.00021.2021-s02 (1).xlsx

The script make_boltz_inputs_from_excel.py:

reads the workbook
finds the correct header row automatically
extracts the Gene ID and Sequence columns
cleans the sequence strings
writes one YAML file per xylanase
writes one FASTA file per xylanase
writes a sequence_manifest.tsv

This produced 100 xylanase inputs.

Run with:

python scripts/make_boltz_inputs_from_excel.py
Step 2. Select the top 5 RIXI mutants

The top 5 mutants were chosen from earlier ranking results based on pTM.

The selected mutants were:

rixi_144_153_redesign_rixi_144_153_redesign_8_model_3
rixi_144_153_redesign_rixi_144_153_redesign_11_model_1
rixi_144_153_redesign_rixi_144_153_redesign_10_model_4
rixi_144_153_redesign_rixi_144_153_redesign_8_model_2
rixi_144_153_redesign_rixi_144_153_redesign_7_model_6

These redesign outputs existed as:

.cif.gz
.json

files in the RFdiffusion output directory.

Step 3. Extract FASTA sequences for the top 5 RIXI mutants

The RFdiffusion mmCIF files did not store sequence in an _entity_poly block, so the sequence had to be reconstructed from the ATOM records.

The script extract_top5_rixi_to_fasta.py:

opens each .cif.gz
reads ATOM lines
extracts residue names and label_seq_id
converts 3-letter residue names to 1-letter amino acids
rebuilds the sequence in residue order
writes one FASTA file per mutant

Run with:

python scripts/extract_top5_rixi_to_fasta.py

This created the FASTA files in:

/mnt/scratch/henryaa3/boltz/rixi_top5/input_fasta
Step 4. Generate all xylanase–RIXI complex YAML files

The script make_xylanase_rixi_complex_yaml.py combines:

xylanase FASTA inputs
top 5 RIXI FASTA inputs

and writes one Boltz-2 YAML file per pair.

Each YAML contains two protein chains:

chain A = xylanase
chain B = RIXI mutant

The script also writes a manifest file listing every complex input.

Run with:

python scripts/make_xylanase_rixi_complex_yaml.py

Since there were 100 xylanases and 5 RIXI mutants, this produced 500 complex YAML files.

Step 5. Run Boltz-2 on all complexes

The script run_boltz2_xylanase_rixi_complexes.slurm submits all complexes as a GPU array job on MSU HPCC.

Important SLURM settings used:

1 GPU per job
V100 requested
4 CPU cores per job
24 GB memory
500 array tasks

Submit with:

sbatch scripts/run_boltz2_xylanase_rixi_complexes.slurm

Each job ran:

boltz predict <complex_yaml> --use_msa_server --out_dir <output_dir>

Outputs were written under folders named like:

boltz_results_<xylanase>__<rixi_mutant>

and each result contained files such as:

predicted complex CIF
confidence JSON
PAE matrix
PDE matrix
pLDDT output
Step 6. Rank the complexes by interface confidence

The script rank_boltz_complexes.py walks through all result folders and reads each confidence JSON.

It extracts:

protein_iptm
iptm
confidence_score
ptm
complex_plddt
other confidence metrics

For protein–protein complexes, ranking was based on:

protein_iptm if present
otherwise iptm
tie-breaker: confidence_score
second tie-breaker: complex_plddt

Run with:

python scripts/rank_boltz_complexes.py

This writes:

/mnt/scratch/henryaa3/boltz/complex_outputs/xylanase_rixi_array/ranked_complexes_by_iptm.csv
Step 7. Generate plots and heat maps

The script make_boltz_plots.py reads the ranked CSV and generates three summary visualizations:

1. xylanase vs RIXI mutant heat map
rows = xylanases
columns = RIXI mutants
values = protein_iptm or iptm

This is the best overview of the full binding matrix.

2. Mean score by mutant bar plot

This shows which mutant performs best on average across all xylanases.

3. Ranked scatter plot

This shows the score distribution from best to worst predicted complex.

Run with:

python scripts/make_boltz_plots.py

Output plots are saved in:

/mnt/scratch/henryaa3/boltz/complex_outputs/xylanase_rixi_array/plots
Interpretation of the outputs

The most useful primary metric for ranking protein–protein complexes is protein_iptm, with iptm as a fallback.

Good follow-up analyses include:

identifying the best mutant overall across all xylanases
identifying the best mutant for each individual xylanase
comparing score distributions across mutants
inspecting top-ranked complexes visually to confirm the RIXI 144–153 region participates in the interface
comparing mutant performance to WT RIXI if WT complexes are generated later
Notes and limitations
Boltz-2 predicts complex structure and confidence, not direct experimental binding affinity
high protein_iptm suggests a more plausible interface, but it is not a direct binding free energy
interface inspection is still important, especially around residues 144–153 of RIXI
the xylanase names and RIXI mutant names are encoded directly into the complex filenames, which simplifies downstream parsing
Example workflow summary
python scripts/make_boltz_inputs_from_excel.py
python scripts/extract_top5_rixi_to_fasta.py
python scripts/make_xylanase_rixi_complex_yaml.py
sbatch scripts/run_boltz2_xylanase_rixi_complexes.slurm
python scripts/rank_boltz_complexes.py
python scripts/make_boltz_plots.py
Outputs produced

Main data products:

sequence_manifest.tsv
complex_manifest.tsv
ranked_complexes_by_iptm.csv

Main figures:

heatmap_xylanase_vs_rixi_score.png
barplot_mean_score_by_rixi_mutant.png
scatter_ranked_complex_scores.png
Environment

This workflow was run on MSU HPCC using a boltz2 conda environment with Boltz-2 installed and GPU jobs submitted through SLURM.
