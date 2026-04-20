import re
from pathlib import Path
import pandas as pd

excel_path = Path("/mnt/scratch/henryaa3/boltz/Xylanase Data_Copy of pp.00021.2021-s02 (1).xlsx")

base_dir = Path("/mnt/scratch/henryaa3/boltz/xylanase_inputs")
yaml_dir = base_dir / "input_yaml"
fasta_dir = base_dir / "input_fasta"
manifest_path = base_dir / "sequence_manifest.tsv"

yaml_dir.mkdir(parents=True, exist_ok=True)
fasta_dir.mkdir(parents=True, exist_ok=True)

xls = pd.ExcelFile(excel_path)
print("Sheets found:", xls.sheet_names)

sheet_to_use = xls.sheet_names[0]
for s in xls.sheet_names:
    s_lower = s.lower()
    if "supp" in s_lower or "table" in s_lower or "s1" in s_lower:
        sheet_to_use = s
        break

print("Using sheet:", sheet_to_use)

df = pd.read_excel(excel_path, sheet_name=sheet_to_use, header=None)

header_row = None
for i in range(min(20, len(df))):
    row_vals = [str(x).strip() for x in df.iloc[i].tolist()]
    if "Gene ID" in row_vals and "Sequence" in row_vals:
        header_row = i
        break

if header_row is None:
    raise ValueError("Could not find a header row containing both 'Gene ID' and 'Sequence'.")

print("Header row index:", header_row)

headers = df.iloc[header_row].tolist()
data = df.iloc[header_row + 1 :].copy()
data.columns = headers

if "Gene ID" not in data.columns or "Sequence" not in data.columns:
    raise ValueError("Required columns 'Gene ID' and 'Sequence' were not found after setting headers.")

data = data[data["Gene ID"].notna() & data["Sequence"].notna()].copy()

def clean_name(name):
    name = str(name).strip()
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", name)
    return name

def clean_seq(seq):
    seq = str(seq).strip().upper()
    seq = re.sub(r"\s+", "", seq)
    seq = re.sub(r"[^A-Z]", "", seq)
    return seq

written = []

for _, row in data.iterrows():
    gene_id = clean_name(row["Gene ID"])
    seq = clean_seq(row["Sequence"])

    if not gene_id or not seq:
        continue

    yaml_name = f"{gene_id}.yaml"
    fasta_name = f"{gene_id}.fasta"

    yaml_path = yaml_dir / yaml_name
    fasta_path = fasta_dir / fasta_name

    yaml_text = f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {seq}
"""

    fasta_text = f">{gene_id}\n{seq}\n"

    yaml_path.write_text(yaml_text)
    fasta_path.write_text(fasta_text)

    written.append({
        "gene_id": gene_id,
        "yaml_file": f"input_yaml/{yaml_name}",
        "fasta_file": f"input_fasta/{fasta_name}",
        "length": len(seq)
    })

manifest = pd.DataFrame(written)
manifest.to_csv(manifest_path, sep="\t", index=False)

print(f"Wrote {len(written)} proteins")
print("YAML folder:", yaml_dir)
print("FASTA folder:", fasta_dir)
print("Manifest:", manifest_path)import gzip
from pathlib import Path

source_dir = Path("/mnt/home/henryaa3/rfdiffusion3_rixi/logs/rixi_104_designs")
out_dir = Path("/mnt/scratch/henryaa3/boltz/rixi_top5/input_fasta")
out_dir.mkdir(parents=True, exist_ok=True)

top5 = [
    "rixi_144_153_redesign_rixi_144_153_redesign_8_model_3",
    "rixi_144_153_redesign_rixi_144_153_redesign_11_model_1",
    "rixi_144_153_redesign_rixi_144_153_redesign_10_model_4",
    "rixi_144_153_redesign_rixi_144_153_redesign_8_model_2",
    "rixi_144_153_redesign_rixi_144_153_redesign_7_model_6",
]

aa3_to_aa1 = {
    "ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C",
    "GLN": "Q", "GLU": "E", "GLY": "G", "HIS": "H", "ILE": "I",
    "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F", "PRO": "P",
    "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
    "SEC": "U", "PYL": "O",
}

def extract_seq_from_atom_lines(cif_gz_path: Path) -> str:
    residues = {}
    with gzip.open(cif_gz_path, "rt") as f:
        for line in f:
            if not line.startswith("ATOM"):
                continue

            parts = line.split()
            if len(parts) < 19:
                continue

            atom_name = parts[2]
            label_comp_id = parts[4].upper()
            label_asym_id = parts[5]
            label_seq_id = parts[7]

            if label_asym_id != "A":
                continue

            if label_seq_id not in residues:
                aa1 = aa3_to_aa1.get(label_comp_id)
                if aa1:
                    residues[label_seq_id] = aa1

            if atom_name == "CA":
                aa1 = aa3_to_aa1.get(label_comp_id)
                if aa1:
                    residues[label_seq_id] = aa1

    if not residues:
        raise ValueError(f"No residues extracted from {cif_gz_path}")

    seq = "".join(residues[k] for k in sorted(residues, key=lambda x: int(x)))
    return seq

for name in top5:
    cif_path = source_dir / f"{name}.cif.gz"
    if not cif_path.exists():
        raise FileNotFoundError(f"Missing file: {cif_path}")

    seq = extract_seq_from_atom_lines(cif_path)

    fasta_path = out_dir / f"{name}.fasta"
    with open(fasta_path, "w") as f:
        f.write(f">{name}\n{seq}\n")

    print(f"Wrote {fasta_path} length={len(seq)}")from pathlib import Path
import pandas as pd

base = Path("/mnt/scratch/henryaa3/boltz")

xyl_dir = base / "xylanase_inputs" / "input_fasta"
rixi_dir = base / "rixi_top5" / "input_fasta"
out_dir = base / "complex_inputs" / "input_yaml"
manifest_path = base / "complex_inputs" / "complex_manifest.tsv"

out_dir.mkdir(parents=True, exist_ok=True)

def read_fasta(fp: Path):
    header = None
    seq_lines = []
    with open(fp, "r") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                header = line[1:].strip()
            else:
                seq_lines.append(line)
    seq = "".join(seq_lines).replace(" ", "").upper()
    return (header if header else fp.stem), seq

xyl_files = sorted(xyl_dir.glob("*.fasta"))
rixi_files = sorted(rixi_dir.glob("*.fasta"))

if not xyl_files:
    raise ValueError(f"No xylanase FASTA files found in {xyl_dir}")
if not rixi_files:
    raise ValueError(f"No RIXI FASTA files found in {rixi_dir}")

rows = []

for xyl_fp in xyl_files:
    _, xyl_seq = read_fasta(xyl_fp)

    for rixi_fp in rixi_files:
        _, rixi_seq = read_fasta(rixi_fp)

        complex_name = f"{xyl_fp.stem}__{rixi_fp.stem}"
        yaml_path = out_dir / f"{complex_name}.yaml"

        yaml_text = f"""version: 1
sequences:
  - protein:
      id: A
      sequence: {xyl_seq}
  - protein:
      id: B
      sequence: {rixi_seq}
"""

        yaml_path.write_text(yaml_text)

        rows.append({
            "complex_name": complex_name,
            "xylanase_file": str(xyl_fp.relative_to(base)),
            "rixi_file": str(rixi_fp.relative_to(base)),
            "yaml_file": str(yaml_path.relative_to(base)),
            "xylanase_chain": "A",
            "rixi_chain": "B",
            "rixi_binding_region": "144-153"
        })

pd.DataFrame(rows).to_csv(manifest_path, sep="\t", index=False)

print(f"Wrote {len(rows)} complex YAML files")
print(f"Manifest: {manifest_path}")
print(f"Output dir: {out_dir}")#!/bin/bash
#SBATCH --job-name=boltz_xyl_rixi
#SBATCH --output=/mnt/scratch/henryaa3/boltz/logs/boltz_xyl_rixi_%A_%a.out
#SBATCH --error=/mnt/scratch/henryaa3/boltz/logs/boltz_xyl_rixi_%A_%a.err
#SBATCH --time=12:00:00
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=24G
#SBATCH --gpus=v100:1
#SBATCH --array=1-500

module purge
module load Miniforge3
module unload Python

source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate boltz2

BASE=/mnt/scratch/henryaa3/boltz
MANIFEST=$BASE/complex_inputs/complex_manifest.tsv
OUTDIR=$BASE/complex_outputs/xylanase_rixi_array

mkdir -p "$OUTDIR"
mkdir -p "$BASE/logs"

INPUT_FILE=$(awk -F'\t' -v i="$SLURM_ARRAY_TASK_ID" 'NR==i+1 {print $4}' "$MANIFEST")

echo "Task ID: $SLURM_ARRAY_TASK_ID"
echo "Input YAML: $INPUT_FILE"
echo "Host: $(hostname)"

boltz predict "$BASE/$INPUT_FILE" \
  --use_msa_server \
  --out_dir "$OUTDIR"import json
from pathlib import Path
import pandas as pd

base = Path("/mnt/scratch/henryaa3/boltz/complex_outputs/xylanase_rixi_array")
out_csv = base / "ranked_complexes_by_iptm.csv"

rows = []

for result_dir in sorted(base.glob("boltz_results_*")):
    predictions_dir = result_dir / "predictions"
    if not predictions_dir.exists():
        continue

    for complex_dir in predictions_dir.iterdir():
        if not complex_dir.is_dir():
            continue

        complex_name = complex_dir.name
        json_candidates = list(complex_dir.glob("confidence_*.json"))

        if not json_candidates:
            continue

        json_file = json_candidates[0]

        try:
            with open(json_file, "r") as f:
                data = json.load(f)
        except Exception as e:
            print(f"Skipping {json_file}: {e}")
            continue

        xylanase_name = ""
        rixi_name = ""

        if "__" in complex_name:
            xylanase_name, rixi_name = complex_name.split("__", 1)

        rows.append({
            "complex_name": complex_name,
            "xylanase_name": xylanase_name,
            "rixi_name": rixi_name,
            "result_folder": result_dir.name,
            "json_path": str(json_file),
            "iptm": data.get("iptm"),
            "protein_iptm": data.get("protein_iptm"),
            "confidence_score": data.get("confidence_score"),
            "ptm": data.get("ptm"),
            "complex_plddt": data.get("complex_plddt"),
            "complex_iplddt": data.get("complex_iplddt"),
            "complex_pde": data.get("complex_pde"),
            "complex_ipde": data.get("complex_ipde"),
        })

df = pd.DataFrame(rows)

if df.empty:
    raise SystemExit("No confidence JSON files were found.")

df["rank_score"] = df["protein_iptm"].fillna(df["iptm"])

df = df.sort_values(
    by=["rank_score", "confidence_score", "complex_plddt"],
    ascending=[False, False, False]
).reset_index(drop=True)

df["rank"] = range(1, len(df) + 1)

df.to_csv(out_csv, index=False)

print(f"Wrote ranked CSV to: {out_csv}")
print()
print("Top 20 complexes:")
print(
    df[
        [
            "rank",
            "complex_name",
            "xylanase_name",
            "rixi_name",
            "protein_iptm",
            "iptm",
            "confidence_score",
            "complex_plddt",
        ]
    ].head(20).to_string(index=False)
)from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

base = Path("/mnt/scratch/henryaa3/boltz/complex_outputs/xylanase_rixi_array")
csv_path = base / "ranked_complexes_by_iptm.csv"
plot_dir = base / "plots"
plot_dir.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(csv_path)

if df.empty:
    raise SystemExit(f"No data found in {csv_path}")

df["score"] = df["protein_iptm"].fillna(df["iptm"])
df = df[df["score"].notna()].copy()

if df.empty:
    raise SystemExit("No valid ipTM scores found.")

heatmap_df = df.pivot_table(
    index="xylanase_name",
    columns="rixi_name",
    values="score",
    aggfunc="mean"
)

heatmap_df = heatmap_df.sort_index()
heatmap_df = heatmap_df.reindex(sorted(heatmap_df.columns), axis=1)

fig, ax = plt.subplots(figsize=(10, max(6, 0.45 * len(heatmap_df))))
im = ax.imshow(heatmap_df.values, aspect="auto")

ax.set_xticks(np.arange(len(heatmap_df.columns)))
ax.set_xticklabels(heatmap_df.columns, rotation=45, ha="right")
ax.set_yticks(np.arange(len(heatmap_df.index)))
ax.set_yticklabels(heatmap_df.index)

ax.set_title("xylanase vs RIXI mutant protein_iptm / iptm heat map")
ax.set_xlabel("RIXI mutant")
ax.set_ylabel("Xylanase")

cbar = plt.colorbar(im, ax=ax)
cbar.set_label("Score")

plt.tight_layout()
heatmap_path = plot_dir / "heatmap_xylanase_vs_rixi_score.png"
plt.savefig(heatmap_path, dpi=300, bbox_inches="tight")
plt.close()

mutant_summary = (
    df.groupby("rixi_name", as_index=False)
      .agg(
          mean_score=("score", "mean"),
          std_score=("score", "std"),
          n=("score", "count")
      )
      .sort_values("mean_score", ascending=False)
)

fig, ax = plt.subplots(figsize=(10, 6))
x = np.arange(len(mutant_summary))
ax.bar(x, mutant_summary["mean_score"])
ax.set_xticks(x)
ax.set_xticklabels(mutant_summary["rixi_name"], rotation=45, ha="right")
ax.set_ylabel("Mean score")
ax.set_xlabel("RIXI mutant")
ax.set_title("Mean protein_iptm / iptm by RIXI mutant")

plt.tight_layout()
barplot_path = plot_dir / "barplot_mean_score_by_rixi_mutant.png"
plt.savefig(barplot_path, dpi=300, bbox_inches="tight")
plt.close()

mutant_summary_path = plot_dir / "mean_score_by_rixi_mutant.csv"
mutant_summary.to_csv(mutant_summary_path, index=False)

ranked_df = df.sort_values(
    by=["score", "confidence_score", "complex_plddt"],
    ascending=[False, False, False]
).reset_index(drop=True)

ranked_df["plot_rank"] = np.arange(1, len(ranked_df) + 1)

fig, ax = plt.subplots(figsize=(10, 6))
ax.scatter(ranked_df["plot_rank"], ranked_df["score"], s=18)
ax.set_xlabel("Rank")
ax.set_ylabel("protein_iptm / iptm")
ax.set_title("Ranked complex scores")

plt.tight_layout()
scatter_path = plot_dir / "scatter_ranked_complex_scores.png"
plt.savefig(scatter_path, dpi=300, bbox_inches="tight")
plt.close()

ranked_plot_csv = plot_dir / "ranked_scores_used_for_scatter.csv"
ranked_df.to_csv(ranked_plot_csv, index=False)

print(f"Saved heat map to: {heatmap_path}")
print(f"Saved mutant bar plot to: {barplot_path}")
print(f"Saved ranked scatter plot to: {scatter_path}")
print(f"Saved mutant summary CSV to: {mutant_summary_path}")
print(f"Saved ranked scatter CSV to: {ranked_plot_csv}")
