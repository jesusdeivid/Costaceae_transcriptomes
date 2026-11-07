#!/usr/bin/env python3
"""
Extracts a CDS FASTA file for each single-copy orthogroup shared by all six species,
using CDS sequences only. MACSE performs codon-aware alignments directly,
so a separate protein alignment step is not required.

Uses pyfaidx to index CDS FASTA files without loading each entire
transcriptome into memory. This is more memory-efficient than loading
all sequences into RAM (as with Biostrings/R) and helps prevent
memory exhaustion when processing large transcriptomes.

Requirements: pip install pandas pyfaidx
"""

import glob
import os
import re
import sys

import pandas as pd
from pyfaidx import Fasta

# ------------------------------------------------------------
# 0. CONFIGURATION
# ------------------------------------------------------------

ORTHOGROUPS_FILE = (
    "/mnt/d/Documentos/Doutorado/dataset/resultados/transcriptomas/"
    "orthofinder_transcriptomes_whithout_spicatus/Orthogroups/Orthogroups.tsv"
)
SCO_FILE = (
    "/mnt/d/Documentos/Doutorado/dataset/resultados/transcriptomas/"
    "orthofinder_transcriptomes_whithout_spicatus/Orthogroups/"
    "Orthogroups_SingleCopyOrthologues.txt"
)
ASSEMBLY_DIR = "/mnt/d/Documentos/Doutorado/dataset/resultados/transcriptomas/assembly"

SPECIES = ["subsessilis", "congestiflorus", "strobilaceus",
           "speciosus", "pulverulentus", "productus"]

OUT_DIR_CDS = "/mnt/d/Documentos/Doutorado/dataset/resultados/transcriptomas/filogenia/ortholog_seqs/cds"
os.makedirs(OUT_DIR_CDS, exist_ok=True)

# ------------------------------------------------------------
# 1. Automatically locate the CDS FASTA file for each species
#    (directories such as "congestiflorus_S1_L007_trinity", containing
#    "congestiflorus_S1_L007_trinity.genes.fasta.transdecoder.cds")
# ------------------------------------------------------------

def locate_cds(species: str) -> str:
    pattern = os.path.join(ASSEMBLY_DIR, f"{species}_*_trinity")
    directories = glob.glob(pattern)
    if len(directories) == 0:
        sys.exit(f"No directory found for '{species}' matching pattern {pattern}")
    if len(directories) > 1:
        sys.exit(f"Multiple directories found for '{species}': {directories} "
                  f"-- please resolve manually")
    directory = directories[0]
    base_name = os.path.basename(directory)

    cds_pattern = os.path.join(directory, f"renamed_{base_name}*.transdecoder.cds")
    candidates = glob.glob(cds_pattern)
    if len(candidates) == 0:
        sys.exit(f"Renamed CDS file not found for '{species}' "
                  f"matching pattern {cds_pattern}")
    if len(candidates) > 1:
        sys.exit(f"Multiple renamed CDS files found for '{species}': "
                  f"{candidates} -- please resolve manually")
    return candidates[0]


cds_files = {sp: locate_cds(sp) for sp in SPECIES}
print("CDS files located:")
for sp, path in cds_files.items():
    print(f"  {sp}: {path}")

# pyfaidx creates a .fai index and retrieves sequences by ID on demand,
# without loading the entire transcriptome into RAM. By default, it uses
# only the first token of each FASTA header as the sequence ID,
# which is exactly what we need. Additional descriptions (GENE...,
# ORF type..., score..., len..., coordinates) are ignored automatically.
cds_index = {sp: Fasta(path) for sp, path in cds_files.items()}

# ------------------------------------------------------------
# 2. Read Orthogroups.tsv and reshape into long format
#    (equivalent to pivot_longer + separate_rows in R)
# ------------------------------------------------------------

orthogroups = pd.read_csv(ORTHOGROUPS_FILE, sep="\t", dtype=str)

# Remove the suffix "_trinity..." from column names (species)
orthogroups.columns = [orthogroups.columns[0]] + [
    re.sub(r"_trinity.*$", "", col) for col in orthogroups.columns[1:]
]

og_long = orthogroups.melt(id_vars="Orthogroup", var_name="species", value_name="genes")
og_long = og_long.dropna(subset=["genes"])
og_long = og_long[og_long["genes"].str.strip() != ""]

# "separate_rows": each cell contains multiple comma-separated genes
og_long["genes"] = og_long["genes"].str.split(r",\s*")
og_long = og_long.explode("genes")
og_long["peptide_id"] = og_long["genes"].str.strip()
og_long = og_long.drop(columns="genes")

print("\nSpecies detected in Orthogroups.tsv:", sorted(og_long["species"].unique()))

# ------------------------------------------------------------
# 3. Filter single-copy orthogroups shared by all six species
# ------------------------------------------------------------

counts = og_long.groupby(["Orthogroup", "species"]).size().reset_index(name="n")
single_copy_pairs = counts[counts["n"] == 1][["Orthogroup", "species"]]

sc = og_long.merge(single_copy_pairs, on=["Orthogroup", "species"])

species_per_og = sc.groupby("Orthogroup")["species"].nunique()
complete_ogs = species_per_og[species_per_og == len(SPECIES)].index
sc_orthogroups = sc[sc["Orthogroup"].isin(complete_ogs)]

print(f"\nSingle-copy orthogroups shared by all {len(SPECIES)} species: "
      f"{sc_orthogroups['Orthogroup'].nunique()}")

if os.path.isfile(SCO_FILE):
    with open(SCO_FILE) as fh:
        sco_ids = {line.strip() for line in fh if line.strip()}
    before = sc_orthogroups["Orthogroup"].nunique()
    sc_orthogroups = sc_orthogroups[sc_orthogroups["Orthogroup"].isin(sco_ids)]
    print(f"After restricting to the official OrthoFinder list: "
          f"{sc_orthogroups['Orthogroup'].nunique()} out of {before}")
else:
    print("Warning: SCO_FILE not found -- proceeding with the manual filter only.")

# ------------------------------------------------------------
# 4. Write one CDS FASTA file per orthogroup
#    (FASTA header = species name, used as the tip label in the tree)
# ------------------------------------------------------------

missing_ids = []
n_written = 0

for og, rows in sc_orthogroups.groupby("Orthogroup"):
    records = []
    ok = True
    for _, record in rows.iterrows():
        sp, pid = record["species"], record["peptide_id"]
        try:
            seq = str(cds_index[sp][pid])
        except KeyError:
            ok = False
            missing_ids.append((og, sp, pid))
            continue
        records.append((sp, seq))

    if ok and len(records) == len(SPECIES):
        out_path = os.path.join(OUT_DIR_CDS, f"{og}.cds.fasta")
        with open(out_path, "w") as fh:
            for sp, seq in records:
                fh.write(f">{sp}\n{seq}\n")
        n_written += 1

if missing_ids:
    with open("log_ids_nao_encontrados.txt", "w") as fh:
        fh.write("Orthogroup\tspecies\tpeptide_id\n")
        for og, sp, pid in missing_ids:
            fh.write(f"{og}\t{sp}\t{pid}\n")
    print(f"\nWarning: {len(missing_ids)} IDs not found in the FASTA files -- "
          f"details in log_ids_nao_encontrados.txt")

print(f"\nOrthogroups with complete CDS FASTA files written: {n_written}")
print(f"Output: {OUT_DIR_CDS}")
print("\nNext step: run 02_align_and_tree.sh (using MACSE).")