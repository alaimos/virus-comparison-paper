"""Shared helpers for the supplementary data pipeline.

All paths are resolved relative to the repository root, so the scripts can be
run from any working directory.
"""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
SIM_DIR = ROOT / "simulations"
DEG_DIR = ROOT / "data" / "degs"
OUT_DIR = ROOT / "supplementary"
FIG_DIR = ROOT / "figures" / "supplementary"

VIRUSES = ["SARS-CoV-2", "HPIV3", "HRV", "IAV", "RSV"]
SIM_FILES = {
    "SARS-CoV-2": "A549_COV2_MOI_2",
    "HPIV3": "A549_HPIV3",
    "HRV": "A549_HRV_24hpi",
    "IAV": "A549_IAV",
    "RSV": "A549_RSV",
}
VIRUS_NODES = ["CV19", "HPIV3", "RV", "IAV", "RSV"]
COLUMNS = ["pw", "pw_name", "id", "name", "ep", "dt", "as", "p", "q", "logp",
           "pw_as", "pw_p", "pw_q", "pw_logp", "targets", "avg_pert", "pw_avg_pert"]


def load_simulations():
    """Read the five PHENSIM outputs (one row per pathway/node pair)."""
    sims = {}
    for v, f in SIM_FILES.items():
        d = pd.read_csv(SIM_DIR / f"{f}.tsv.gz", sep="\t", dtype={2: str})
        d.columns = COLUMNS
        ne = set(pd.read_csv(SIM_DIR / f"{f}_non_exp.txt.gz", header=None, dtype=str)[0])
        d["ne"] = d["id"].isin(ne)
        sims[v] = d
    return sims


def non_expressed(v):
    return pd.read_csv(SIM_DIR / f"{SIM_FILES[v]}_non_exp.txt.gz", header=None, dtype=str)[0].tolist()


def node_type(i):
    if i.startswith("hsa-"):
        return "microRNA"
    if i.startswith("cpd:") or i.startswith("chebi:"):
        return "Metabolite"
    return "Gene product"


def pathway_source(p):
    return "KEGG" if p.startswith("path:") else "Reactome"
