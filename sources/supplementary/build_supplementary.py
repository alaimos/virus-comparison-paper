"""Builds Supplementary Data S1-S4, Tables S1-S3 (CSV) and Figure S1.

Usage (from any directory):
    python sources/supplementary/build_supplementary.py

Inputs:  simulations/*.tsv.gz, simulations/*_non_exp.txt.gz, data/degs/*,
         data/immune_pathways.tsv, excels/virus_activity.xlsx, excels/ISG15.xlsx
Outputs: supplementary/Supplementary_Data_S1..S4*.xlsx,
         supplementary/Table_S1..S3.csv, figures/supplementary/FigureS1.{pdf,png}
"""
import itertools
import numpy as np
import pandas as pd
from openpyxl import Workbook
from common import (ROOT, DEG_DIR, OUT_DIR, FIG_DIR, VIRUSES as V, VIRUS_NODES,
                    load_simulations, non_expressed, node_type, pathway_source)
from xl import readme, sheet

OUT_DIR.mkdir(parents=True, exist_ok=True)
FIG_DIR.mkdir(parents=True, exist_ok=True)
D = load_simulations()

# ---------------------------------------------------------------- node / pathway tables
base = None
for v in V:
    d = D[v].drop_duplicates("id")[["id", "name", "ep", "dt", "ne", "as", "p", "q", "avg_pert"]].copy()
    d["status"] = np.where(d["dt"] == "Yes", "Input DEG", np.where(d["ne"], "Predicted (not expressed)", "Predicted"))
    d.loc[d["id"].isin(VIRUS_NODES), "status"] = "Virus node"
    d = d.rename(columns={"as": f"{v} | Activity score", "p": f"{v} | p-value", "q": f"{v} | q-value",
                          "avg_pert": f"{v} | Average perturbation", "status": f"{v} | Status"})
    d = d[["id", "name", "ep", f"{v} | Status", f"{v} | Activity score", f"{v} | Average perturbation",
           f"{v} | p-value", f"{v} | q-value"]]
    base = d if base is None else base.merge(d, on=["id", "name", "ep"], how="outer")
base.insert(2, "Node type", base["id"].map(node_type))
base = base.rename(columns={"id": "Node ID", "name": "Node name", "ep": "Pathway endpoint"})
base = base.sort_values(["Node type", "Node name"]).reset_index(drop=True)

pw = None
for v in V:
    d = D[v].drop_duplicates("pw")[["pw", "pw_name", "pw_as", "pw_avg_pert", "pw_p", "pw_q"]].copy()
    d.columns = ["pw", "pw_name", f"{v} | Activity score", f"{v} | Average perturbation", f"{v} | p-value", f"{v} | q-value"]
    pw = d if pw is None else pw.merge(d, on=["pw", "pw_name"], how="outer")
pw.insert(2, "Source", pw["pw"].map(pathway_source))
pw = pw.rename(columns={"pw": "Pathway ID", "pw_name": "Pathway name"}).sort_values(["Source", "Pathway name"]).reset_index(drop=True)
pname = dict(zip(pw["Pathway ID"], pw["Pathway name"]))

# ---------------------------------------------------------------- input DEGs
def input_nodes(v):
    d = D[v]
    return d[d.dt == "Yes"].drop_duplicates("id")[["id", "name", "as"]].rename(
        columns={"id": "Node ID", "name": "Node name", "as": "PHENSIM activity score"})

def first_match(name, symbols):
    toks = [t.strip() for t in name.split(",")]
    return next((t for t in toks if t in symbols), toks[0])

degs = {}
s = pd.read_csv(DEG_DIR / "DEGs_A549_SARS-CoV-2_MOI_2.csv", sep=";")
s.index.name = "sym"
s = s.reset_index()
# gene symbols renamed in HGNC after the original analysis
alias = {"RIGI": "DDX58", "FCSK": "FUK", "GFUS": "TSTA3", "CCN2": "CTGF"}
for a in ["LARS1", "AARS1", "IARS1", "YARS1", "SARS1", "HARS1", "EPRS1", "GARS1", "CARS1", "MARS1", "VARS1"]:
    alias[a] = a[:-1]
inv = {b: a for a, b in alias.items()}
s["sym"] = s["sym"].map(lambda x: inv.get(x, x))
o = input_nodes("SARS-CoV-2")
o["key"] = o["Node name"].map(lambda n: first_match(n, set(s["sym"])))
degs["SARS-CoV-2"] = o.merge(s, left_on="key", right_on="sym", how="left").drop(columns=["key"])
for v in ["HPIV3", "IAV", "RSV"]:
    x = pd.read_excel(DEG_DIR / f"DEGs_A549_{v}.xlsx")
    x["Entrez"] = x["Entrez"].astype(str)
    degs[v] = input_nodes(v).merge(x.drop(columns=["Gene.Name"]), left_on="Node ID", right_on="Entrez", how="left")
h = pd.read_excel(DEG_DIR / "DEGs_A549_HRV_24hpi_Etemadi.xlsx")
h.columns = ["probe", "tid", "v", "n", "FC", "p", "sym", "desc", "comment"]
o = input_nodes("HRV")
o["key"] = o["Node name"].map(lambda n: first_match(n, set(h["sym"].dropna())))
m = o.merge(h[["sym", "probe", "FC", "p", "v", "n"]], left_on="key", right_on="sym", how="left").drop(columns=["key"])
m["absFC"] = m["FC"].abs()
m = m.sort_values("absFC", ascending=False)
probes = m.groupby("Node ID")["probe"].agg(lambda x: "; ".join(x))
m = m.drop_duplicates("Node ID").drop(columns=["absFC", "probe"])
m["Probes"] = m["Node ID"].map(probes)
degs["HRV"] = m

# ---------------------------------------------------------------- Supplementary Data S1
names = dict(zip(base["Node ID"], base["Node name"]))
src = {"SARS-CoV-2": "Blanco-Melo et al., GSE147507 Series 5 (A549, MOI 2, 24 hpi); voom/limma",
       "HPIV3": "Blanco-Melo et al., GSE147507 Series 8 (A549, MOI 3, 24 hpi); voom/limma",
       "IAV": "Blanco-Melo et al., GSE147507 Series 4 (A549, MOI 5, 9 hpi); voom/limma",
       "RSV": "Blanco-Melo et al., GSE147507 Series 3 (A549, MOI 15, 24 hpi); voom/limma",
       "HRV": "Etemadi et al., GSE87463 (A549, MOI 10, 24 hpi); DEG list as published (Affymetrix PrimeView)"}
wb = Workbook()
readme(wb, "Supplementary Data S1 – Input differentially expressed genes (DEGs) and non-expressed genes", [
    "Input of the PHENSIM simulations. For each virus, the DEGs between infected and mock-infected A549 cells that are present in the meta-pathway. Each DEG is connected to the node representing the virus by an activating (log fold change > 0) or inhibiting (log fold change < 0) edge; only the sign enters the simulation (see Methods).", "",
    ("Thresholds", "RNA-seq datasets (SARS-CoV-2, IAV, RSV, HPIV3): Benjamini–Hochberg adjusted p-value < 0.05 and |log2 fold change| > 0.6. HRV: DEGs as published by Etemadi et al. for 24 hpi (linear fold change ≥ 1.5, ANOVA p-value < 0.05, uncorrected)."),
    ("Sheet \"Summary\"", "Number of input DEGs per virus, as reported in Table 2."),
    ("Sheets per virus", "One row per input node. Node ID: Entrez Gene ID. Encoded direction: +1 (activating edge) or −1 (inhibiting edge) from the virus node. PHENSIM activity score: activity of the input node in the simulation of that virus (its sign defines the up/down counts of Table 2). For HRV, when a gene is measured by several probes, the probe with the largest absolute fold change is reported and all probes are listed."),
    ("Sheet \"Non-expressed\"", "Genes classified as not expressed in each dataset (RNA-seq: average read count < 10; microarray: average expression below the 10th percentile). They are supplied to the simulator as inactive nodes. Only identifiers present in the meta-pathway carry a node name."),
    "", "Note: in the SARS-CoV-2 dataset one gene (IKBKG) is down-regulated but receives a positive activity score through network feedback."])
summ = [(v, src[v], len(degs[v]), int((degs[v]["PHENSIM activity score"] > 0).sum()), int((degs[v]["PHENSIM activity score"] < 0).sum())) for v in V]
sheet(wb, "Summary", pd.DataFrame(summ, columns=["Virus", "Source dataset and analysis", "Input DEGs", "Activity score > 0", "Activity score < 0"]),
      widths={"Source dataset and analysis": 80})
for v in V:
    m = degs[v]
    if v == "HRV":
        df = pd.DataFrame({"Node ID": m["Node ID"], "Gene symbol": m["sym"], "Fold change (linear, infected vs mock)": m["FC"],
                           "ANOVA p-value": m["p"], "Mean log2 signal, infected": m["v"], "Mean log2 signal, mock": m["n"],
                           "Probe(s)": m["Probes"], "Encoded direction": np.sign(m["FC"]).astype(int),
                           "PHENSIM activity score": m["PHENSIM activity score"]})
        f = {"ANOVA p-value": "0.00E+00", "PHENSIM activity score": "0.000"}
    else:
        df = pd.DataFrame({"Node ID": m["Node ID"], "Gene symbol": m["Node name"].str.split(",").str[0],
                           "log2 fold change": m["logFC"], "Average log2 expression": m["AveExpr"], "t": m["t"],
                           "p-value": m["P.Value"], "Adjusted p-value (BH)": m["adj.P.Val"],
                           "Encoded direction": np.sign(m["logFC"]).astype(int),
                           "PHENSIM activity score": m["PHENSIM activity score"]})
        f = {"log2 fold change": "0.000", "Average log2 expression": "0.000", "t": "0.00", "p-value": "0.00E+00",
             "Adjusted p-value (BH)": "0.00E+00", "PHENSIM activity score": "0.000"}
    sheet(wb, v, df.sort_values("Gene symbol"), fmt=f)
rows = [(v, i, names.get(i, "")) for v in V for i in non_expressed(v)]
sheet(wb, "Non-expressed", pd.DataFrame(rows, columns=["Virus", "Node ID", "Node name"]))
wb.save(OUT_DIR / "Supplementary_Data_S1_Input_DEGs.xlsx")

# ---------------------------------------------------------------- Supplementary Data S2
wb = Workbook()
readme(wb, "Supplementary Data S2 – PHENSIM activity of all nodes and pathways", [
    "Complete output of the five PHENSIM simulations (one per virus; single-cell, single-virus simulation of A549 cells). All 14,444 nodes of the meta-pathway and all 2,042 pathways are reported, without p-value filtering.", "",
    ("Sheet \"Nodes\"", "One row per node. Node type: gene product (Entrez Gene ID), microRNA (miRBase name) or metabolite (KEGG compound / ChEBI ID). Pathway endpoint: whether the node is an endpoint of at least one pathway. The five virus nodes (CV19, HPIV3, RV, IAV, RSV) exist only in the simulation of the corresponding virus."),
    ("Status (per virus)", "Input DEG: node supplied as input for that virus (Supplementary Data S1) and excluded from the predicted-node analyses. Predicted: non-input node whose state is inferred by network propagation. Predicted (not expressed): non-input node not expressed in that dataset, kept inactive by the simulator (activity score 0). Virus node: the node representing the virus, the only seed of the simulation."),
    ("Activity score", "Log-likelihood of the predicted effect: positive = activation, negative = inhibition, 0 = no predicted change (range ±4.82 with T = 1000 simulation steps). It measures likelihood, not magnitude."),
    ("Average perturbation", "Mean propagated perturbation over the simulation steps (expected magnitude of the effect)."),
    ("p-value / q-value", "Empirical p-value from 1,000 random input sets of equal size; q-value correction for multiple testing."),
    ("Sheet \"Pathways\"", "Pathway-level activity score, average perturbation, p-value and q-value, computed by PHENSIM for each pathway (KEGG or Reactome)."),
    ("Sheet \"Table 2 counts\"", "Counts of up-regulated, down-regulated and unchanged pathways and nodes recomputed from these data, by status (cf. Table 2)."),
    "", "Missing values: one node in the IAV simulation (SERPINE1) and one pathway in the HRV simulation have no activity score."])
f = {c: "0.000" for c in base.columns if "|" in c and "Status" not in c}
sheet(wb, "Nodes", base, fmt=f)
sheet(wb, "Pathways", pw, fmt={c: "0.000" for c in pw.columns if "|" in c})
rows = []
for v in V:
    a = pw[f"{v} | Activity score"]
    rows.append(("Pathways", v, int((a > 0).sum()), int((a < 0).sum()), int((~((a > 0) | (a < 0))).sum()), len(a)))
for grp, sel in [("Input DEGs", ["Input DEG"]), ("Predicted nodes (incl. not expressed)", ["Predicted", "Predicted (not expressed)"]),
                 ("  of which not expressed", ["Predicted (not expressed)"]), ("Virus node", ["Virus node"])]:
    for v in V:
        m = base[base[f"{v} | Status"].isin(sel)]
        a = m[f"{v} | Activity score"]
        rows.append((grp, v, int((a > 0).sum()), int((a < 0).sum()), int((~((a > 0) | (a < 0))).sum()), len(m)))
sheet(wb, "Table 2 counts", pd.DataFrame(rows, columns=["Set", "Virus", "Up (activity > 0)", "Down (activity < 0)", "Not changed", "Total"]))
wb.save(OUT_DIR / "Supplementary_Data_S2_Node_and_Pathway_Activity.xlsx")

# ---------------------------------------------------------------- Supplementary Data S3
host = base[~base["Node ID"].isin(VIRUS_NODES)].reset_index(drop=True)

def regions(mem):
    out = {}
    for k in range(1, 6):
        for comb in itertools.combinations(V, k):
            sel = np.ones(len(mem), bool)
            for v in V:
                sel &= mem[v].values if v in comb else ~mem[v].values
            out[" ∩ ".join(comb)] = int(sel.sum())
    return out

out, reg, figreg = {}, {}, {}
for direc, sgn in [("up", 1), ("down", -1)]:
    mem = pd.DataFrame(pw[[f"{v} | Activity score" for v in V]].values * sgn > 0, columns=V)
    keep = mem.any(axis=1).values
    df = pw.loc[keep, ["Pathway ID", "Pathway name", "Source"]].copy()
    for v in V:
        df[v] = np.where(mem.loc[keep, v], "Yes", "No")
    df["N. viruses"] = mem.loc[keep].sum(axis=1).values
    out[f"Pathways {direc}"] = df
    reg[f"Pathways {direc}"] = (regions(mem.loc[keep]), None)
    memN = pd.DataFrame(host[[f"{v} | Activity score" for v in V]].values * sgn > 0, columns=V)
    keep = memN.any(axis=1).values
    df = host.loc[keep, ["Node ID", "Node name", "Node type"]].copy()
    for v in V:
        st = host.loc[keep, f"{v} | Status"].map({"Input DEG": "Yes (input DEG)", "Virus node": "Yes (virus node)"}).fillna("Yes (predicted)")
        df[v] = np.where(memN.loc[keep, v], st, "No")
    df["N. viruses"] = memN.loc[keep].sum(axis=1).values
    df["N. viruses as predicted node"] = (df[V] == "Yes (predicted)").sum(axis=1)
    out[f"Nodes {direc}"] = df
    memP = pd.DataFrame({v: (df[v] == "Yes (predicted)").values for v in V})
    reg[f"Nodes {direc}"] = (regions(memN.loc[keep]), regions(memP[memP.any(axis=1)]))
    F = pd.DataFrame(base[[f"{v} | Activity score" for v in V]].values * sgn > 0, columns=V)
    figreg[f"Nodes {direc}"] = regions(F[F.any(axis=1)])
wb = Workbook()
readme(wb, "Supplementary Data S3 – Overlap of up- and down-regulated pathways and nodes among the five infections (Figure 2)", [
    "Membership tables underlying the Venn diagrams of Figure 2. A pathway or node is up-regulated (down-regulated) in an infection when its PHENSIM activity score is positive (negative); no p-value filter is applied.", "",
    ("Sheets \"Pathways up/down\"", "Pathways with a positive / negative activity score in at least one infection. Yes/No per virus; N. viruses = number of infections in which the pathway is altered in that direction."),
    ("Sheets \"Nodes up/down\"", "Nodes with a positive / negative activity score in at least one infection. For each virus the entry distinguishes \"Yes (predicted)\" — non-input node whose state is inferred by the network — from \"Yes (input DEG)\" — node supplied as input for that virus (Supplementary Data S1). The node Venn diagrams of Figure 2 count both; \"N. viruses as predicted node\" counts only the first. The five nodes representing the viruses are not host nodes and are excluded."),
    ("Sheet \"Venn regions\"", "Size of every region of the four Venn diagrams (exclusive intersections). For the node diagrams three counts are given: as drawn in Figure 2, where each virus-specific up-regulated region also contains the node representing that virus; host nodes only (input DEGs and predicted nodes, virus nodes removed); predicted host nodes only (input DEGs of each infection also removed)."),
    "", "These sheets replace the former tables in tables/ (pathway_comparison_* and genes_comparison_*)."])
for k, df in out.items():
    sheet(wb, k, df)
rr = []
for k in reg:
    a, b = reg[k]
    for comb in a:
        rr.append((k, comb, len(comb.split(" ∩ ")), figreg[k][comb] if k in figreg else a[comb], a[comb], b[comb] if b else None))
sheet(wb, "Venn regions", pd.DataFrame(rr, columns=["Diagram", "Region (exclusive)", "N. viruses", "Count as drawn in Figure 2",
                                                    "Count, host nodes", "Count, predicted host nodes only"]),
      widths={"Region (exclusive)": 50})
wb.save(OUT_DIR / "Supplementary_Data_S3_Venn_Figure2.xlsx")

# ---------------------------------------------------------------- Supplementary Data S4
imm = pd.read_csv(ROOT / "data" / "immune_pathways.tsv", sep="\t")
IMM = set(imm["pathway_id"])
NUM = ["as", "p", "q", "pw_as", "pw_p", "pw_q", "avg_pert", "pw_avg_pert"]

def signature(v):
    d = D[v]
    d = d[d[NUM].notna().all(axis=1)]                 # as na.omit() in signature_correlation.R
    d = d[(d.dt == "No") & (d.ep == "Yes") & (d.pw.str.startswith("path:hsa") | d.pw.isin(IMM))]
    return d.set_index(d.pw + "|" + d.id)

def compare(a, b):
    x, y = signature(a), signature(b)
    c = x.index.intersection(y.index)
    xv = x.loc[c, "as"] - x.loc[c, "as"].mean()
    yv = y.loc[c, "as"] - y.loc[c, "as"].mean()
    sp = np.sqrt((xv ** 2).sum()) * np.sqrt((yv ** 2).sum())
    k = pd.DataFrame({"pw": x.loc[c, "pw"].values, "id": x.loc[c, "id"].values, "x": x.loc[c, "as"].values,
                      "y": y.loc[c, "as"].values, "xy": (xv * yv).values / sp})
    part = k.groupby("pw").agg(partial=("xy", "sum"), n=("id", "size"))
    part["within_r"] = k.groupby("pw")[["x", "y"]].apply(lambda g: g.x.corr(g.y) if len(g) > 1 else np.nan)
    return (xv * yv).sum() / sp, len(c), k["id"].nunique(), part

CAT = {"adaptive_immunity": "Adaptive immunity", "ifn_signaling": "Interferon and cytokine signaling",
       "initial_immunity": "Innate immunity (sensing and early signaling)", "transcr_factors": "Immune transcription factors"}
icat = dict(zip(imm["pathway_id"], imm["category"].map(CAT)))
summ, parts = [], {}
for v in V[1:]:
    r, n, ne, part = compare("SARS-CoV-2", v)
    parts[v] = part
    summ.append(("SARS-CoV-2", v, r, n, ne, int((part.partial < 0).sum()), int((part.partial > 0).sum())))
pairs = [(a, b) + compare(a, b)[:3] for a, b in itertools.combinations(V, 2)]
wb = Workbook()
readme(wb, "Supplementary Data S4 – Correlation between viral signatures and its decomposition by pathway", [
    "Similarity between the PHENSIM signature of SARS-CoV-2 infection and that of each of the other four infections (Figure 1e–f), with the pathway-wise decomposition used to select the pathways of interest.", "",
    ("Signature", "Activity scores of pathway endpoints, one entry per (pathway, endpoint) pair, restricted to KEGG pathways and to the 110 immune-related Reactome/KEGG pathways listed in sheet \"Immune pathways\". Input DEGs of each infection and nodes without an activity score are removed (predicted nodes only)."),
    ("Comparison", "Pearson correlation over the (pathway, endpoint) pairs present in the predicted sets of both infections. Because the predicted set differs between viruses, each coefficient is computed on a different intersection and coefficients are not directly comparable in magnitude; the number of pairs and of distinct endpoints is reported."),
    ("Partial correlation", "Contribution of the endpoints of one pathway to the total coefficient: sum over the pairs of that pathway of the centered products divided by the product of the norms of the two centered signatures. Contributions of all pathways sum to the total coefficient. Negative values identify pathways driving opposite (anti-correlated) predicted effects; positive values concordant effects."),
    ("Within-pathway r", "Pearson correlation computed on the endpoints of that pathway only (blank when fewer than two endpoints or no variance)."),
    ("Sheet \"SARS-CoV-2 vs others\"", "Total coefficients (as in the main analysis)."),
    ("Sheet \"All pairs\"", "Same measure for all ten pairs of viruses, for reference."),
    ("Sheets \"Partial – <virus>\"", "Pathway-wise decomposition for SARS-CoV-2 versus that virus, sorted by partial correlation. Immune category is given for the pathways of sheet \"Immune pathways\" (Figure S1)."),
    ("Sheet \"Immune pathways\"", "The 110 immune-related pathways analyzed, grouped in four categories selected according to Savan and Gale, Samuel and Martin-Sancho et al.")])
sheet(wb, "SARS-CoV-2 vs others", pd.DataFrame(summ, columns=["Virus 1", "Virus 2", "Pearson r", "N. (pathway, endpoint) pairs",
                                                              "N. distinct endpoints", "Pathways with negative contribution",
                                                              "Pathways with positive contribution"]), fmt={"Pearson r": "0.000"})
sheet(wb, "All pairs", pd.DataFrame(pairs, columns=["Virus 1", "Virus 2", "Pearson r", "N. (pathway, endpoint) pairs", "N. distinct endpoints"]),
      fmt={"Pearson r": "0.000"})
for v in V[1:]:
    p = parts[v].reset_index().rename(columns={"pw": "Pathway ID"})
    df = pd.DataFrame({"Pathway ID": p["Pathway ID"], "Pathway name": p["Pathway ID"].map(pname), "Source": p["Pathway ID"].map(pathway_source),
                       "Immune category": p["Pathway ID"].map(icat).fillna(""), "Partial correlation": p["partial"],
                       "N. endpoints": p["n"], "Within-pathway r": p["within_r"]}).sort_values("Partial correlation")
    sheet(wb, f"Partial – {v}", df, fmt={"Partial correlation": "0.000000", "Within-pathway r": "0.000"})
sheet(wb, "Immune pathways", pd.DataFrame({"Category": imm["category"].map(CAT), "Pathway ID": imm["pathway_id"],
                                           "Pathway name": imm["pathway_id"].map(pname), "Source": imm["pathway_id"].map(pathway_source)}))
wb.save(OUT_DIR / "Supplementary_Data_S4_Signature_Correlation.xlsx")

# ---------------------------------------------------------------- Tables S1-S3 (CSV versions of the SI tables)
pd.DataFrame([("Phosphorylation", "Protein", "KEGG, Reactome"), ("Ubiquitination", "Protein", "KEGG, Reactome"),
              ("Glycosylation", "Protein", "KEGG, Reactome"), ("Methylation", "Protein", "KEGG, Reactome"),
              ("Activation/Inhibition", "Protein", "KEGG, Reactome"), ("Binding", "Protein", "KEGG, Reactome"),
              ("ISGylation", "Protein", "Reactome"),
              ("Expression/Repression", "DNA/RNA", "KEGG, Reactome; TransmiR 2.0 (transcription factor–microRNA)"),
              ("microRNA regulation", "RNA", "miRTarBase 8.0, miRecords (validated inhibitory microRNA–target interactions)")],
             columns=["Regulatory mechanism", "Level", "Source of the annotation"]).to_csv(OUT_DIR / "Table_S1.csv", index=False)

bn = base.copy()
bn["sym"] = bn["Node name"].str.split(",").str[0].str.strip()
idx = bn.drop_duplicates("sym").set_index("sym")

def gene_row(group, sym, label, note=""):
    r = idx.loc[sym]
    row = {"Group": group, "Gene": label, "Entrez ID": r["Node ID"], "Note": note}
    for v in V:
        row[f"{v} | Status"] = r[f"{v} | Status"]
        row[f"{v} | Activity score"] = r[f"{v} | Activity score"]
        row[f"{v} | q-value"] = r[f"{v} | q-value"]
    return row

va = ROOT / "excels" / "virus_activity.xlsx"
inn = pd.read_excel(va, "Innate_IFN")
nup = pd.read_excel(va, "Nucleoporins")
muc = pd.read_excel(va, "Mucins")
kpn = pd.read_excel(ROOT / "excels" / "ISG15.xlsx")
alias3 = {"RIG-I": "RIGI", "MDA5=IFIH1": "IFIH1", "Tyk2": "TYK2", "Jak-1": "JAK1", "PKR=EIF2AK2": "EIF2AK2"}
t2 = []
for g in ["IFN signaling/production", "Infection/cell entry", "ISG mediation"]:
    for gname in inn[inn.pathway == g].gene:
        lab = gname.split(" ")[0]
        sym = alias3.get(lab, lab)
        t2.append(gene_row("Figure 3 – " + g, sym, lab if lab == sym else f"{sym} ({lab.split('=')[0]})"))
pos = nup.groupby("gene").position.agg(lambda x: ", ".join(x))
nn = nup.drop_duplicates("gene")
for comp in ["Cytoplasmic filament", "Cytoplasmic and nuclear ring", "Lumen", "Scaffold", "Nuclear basket"]:
    for gname in nn[nn.position == comp].gene:
        t2.append(gene_row("Figure 4 – Nucleoporins", gname, gname, pos[gname]))
for gname in kpn[kpn["Node Class"] == "KPNs"]["Node Name"]:
    t2.append(gene_row("Figure 4 – Karyopherins (importins)", gname, gname))
pd.DataFrame(t2).to_csv(OUT_DIR / "Table_S2.csv", index=False)
t3 = [gene_row("Mucins", r.gene, r.gene, r["class"] if isinstance(r["class"], str) else "") for _, r in muc.drop_duplicates("gene").iterrows()]
pd.DataFrame(t3).to_csv(OUT_DIR / "Table_S3.csv", index=False)

# ---------------------------------------------------------------- Figure S1
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
CATS = ["initial_immunity", "ifn_signaling", "transcr_factors", "adaptive_immunity"]
CN = {"adaptive_immunity": "Adaptive immunity", "ifn_signaling": "Interferon and cytokine signaling",
      "initial_immunity": "Innate immunity", "transcr_factors": "Immune transcription factors"}
oth = V[1:]
M = pd.DataFrame({v: parts[v].partial for v in oth}).reindex(imm["pathway_id"])
M["cat"] = pd.Categorical(imm.set_index("pathway_id")["category"].reindex(M.index), CATS, ordered=True)
M["mean"] = M[oth].mean(axis=1)
M = M.sort_values(["cat", "mean"], ascending=[True, True])
short = lambda n, k=62: n if len(n) <= k else n[:k - 1] + "…"
labels = [short(pname[p]) for p in M.index]
n = len(M)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 6.5})
fig, axes = plt.subplots(1, 4, figsize=(11.5, 15.5), sharey=True, gridspec_kw={"wspace": 0.08})
y = np.arange(n)
lim = np.nanmax(np.abs(M[oth].values)) * 1.08
rsum = {s[1]: s for s in summ}
cats = M["cat"].astype(str).values
for ax, v in zip(axes, oth):
    x = M[v].values
    ax.barh(y, x, height=0.72, color=["#E08A1E" if xx > 0 else "#3B6FB6" for xx in np.nan_to_num(x)], edgecolor="none")
    ax.axvline(0, color="#333", lw=0.6)
    ax.set_xlim(-lim, lim)
    s = rsum[v]
    ax.set_title(f"SARS-CoV-2 vs {v}\nr = {s[2]:.3f} (n = {s[3]:,} pairs)\nimmune pathways: {np.nansum(x):+.3f}", fontsize=7.5)
    ax.tick_params(axis="x", labelsize=6)
    ax.grid(axis="x", color="#ddd", lw=0.4)
    ax.set_axisbelow(True)
    for sp in ["top", "right"]:
        ax.spines[sp].set_visible(False)
    ax.ticklabel_format(axis="x", style="sci", scilimits=(-2, 2))
    ax.xaxis.get_offset_text().set_fontsize(6)
    ax.set_xlabel("Partial correlation", fontsize=7)
    for i in range(1, n):
        if cats[i] != cats[i - 1]:
            ax.axhline(i - 0.5, color="#888", lw=0.5, ls="--")
axes[0].set_yticks(y)
axes[0].set_yticklabels(labels, fontsize=5.6)
axes[0].set_ylim(n - 0.5, -0.5)
for c in CATS:
    ii = np.where(cats == c)[0]
    axes[-1].text(1.03, (ii[0] + ii[-1]) / 2, CN[c], transform=axes[-1].get_yaxis_transform(), rotation=270,
                  va="center", ha="left", fontsize=7.5, fontweight="bold")
fig.savefig(FIG_DIR / "FigureS1.pdf", bbox_inches="tight")
fig.savefig(FIG_DIR / "FigureS1.png", dpi=300, bbox_inches="tight")

print(pd.DataFrame(summ).to_string(index=False, header=False))
