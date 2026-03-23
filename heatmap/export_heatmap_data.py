#!/usr/bin/env python3
"""
Export heatmap data to JSON for the interactive web viewer.
Split into: heatmap_data.json (compact matrix + metadata) and pair_stats.json (detail data for reports).
"""

import numpy as np
import json
import csv
import os
from Bio import Phylo

# 1. Build accession → species mapping
acc_to_species = {}
with open("sample.txt", "r") as f:
    reader = csv.reader(f, delimiter="\t")
    next(reader)
    for row in reader:
        species = row[0].strip().replace(" ", "_")
        acc_to_species[row[1].strip()] = species
        acc_to_species[row[2].strip()] = species

sample_to_tree_renames = {"Lepidogalaxias_salamandroides": "Melanonus_zugmayeri"}
for acc, sp in list(acc_to_species.items()):
    if sp in sample_to_tree_renames:
        acc_to_species[acc] = sample_to_tree_renames[sp]

# 2. Read tree and get leaf order
tree = Phylo.read("tree.nwk", "newick")
leaf_order = [c.name for c in tree.get_terminals()]
n = len(leaf_order)
species_to_idx = {sp: i for i, sp in enumerate(leaf_order)}
for sp in leaf_order:
    stripped = sp.rstrip("_")
    if stripped != sp and stripped not in species_to_idx:
        species_to_idx[stripped] = species_to_idx[sp]

# 3. Parse stats.txt → coverage matrix + detail stats
cov_matrix = np.full((n, n), np.nan)
pair_stats = {}

with open("stats.txt", "r") as f:
    for line in f:
        parts = line.strip().split("\t")
        if len(parts) < 8 or parts[0] == "file":
            continue
        fname = parts[0]
        weighted_jaccard = float(parts[7])
        basename = fname.split("/")[-1]
        p = basename.split("_vs_")
        query_acc = p[0]
        target_part = p[1].replace(".paf.gz", "")
        target_acc = target_part[:target_part.rfind(".")]
        qsp = acc_to_species.get(query_acc)
        tsp = acc_to_species.get(target_acc)
        if qsp is None or tsp is None:
            continue
        qi, ti = species_to_idx.get(qsp), species_to_idx.get(tsp)
        if qi is None or ti is None:
            continue
        cov_matrix[qi, ti] = weighted_jaccard
        pair_stats[f"{qi},{ti}"] = [
            int(parts[1]), int(parts[2]), float(parts[3]),
            int(parts[4]), int(parts[5]), float(parts[6]),
            float(parts[7])
        ]

for i in range(n):
    cov_matrix[i, i] = 1.0

with np.errstate(divide='ignore', invalid='ignore'):
    log_cov = np.log10(cov_matrix)
valid_vals = log_cov[np.isfinite(log_cov)]
vmin, vmax = float(np.percentile(valid_vals, 1)), float(np.percentile(valid_vals, 99))

# 4. Clade definitions
clade_defs = [
    ("Mammalia",       "Globicephala_melas",          "Tachyglossus_aculeatus"),
    ("Aves",           "Melospiza_georgiana",          "Struthio_camelus_australis"),
    ("Crocodilia",     "Alligator_mississippiensis",   "Gavialis_gangeticus"),
    ("Testudines",     "Lepidochelys_olivacea",        "Podocnemis_expansa"),
    ("Lepidosauria",   "Podarcis_erhardii",            "Dibamus_smithi"),
    ("Amphibia",       "Anomaloglossus_baeobatrachus", "Rhinatrema_bivittatum"),
    ("Actinopterygii", "Acanthopagrus_schlegelii",     "Erpetoichthys_calabaricus"),
    ("Chondrichthyes", "Carcharodon_carcharias",       "Hydrolagus_colliei"),
    ("Cyclostomata",   "Petromyzon_marinus",           "Myxine_glutinosa"),
    ("Tunicata",       "Trididemnum_clinides",         "Thalia_democratica"),
    ("Cephalochordata","Branchiostoma_lanceolatum",    "Branchiostoma_belcheri"),
    ("Ambulacraria",   "Asterias_rubens",              "Balanoglossus_misakiensis"),
]
singleton_clades = {
    "Latimeria_chalumnae": "Sarcopterygii",
    "Protopterus_annectens": "Sarcopterygii",
}

leaf_name_set = {c.name: c for c in tree.get_terminals()}
species_clade = {}
for sp, clade_name in singleton_clades.items():
    species_clade[sp] = clade_name
for clade_name, sp1, sp2 in clade_defs:
    t1 = leaf_name_set.get(sp1)
    t2 = leaf_name_set.get(sp2)
    if t1 is None or t2 is None:
        continue
    mrca = tree.common_ancestor(t1, t2)
    for leaf in mrca.get_terminals():
        if leaf.name not in species_clade:
            species_clade[leaf.name] = clade_name
for sp in leaf_order:
    if sp not in species_clade:
        species_clade[sp] = "Other"

clade_colors = {
    "Mammalia":        "#E64B35",
    "Aves":            "#4DBBD5",
    "Crocodilia":      "#3C5488",
    "Testudines":      "#00A087",
    "Lepidosauria":    "#F39B7F",
    "Amphibia":        "#8491B4",
    "Sarcopterygii":   "#91D1C2",
    "Actinopterygii":  "#B09C85",
    "Chondrichthyes":  "#7E6148",
    "Cyclostomata":    "#DC0000",
    "Tunicata":        "#FCCDE5",
    "Cephalochordata": "#BC80BD",
    "Ambulacraria":    "#CCEBC5",
    "Other":           "#CCCCCC",
}

clade_ranges = {}
for i, sp in enumerate(leaf_order):
    c = species_clade[sp]
    if c not in clade_ranges:
        clade_ranges[c] = [i, i]
    else:
        clade_ranges[c][1] = i

# 5. Cladogram lines
def compute_node_depth(clade, depth=0):
    result = {id(clade): depth}
    for child in clade.clades:
        result.update(compute_node_depth(child, depth + 1))
    return result

node_depths = compute_node_depth(tree.root)
max_depth = max(node_depths.values())

def build_tree_lines(clade, leaf_y, depth=0):
    lines = []
    x_this = depth / max_depth
    if clade.is_terminal():
        y = leaf_y[clade.name]
        c = species_clade.get(clade.name, "Other")
        color = clade_colors.get(c, "#888888")
        lines.append([round(x_this, 5), round(y, 2), 1.0, round(y, 2), color])
        return lines, y
    child_ys = []
    for child in clade.clades:
        child_lines, cy = build_tree_lines(child, leaf_y, depth + 1)
        lines.extend(child_lines)
        child_ys.append(cy)
    y_mid = (child_ys[0] + child_ys[-1]) / 2.0
    leaves = [l.name for l in clade.get_terminals()]
    clades_set = set(species_clade.get(l, "Other") for l in leaves)
    node_color = clade_colors.get(clades_set.pop(), "#888888") if len(clades_set) == 1 else "#888888"
    x_child = round((depth + 1) / max_depth, 5)
    lines.append([round(x_this, 5), round(y_mid, 2), x_child, round(y_mid, 2), node_color])
    lines.append([x_child, round(child_ys[0], 2), x_child, round(child_ys[-1], 2), node_color])
    return lines, y_mid

leaf_y = {leaf_order[i]: n - 0.5 - i for i in range(n)}
tree_lines, _ = build_tree_lines(tree.root, leaf_y)

# 6. Compact matrix: store as flat array with -999 for NaN
flat_matrix = []
for i in range(n):
    for j in range(n):
        v = cov_matrix[i, j]
        if np.isnan(v):
            flat_matrix.append(None)
        else:
            flat_matrix.append(round(float(v), 7))

# Species accession map
species_to_acc = {}
with open("sample.txt", "r") as f:
    reader = csv.reader(f, delimiter="\t")
    next(reader)
    for row in reader:
        species = row[0].strip().replace(" ", "_")
        if species in sample_to_tree_renames:
            species = sample_to_tree_renames[species]
        if species in species_to_idx:
            species_to_acc[species] = [row[1].strip(), row[2].strip()]

# Clade list per species (as indices into a clade name array for compactness)
clade_names = list(clade_colors.keys())
clade_idx_map = {c: i for i, c in enumerate(clade_names)}
species_clade_indices = [clade_idx_map[species_clade[sp]] for sp in leaf_order]

# Main data file
data = {
    "n": n,
    "leafOrder": leaf_order,
    "cladeNames": clade_names,
    "cladeColors": [clade_colors[c] for c in clade_names],
    "speciesCladeIdx": species_clade_indices,
    "cladeRanges": clade_ranges,
    "vmin": round(vmin, 4),
    "vmax": round(vmax, 4),
    "matrix": flat_matrix,
    "treeLines": tree_lines,
    "speciesToAcc": species_to_acc,
}

with open("heatmap_data.json", "w") as f:
    json.dump(data, f, separators=(',', ':'))

# Pair stats file (loaded on demand for reports)
with open("pair_stats.json", "w") as f:
    json.dump(pair_stats, f, separators=(',', ':'))

print(f"Exported {n} species, {len(pair_stats)} pair stats")
print(f"heatmap_data.json: {os.path.getsize('heatmap_data.json') / 1024 / 1024:.1f} MB")
print(f"pair_stats.json: {os.path.getsize('pair_stats.json') / 1024 / 1024:.1f} MB")
