import csv
from pathlib import Path
from collections import Counter

import networkx as nx
import matplotlib.pyplot as plt

# Lokasi file
BASE = Path(".")
EDGE_FILE = BASE / "results/network/BioPlex_2.0.abc"
COMMUNITY_FILE = BASE / "results/communities/communities_ge3.txt"
DATA_FILE = Path("/Users/a/UAS BARU BIOINFOR/data/BioPlex_2.0.tsv")

OUTPUT = BASE / "results/visualization"
OUTPUT.mkdir(parents=True, exist_ok=True)


# 1. Membaca komunitas hasil MCL
communities = {}

with COMMUNITY_FILE.open() as f:
    for i, line in enumerate(f, start=1):
        members = line.strip().split()
        if len(members) >= 3:
            communities[f"C{i}"] = set(members)

print("Jumlah komunitas:", len(communities))


# 2. Membaca jaringan protein
G = nx.Graph()

with EDGE_FILE.open() as f:
    for line in f:
        parts = line.split()
        if len(parts) >= 2:
            G.add_edge(parts[0], parts[1])

print("Jumlah node:", G.number_of_nodes())
print("Jumlah edge:", G.number_of_edges())


# 3. Membuat peta protein ke komunitas
node_to_community = {}

for community, members in communities.items():
    for node in members:
        node_to_community[node] = community


# 4. Membuat peta GeneID ke simbol protein
symbols = {}

with DATA_FILE.open(encoding="utf-8", newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        symbols[row["GeneA"]] = row["SymbolA"]
        symbols[row["GeneB"]] = row["SymbolB"]


# 5. Memilih 6 komunitas terbesar
selected = sorted(
    communities,
    key=lambda c: len(communities[c]),
    reverse=True
)[:6]

selected_nodes = set()

for community in selected:
    selected_nodes.update(communities[community])

H = G.subgraph(selected_nodes).copy()

print("\nKomunitas yang divisualisasikan:")
for c in selected:
    print(c, ":", len(communities[c]), "protein")


# 6. Memberikan warna berdasarkan komunitas
palette = plt.get_cmap("tab10")

colors = {
    c: palette(i % 10)
    for i, c in enumerate(selected)
}

node_colors = [
    colors[node_to_community[n]]
    for n in H.nodes()
]

node_sizes = [
    35 + 12 * H.degree(n)
    for n in H.nodes()
]


# 7. Mengatur posisi node
pos = nx.spring_layout(
    H,
    seed=42,
    k=0.35,
    iterations=100
)

fig, ax = plt.subplots(figsize=(16, 12))

nx.draw_networkx_edges(
    H, pos,
    ax=ax,
    alpha=0.22,
    width=0.6
)

nx.draw_networkx_nodes(
    H, pos,
    ax=ax,
    node_color=node_colors,
    node_size=node_sizes,
    alpha=0.9
)

# Label hanya untuk node dengan degree tinggi
important_nodes = sorted(
    H.nodes(),
    key=lambda n: H.degree(n),
    reverse=True
)[:30]

labels = {
    n: symbols.get(n, n)
    for n in important_nodes
}

nx.draw_networkx_labels(
    H,
    pos,
    labels=labels,
    font_size=7,
    ax=ax
)

ax.set_title(
    "BioPlex 2.0 Protein Communities — MCL Inflation 2.0",
    fontsize=16
)

ax.axis("off")

legend = [
    plt.Line2D(
        [0], [0],
        marker="o",
        color="w",
        label=f"{c} ({len(communities[c])} proteins)",
        markerfacecolor=colors[c],
        markersize=9
    )
    for c in selected
]

ax.legend(handles=legend, loc="upper right")

plt.tight_layout()

output_file = OUTPUT / "mcl_communities.png"
plt.savefig(output_file, dpi=300, bbox_inches="tight")
plt.show()

print("\nVisualisasi disimpan:", output_file)
