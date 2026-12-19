import csv
from pathlib import Path

import numpy as np
from scipy.sparse import coo_matrix, save_npz
from scipy.io import mmwrite

BASE = Path(".")
EDGE_FILE = BASE / "results/network/BioPlex_2.0.abc"
OUTPUT = BASE / "results/adjacency_matrix"

OUTPUT.mkdir(parents=True, exist_ok=True)

# 1. Membaca edge list
edges = []

with EDGE_FILE.open() as f:
    for line in f:
        parts = line.split()

        if len(parts) >= 2:
            edges.append((parts[0], parts[1]))

# 2. Mengumpulkan seluruh protein
nodes = sorted(set(
    node
    for edge in edges
    for node in edge
))

node_to_index = {
    node: i for i, node in enumerate(nodes)
}

# 3. Membentuk pasangan indeks
row = []
col = []

for u, v in edges:
    i = node_to_index[u]
    j = node_to_index[v]

    if i != j:
        row.extend([i, j])
        col.extend([j, i])

# 4. Membentuk sparse adjacency matrix
data = np.ones(len(row), dtype=np.int8)

A = coo_matrix(
    (data, (row, col)),
    shape=(len(nodes), len(nodes)),
    dtype=np.int8
).tocsr()

# Menghilangkan kemungkinan duplikasi
A.data[:] = 1
A.eliminate_zeros()

# 5. Menyimpan matriks
save_npz(OUTPUT / "BioPlex_adjacency.npz", A)

mmwrite(
    OUTPUT / "BioPlex_adjacency.mtx",
    A
)

# 6. Menyimpan indeks protein
with (OUTPUT / "node_index.csv").open(
    "w", newline="", encoding="utf-8"
) as f:
    writer = csv.writer(f)
    writer.writerow(["index", "GeneID"])

    for i, node in enumerate(nodes):
        writer.writerow([i, node])

# 7. Menyimpan sampel matriks 20 x 20
sample = A[:20, :20].toarray()

with (OUTPUT / "adjacency_sample_20x20.csv").open(
    "w", newline="", encoding="utf-8"
) as f:
    writer = csv.writer(f)
    writer.writerow(["GeneID"] + nodes[:20])

    for i, values in enumerate(sample):
        writer.writerow([nodes[i]] + values.tolist())

# 8. Ringkasan
print("\n=== ADJACENCY MATRIX ===")
print("Jumlah protein:", A.shape[0])
print("Dimensi matriks:", A.shape)
print("Jumlah elemen nonzero:", A.nnz)
print("Jumlah interaksi unik:", A.nnz // 2)
print("Matriks simetris:", (A != A.T).nnz == 0)
print("Diagonal nol:", np.all(A.diagonal() == 0))
print("Kepadatan jaringan:", A.nnz / (A.shape[0] ** 2))

print("\nFile tersimpan di:", OUTPUT)
