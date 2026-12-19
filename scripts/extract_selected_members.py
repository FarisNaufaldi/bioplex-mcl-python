import csv
from pathlib import Path
from collections import defaultdict

community_file = Path("results/communities/communities_ge3.txt")
dataset_file = Path("/Users/a/UAS BARU BIOINFOR/data/BioPlex_2.0.tsv")
output_file = Path("results/reports/selected_community_members.csv")

selected = {
    "C1", "C2", "C3", "C5", "C7", "C11", "C14",
    "C16", "C23", "C28", "C30", "C33", "C35",
    "C36", "C38", "C48", "C62", "C68", "C92", "C102"
}

# Membuat pemetaan GeneID -> Symbol
gene_symbols = defaultdict(set)

with open(dataset_file, newline="", encoding="utf-8") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        gene_symbols[row["GeneA"]].add(row["SymbolA"])
        gene_symbols[row["GeneB"]].add(row["SymbolB"])

# Mengambil anggota komunitas
output_rows = []

with open(community_file, encoding="utf-8") as f:
    for index, line in enumerate(f, start=1):
        community_id = f"C{index}"

        if community_id not in selected:
            continue

        gene_ids = line.split()

        for gene_id in gene_ids:
            symbols = sorted(
                s for s in gene_symbols.get(gene_id, set())
                if s and s != "UNKNOWN"
            )

            output_rows.append({
                "community_id": community_id,
                "GeneID": gene_id,
                "Symbol": ";".join(symbols) if symbols else "UNKNOWN"
            })

output_file.parent.mkdir(parents=True, exist_ok=True)

with open(output_file, "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=["community_id", "GeneID", "Symbol"]
    )
    writer.writeheader()
    writer.writerows(output_rows)

print("Ekstraksi selesai.")
print("Jumlah komunitas:", len(selected))
print("Jumlah anggota protein:", len(output_rows))
print("File:", output_file)

print("\nJumlah anggota per komunitas:")
counts = defaultdict(int)

for row in output_rows:
    counts[row["community_id"]] += 1

for cid in sorted(counts, key=lambda x: int(x[1:])):
    print(cid, counts[cid])
