import csv
from collections import defaultdict

REFERENCE_FILE = "data/supplementary_table6.csv"
OUR_FILE = "results/communities/communities_ge3.txt"

# 1. Baca komunitas referensi Huttlin et al.
reference = defaultdict(set)

with open(REFERENCE_FILE, newline="", encoding="utf-8") as f:
    for row in csv.DictReader(f):
        reference[row["Cluster Number"]].add(row["GeneID"])

# 2. Baca komunitas hasil MCL kita
ours = {}

with open(OUR_FILE, encoding="utf-8") as f:
    for i, line in enumerate(f, start=1):
        genes = set(line.split())
        if genes:
            ours[str(i)] = genes

# 3. Validasi
print("=== VALIDASI DATA ===")
print("Komunitas referensi:", len(reference))
print("Komunitas hasil MCL:", len(ours))

ref_genes = set().union(*reference.values())
our_genes = set().union(*ours.values())

print("GeneID referensi:", len(ref_genes))
print("GeneID hasil MCL:", len(our_genes))
print("GeneID sama:", len(ref_genes & our_genes))
print("GeneID hanya referensi:", len(ref_genes - our_genes))
print("GeneID hanya hasil MCL:", len(our_genes - ref_genes))

# 4. Cari pasangan komunitas dengan Jaccard tertinggi
matches = []

for ref_id, ref_set in reference.items():
    best = None

    for our_id, our_set in ours.items():
        intersection = len(ref_set & our_set)
        union = len(ref_set | our_set)
        jaccard = intersection / union if union else 0

        if best is None or jaccard > best["jaccard"]:
            best = {
                "reference_cluster": ref_id,
                "our_cluster": our_id,
                "intersection": intersection,
                "union": union,
                "jaccard": jaccard,
                "identical": ref_set == our_set,
            }

    matches.append(best)

# 5. Ringkasan hasil
identical = sum(m["identical"] for m in matches)

print("\n=== HASIL PERBANDINGAN ===")
print("Komunitas identik:", identical)
print("Komunitas tidak identik:", len(matches) - identical)
print("Persentase identik:", round(100 * identical / len(matches), 2), "%")
print(
    "Rata-rata Jaccard:",
    round(sum(m["jaccard"] for m in matches) / len(matches), 4)
)

# 6. Simpan hasil perbandingan
with open("results/reports/community_comparison.csv",
          "w", newline="", encoding="utf-8") as f:
    writer = csv.DictWriter(f, fieldnames=matches[0].keys())
    writer.writeheader()
    writer.writerows(matches)

print("\nLaporan disimpan:")
print("results/reports/community_comparison.csv")
