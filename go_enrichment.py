import csv
import gzip
import os
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import hypergeom
from scipy.sparse import csr_matrix

# ============================================================
# 1. KONFIGURASI
# ============================================================

BIOPLEX = "/Users/a/UAS BARU BIOINFOR/data/BioPlex_2.0.tsv"
GAF = "data/go/HUMAN-uniprot.gaf.gz"
OBO = "data/go/go-basic.obo"
COMMUNITIES = "results/communities/communities_ge3.txt"
OUTPUT = "results/go"

FDR_THRESHOLD = 0.05
MIN_BACKGROUND_GENES = 2
MIN_COMMUNITY_GENES = 2

os.makedirs(OUTPUT, exist_ok=True)

# ============================================================
# 2. MEMBACA BIOPLEX
# ============================================================

print("[1/7] Membaca dataset BioPlex...", flush=True)

uniprot_to_gene = {}
universe = set()

with open(BIOPLEX, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        for accession, gene in [
            (row["UniprotA"], row["GeneA"]),
            (row["UniprotB"], row["GeneB"])
        ]:
            if not gene:
                continue

            universe.add(gene)

            if accession and accession != "UNKNOWN":
                base = accession.split("-")[0]

                previous = uniprot_to_gene.get(base)

                if previous is not None and previous != gene:
                    raise ValueError(
                        f"Accession {base} memiliki lebih dari satu GeneID."
                    )

                uniprot_to_gene[base] = gene

genes = sorted(universe)
gene_to_index = {gene: i for i, gene in enumerate(genes)}

M = len(genes)

print("Background GeneID:", M)
print("UniProt accession:", len(uniprot_to_gene))

# ============================================================
# 3. MEMBACA ONTOLOGI GO
# ============================================================

print("[2/7] Membaca ontologi GO...", flush=True)

parents = defaultdict(set)
alt_to_primary = {}
valid_go = {}

term = None
in_term = False

def save_term(data):
    if not data:
        return

    go_id = data.get("id")
    namespace = data.get("namespace")

    if not go_id or not namespace:
        return

    if data.get("obsolete", False):
        return

    if namespace not in {
        "biological_process",
        "molecular_function",
        "cellular_component"
    }:
        return

    valid_go[go_id] = namespace

    for alt_id in data.get("alt_ids", []):
        alt_to_primary[alt_id] = go_id

    for parent in data.get("parents", []):
        parents[go_id].add(parent)

with open(OBO, encoding="utf-8") as f:
    for line in f:
        line = line.strip()

        if line == "[Term]":
            if in_term:
                save_term(term)

            term = {
                "alt_ids": [],
                "parents": [],
                "obsolete": False
            }
            in_term = True

        elif line.startswith("["):
            if in_term:
                save_term(term)

            term = None
            in_term = False

        elif in_term and line.startswith("id: GO:"):
            term["id"] = line[4:]

        elif in_term and line.startswith("namespace:"):
            term["namespace"] = line.split(":", 1)[1].strip()

        elif in_term and line.startswith("alt_id: GO:"):
            term["alt_ids"].append(line.split(":", 1)[1].strip())

        elif in_term and line == "is_obsolete: true":
            term["obsolete"] = True

        elif in_term and line.startswith("is_a: GO:"):
            term["parents"].append(line.split()[1])

        elif (
            in_term
            and line.startswith("relationship: part_of GO:")
        ):
            term["parents"].append(line.split()[2])

if in_term:
    save_term(term)

namespace_to_aspect = {
    "biological_process": "P",
    "molecular_function": "F",
    "cellular_component": "C"
}

go_aspect = {
    go_id: namespace_to_aspect[namespace]
    for go_id, namespace in valid_go.items()
}

print("GO terms valid:", len(valid_go))

# ============================================================
# 4. MEMBANGUN ANOTASI GO
# ============================================================

print("[3/7] Membaca anotasi GO dan propagasi parent terms...", flush=True)

ancestor_cache = {}

def get_ancestors(go_id):
    if go_id in ancestor_cache:
        return ancestor_cache[go_id]

    visited = set()
    stack = list(parents.get(go_id, []))

    while stack:
        parent = stack.pop()

        if parent in visited:
            continue

        visited.add(parent)
        stack.extend(parents.get(parent, []))

    ancestor_cache[go_id] = visited
    return visited

gene_to_go = defaultdict(set)

with gzip.open(GAF, "rt", encoding="utf-8") as f:
    for line in f:
        if line.startswith("!"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) < 13:
            continue

        if fields[0] != "UniProtKB":
            continue

        # Hanya anotasi manusia
        if "taxon:9606" not in fields[12].split("|"):
            continue

        # Mengabaikan anotasi negatif
        if "NOT" in fields[3].split("|"):
            continue

        accession = fields[1].split("-")[0]
        go_id = fields[4]
        aspect = fields[8]

        gene = uniprot_to_gene.get(accession)

        if gene is None:
            continue

        go_id = alt_to_primary.get(go_id, go_id)

        if go_id not in go_aspect:
            continue

        if go_aspect[go_id] != aspect:
            continue

        # Anotasi langsung
        gene_to_go[gene].add(go_id)

        # Propagasi ke ancestor dalam aspek yang sama
        for ancestor in get_ancestors(go_id):
            if go_aspect.get(ancestor) == aspect:
                gene_to_go[gene].add(ancestor)

annotated_genes = len(gene_to_go)

print("GeneID dengan anotasi GO:", annotated_genes)

# ============================================================
# 5. MEMBANGUN SPARSE MATRIX GENE-GO
# ============================================================

print("[4/7] Membangun matriks anotasi GO...", flush=True)

go_terms = sorted({
    go_id
    for annotations in gene_to_go.values()
    for go_id in annotations
})

go_to_index = {
    go_id: i for i, go_id in enumerate(go_terms)
}

row_indices = []
col_indices = []

for gene, annotations in gene_to_go.items():
    gene_index = gene_to_index.get(gene)

    if gene_index is None:
        continue

    for go_id in annotations:
        row_indices.append(gene_index)
        col_indices.append(go_to_index[go_id])

annotation_matrix = csr_matrix(
    (
        np.ones(len(row_indices), dtype=np.int32),
        (row_indices, col_indices)
    ),
    shape=(M, len(go_terms)),
    dtype=np.int32
)

# Jumlah GeneID pada setiap GO term
background_counts = np.asarray(
    annotation_matrix.sum(axis=0)
).ravel()

# Hanya term dengan minimal dua GeneID di background
eligible_mask = background_counts >= MIN_BACKGROUND_GENES

eligible_indices = np.where(eligible_mask)[0]
eligible_go_terms = [
    go_terms[i] for i in eligible_indices
]

annotation_matrix = annotation_matrix[:, eligible_indices]
background_counts = background_counts[eligible_indices]

aspect_indices = {
    aspect: np.array([
        i for i, go_id in enumerate(eligible_go_terms)
        if go_aspect[go_id] == aspect
    ], dtype=int)
    for aspect in ["P", "F", "C"]
}

print("GO terms memenuhi syarat:", len(eligible_go_terms))

# ============================================================
# 6. MEMBACA KOMUNITAS DAN MEMBANGUN MATRIKS
# ============================================================

print("[5/7] Membaca komunitas MCL...", flush=True)

communities = {}
community_rows = []
community_cols = []

with open(COMMUNITIES) as f:
    for i, line in enumerate(f):
        members = set(line.strip().split())

        if len(members) < 3:
            continue

        community_id = f"C{i + 1}"

        if not members.issubset(universe):
            raise ValueError(
                f"GeneID di luar background ditemukan di {community_id}"
            )

        row_index = len(communities)
        communities[community_id] = members

        for gene in members:
            community_rows.append(row_index)
            community_cols.append(gene_to_index[gene])

if len(communities) != 1320:
    raise ValueError(
        f"Ditemukan {len(communities)} komunitas, bukan 1320."
    )

community_matrix = csr_matrix(
    (
        np.ones(len(community_rows), dtype=np.int32),
        (community_rows, community_cols)
    ),
    shape=(len(communities), M),
    dtype=np.int32
)

# Perkalian sparse matrix:
# baris = komunitas, kolom = GO term
print("Jumlah komunitas:", len(communities))
print("Menghitung irisan komunitas dengan GO terms...", flush=True)

count_matrix = community_matrix @ annotation_matrix

# ============================================================
# 7. FUNGSI BENJAMINI-HOCHBERG
# ============================================================

def benjamini_hochberg(p_values):
    p_values = np.asarray(p_values, dtype=float)

    m = len(p_values)

    if m == 0:
        return np.array([])

    order = np.argsort(p_values)
    sorted_p = p_values[order]

    adjusted = (
        sorted_p * m / np.arange(1, m + 1)
    )

    adjusted = np.minimum.accumulate(
        adjusted[::-1]
    )[::-1]

    adjusted = np.minimum(adjusted, 1.0)

    q_values = np.empty(m, dtype=float)
    q_values[order] = adjusted

    return q_values

# ============================================================
# 8. GO ENRICHMENT
# ============================================================

print("[6/7] Menjalankan GO enrichment...", flush=True)

fields = [
    "community_id",
    "GO_ID",
    "aspect",
    "community_size",
    "GO_genes_in_community",
    "GO_genes_in_background",
    "fold_enrichment",
    "p_value",
    "FDR"
]

all_path = f"{OUTPUT}/go_enrichment_all.csv"
sig_path = f"{OUTPUT}/go_enrichment_significant.csv"
summary_path = f"{OUTPUT}/go_enrichment_summary.csv"

summary = defaultdict(int)

total_tests = 0
total_significant = 0
total_reported = 0

with (
    open(all_path, "w", newline="") as all_file,
    open(sig_path, "w", newline="") as sig_file
):

    all_writer = csv.DictWriter(all_file, fieldnames=fields)
    sig_writer = csv.DictWriter(sig_file, fieldnames=fields)

    all_writer.writeheader()
    sig_writer.writeheader()

    for community_index, (community_id, members) in enumerate(
        communities.items()
    ):

        n = len(members)

        # Ambil jumlah gen untuk seluruh GO terms
        counts = count_matrix.getrow(community_index).toarray().ravel()

        for aspect in ["P", "F", "C"]:

            indices = aspect_indices[aspect]

            if len(indices) == 0:
                continue

            K = background_counts[indices]
            k = counts[indices]

            # Uji seluruh GO terms yang memenuhi syarat
            p_values = hypergeom.sf(
                k - 1,
                M,
                K,
                n
            )

            # Koreksi terhadap seluruh term yang diuji
            q_values = benjamini_hochberg(p_values)

            total_tests += len(indices)

            # Hanya simpan term dengan minimal dua anggota
            # dalam komunitas, setelah koreksi dilakukan
            report_mask = k >= MIN_COMMUNITY_GENES

            report_positions = np.where(report_mask)[0]

            for position in report_positions:

                term_index = indices[position]
                go_id = eligible_go_terms[term_index]

                fold = (
                    (k[position] / n) /
                    (K[position] / M)
                )

                record = {
                    "community_id": community_id,
                    "GO_ID": go_id,
                    "aspect": aspect,
                    "community_size": n,
                    "GO_genes_in_community": int(k[position]),
                    "GO_genes_in_background": int(K[position]),
                    "fold_enrichment": float(fold),
                    "p_value": float(p_values[position]),
                    "FDR": float(q_values[position])
                }

                all_writer.writerow(record)
                total_reported += 1

                if q_values[position] < FDR_THRESHOLD:
                    sig_writer.writerow(record)

                    summary[(community_id, aspect)] += 1
                    total_significant += 1

        if (community_index + 1) % 50 == 0:
            print(
                f"Progress: {community_index + 1}/"
                f"{len(communities)} komunitas | "
                f"GO signifikan: {total_significant}",
                flush=True
            )

# ============================================================
# 9. MENYIMPAN RINGKASAN
# ============================================================

print("[7/7] Menyimpan ringkasan...", flush=True)

with open(summary_path, "w", newline="") as f:
    writer = csv.writer(f)

    writer.writerow([
        "community_id",
        "aspect",
        "significant_GO_terms"
    ])

    for community_id in communities:
        for aspect in ["P", "F", "C"]:
            writer.writerow([
                community_id,
                aspect,
                summary[(community_id, aspect)]
            ])

# ============================================================
# 10. HASIL AKHIR
# ============================================================

print("\n===================================")
print("       GO ENRICHMENT SELESAI")
print("===================================")

print("Background GeneID:", M)
print("GeneID dengan anotasi GO:", annotated_genes)
print("Jumlah komunitas:", len(communities))
print("GO terms diuji:", len(eligible_go_terms))
print("Total pengujian:", total_tests)
print("GO terms dengan >=2 anggota komunitas:", total_reported)
print("GO terms signifikan:", total_significant)
print("FDR threshold:", FDR_THRESHOLD)

for aspect, name in [
    ("P", "Biological Process"),
    ("F", "Molecular Function"),
    ("C", "Cellular Component")
]:
    count = summary_total = sum(
        summary[(community_id, aspect)]
        for community_id in communities
    )

    print(f"{name}: {count} GO terms signifikan")

print("\nFile hasil:")
print(all_path)
print(sig_path)
print(summary_path)
