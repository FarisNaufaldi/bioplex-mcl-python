import csv
import re
from pathlib import Path
from collections import defaultdict

OBO = Path("data/go/go-basic.obo")
OUR_FILE = Path("results/go/go_enrichment_significant.csv")
REF_DIR = Path("data/table7_extracted")
OUT = Path("results/comparison_table7")
OUT.mkdir(parents=True, exist_ok=True)

ASPECTS = {
    "P": ("GO_BP", "Table_1.csv"),
    "C": ("GO_CC", "Table_2.csv"),
    "F": ("GO_MF", "Table_3.csv"),
}


def normalize(text):
    text = text.lower().strip()
    text = re.sub(r"[^a-z0-9]+", " ", text)
    return " ".join(text.split())


def load_go_names(path):
    names = {}
    current_id = None
    current_name = None
    obsolete = False

    with path.open(encoding="utf-8") as f:
        for line in f:
            line = line.strip()

            if line == "[Term]":
                if current_id and current_name and not obsolete:
                    names[current_id] = current_name
                current_id = None
                current_name = None
                obsolete = False

            elif line.startswith("id: "):
                current_id = line[4:]

            elif line.startswith("name: "):
                current_name = line[6:]

            elif line == "is_obsolete: true":
                obsolete = True

        if current_id and current_name and not obsolete:
            names[current_id] = current_name

    return names


def cluster_name(value):
    return f"C{int(float(value))}"


def read_reference(path, aspect):
    rows = {}

    with path.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            key = (
                cluster_name(row["Cluster"]),
                normalize(row["Term"].split(":", 1)[1])
            )

            rows[key] = {
                "community_id": key[0],
                "term": row["Term"].split(":", 1)[1],
                "aspect": aspect,
                "community_size": int(float(row["# Targets"])),
                "matched_genes": int(float(row["# Match Targets"])),
                "background_genes": int(float(row["Total Match"])),
                "background_size": int(float(row["Total"])),
                "FDR_reference": float(row["AdjPValue"]),
            }

    return rows


def read_ours(path, go_names):
    rows = {}

    with path.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            go_id = row["GO_ID"]
            aspect = row["aspect"]

            if go_id not in go_names:
                continue

            key = (
                row["community_id"],
                normalize(go_names[go_id])
            )

            rows[key] = {
                "community_id": row["community_id"],
                "GO_ID": go_id,
                "term": go_names[go_id],
                "aspect": aspect,
                "community_size": int(row["community_size"]),
                "matched_genes": int(row["GO_genes_in_community"]),
                "background_genes": int(row["GO_genes_in_background"]),
                "fold_enrichment": float(row["fold_enrichment"]),
                "p_value": float(row["p_value"]),
                "FDR_ours": float(row["FDR"]),
            }

    return rows


go_names = load_go_names(OBO)
ours = read_ours(OUR_FILE, go_names)

summary = []
all_matches = []
all_reference_only = []
all_ours_only = []

for aspect, (tab_name, filename) in ASPECTS.items():
    reference = read_reference(REF_DIR / filename, aspect)

    ref_keys = set(reference)
    our_keys = {
        key for key, row in ours.items()
        if row["aspect"] == aspect
    }

    common = ref_keys & our_keys
    ref_only = ref_keys - our_keys
    our_only = our_keys - ref_keys

    exact_community_matches = len({
        key[0] for key in common
    })

    summary.append({
        "aspect": aspect,
        "reference_terms": len(ref_keys),
        "our_significant_terms": len(our_keys),
        "matching_terms": len(common),
        "reference_only": len(ref_only),
        "ours_only": len(our_only),
        "communities_with_matching_terms": exact_community_matches,
        "total_communities": 1320,
    })

    for key in sorted(common):
        ref = reference[key]
        own = ours[key]

        all_matches.append({
            "community_id": key[0],
            "aspect": aspect,
            "GO_ID": own["GO_ID"],
            "term": own["term"],
            "community_size_reference": ref["community_size"],
            "community_size_ours": own["community_size"],
            "matched_genes_reference": ref["matched_genes"],
            "matched_genes_ours": own["matched_genes"],
            "background_genes_reference": ref["background_genes"],
            "background_genes_ours": own["background_genes"],
            "FDR_reference": ref["FDR_reference"],
            "FDR_ours": own["FDR_ours"],
        })

    for key in sorted(ref_only):
        all_reference_only.append({
            "community_id": key[0],
            "aspect": aspect,
            "term": reference[key]["term"],
        })

    for key in sorted(our_only):
        all_ours_only.append({
            "community_id": key[0],
            "aspect": aspect,
            "GO_ID": ours[key]["GO_ID"],
            "term": ours[key]["term"],
        })


def write_csv(filename, rows):
    if not rows:
        print(f"Tidak ada data: {filename}")
        return

    with (OUT / filename).open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)


write_csv("go_comparison_summary.csv", summary)
write_csv("go_matching_terms.csv", all_matches)
write_csv("go_reference_only.csv", all_reference_only)
write_csv("go_ours_only.csv", all_ours_only)

print("\n=== RINGKASAN PERBANDINGAN GO ===")
for row in summary:
    print(
        f"{row['aspect']}: "
        f"Referensi={row['reference_terms']}, "
        f"Hasil kita={row['our_significant_terms']}, "
        f"Cocok={row['matching_terms']}, "
        f"Hanya referensi={row['reference_only']}, "
        f"Hanya kita={row['ours_only']}"
    )

print("\nTotal istilah yang cocok:", len(all_matches))
print("Total komunitas dengan istilah cocok per aspek dihitung di atas.")
print("Hasil disimpan di:", OUT)
