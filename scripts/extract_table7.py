import xml.etree.ElementTree as ET
from html.parser import HTMLParser
from pathlib import Path
import csv
import re

SOURCE = Path("data/supplementary_table7_bioc.xml")
OUTPUT = Path("data/table7_extracted")
OUTPUT.mkdir(parents=True, exist_ok=True)


class TableParser(HTMLParser):
    def __init__(self):
        super().__init__(convert_charrefs=True)
        self.rows = []
        self.row = None
        self.cell = None

    def handle_starttag(self, tag, attrs):
        tag = tag.lower()

        if tag == "tr":
            self.row = []

        elif tag in ("td", "th") and self.row is not None:
            self.cell = []

        elif tag == "br" and self.cell is not None:
            self.cell.append(" ")

    def handle_data(self, data):
        if self.cell is not None:
            self.cell.append(data)

    def handle_endtag(self, tag):
        tag = tag.lower()

        if tag in ("td", "th") and self.cell is not None:
            value = re.sub(r"\s+", " ", "".join(self.cell)).strip()
            self.row.append(value)
            self.cell = None

        elif tag == "tr" and self.row is not None:
            if self.row:
                self.rows.append(self.row)
            self.row = None


root = ET.parse(SOURCE).getroot()

for passage in root.findall(".//passage"):
    infons = {
        item.get("key"): item.text
        for item in passage.findall("infon")
    }

    if infons.get("section_type") != "TABLE":
        continue

    table_id = infons.get("id", "unknown")
    html_text = infons.get("xml", "")

    parser = TableParser()
    parser.feed(html_text)
    parser.close()

    rows = parser.rows

    if not rows:
        print(f"\n{table_id}: Tidak ditemukan baris tabel.")
        continue

    path = OUTPUT / f"{table_id}.csv"

    with path.open("w", newline="", encoding="utf-8") as f:
        writer = csv.writer(f)
        writer.writerows(rows)

    print(f"\n{table_id}: {len(rows)} baris")
    print("Header:", rows[0])
    print("Contoh:", rows[1:3])
    print("Disimpan:", path)

print("\nEkstraksi selesai.")
