# BioPlex 2.0 MCL Pipeline

Program Python untuk menjalankan alur yang saat ini sudah dilakukan melalui Terminal.

## 1. Letakkan dataset

Salin `BioPlex_2.0.tsv` ke folder `data/`, sehingga strukturnya menjadi:

```text
bioplex_mcl_python/
├── main.py
├── data/
│   └── BioPlex_2.0.tsv
├── scripts/
└── results/
```

## 2. Pastikan MCL dapat ditemukan

Di Terminal:

```bash
export PATH="$HOME/local/bin:$PATH"
which mcl
which mcxload
```

## 3. Jalankan program

Masuk ke folder proyek, lalu:

```bash
python3 main.py
```

Jika dataset disimpan di lokasi lain:

```bash
python3 main.py --input "/path/ke/BioPlex_2.0.tsv"
```

## 4. Hasil

Program membuat:
- `results/network/BioPlex_2.0.abc`: daftar pasangan protein.
- `results/network/BioPlex_2.0.mci`: matriks jaringan MCL.
- `results/network/BioPlex_2.0.tab`: pemetaan ID protein.
- `results/communities/communities_I2.0.txt`: hasil clustering MCL.
- `results/communities/communities_ge3.txt`: komunitas dengan minimal 3 protein.
- `results/reports/community_sizes.csv`: ukuran tiap komunitas.
- `results/reports/pipeline_summary.txt`: ringkasan proses.

## Catatan metode

- Kolom protein yang digunakan adalah `UniProtA` dan `UniProtB`.
- Tidak ada ambang `p(Interaction)` yang diterapkan.
- Jaringan dibuat tidak berarah dengan `--stream-mirror`.
- MCL menggunakan inflation `2.0` dan `--force-connected=y`.
- Filter ukuran komunitas minimal 3 protein diterapkan setelah MCL.

Program ini mengotomatisasi workflow yang sudah dijalankan. Jumlah komunitas belum boleh dianggap pasti sama dengan angka pada artikel sebelum versi input dan preprocessing asli artikel diverifikasi.
