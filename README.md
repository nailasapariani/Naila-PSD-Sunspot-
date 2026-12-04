# Naila-PSD-Sunspot-

**Tugas Akhir Mata Kuliah Digital Signal Processing (Pengolahan Sinyal Digital)**  
Universitas Padjadjaran — Semester 5  
**Nama:** Naila Tiara

Program Python dan Jupyter Notebook untuk menghitung **Power Spectral Density (PSD)** dari sembarang sinyal diskrit melalui **fungsi autokorelasi** (**Teorema Wiener–Khinchin Diskrit**), disertai contoh kasus nyata menggunakan data **Sunspot Tahunan (1700–2025)** dan **Sunspot Bulanan (1749–2026)** dari SILSO (V2.0).

---

## Struktur Proyek

```text
.
├── PSD_Sunspot_Autokorelasi.ipynb   # Notebook utama (pengolahan Tahunan, Bulanan & Perbandingan)
├── Auto Korelasi Materi.pdf         # Modul materi Analisis Autokorelasi Sampel (r_k)
├── PSD Materi.pdf                   # Modul materi PSD & instruksi Tugas Akhir
├── data/
│   ├── SN_y_tot_V2.0.csv            # Dataset resmi SILSO Sunspot Tahunan (1700–2025)
│   └── SN_m_tot_V2.0.csv            # Dataset resmi SILSO Sunspot Bulanan (1749–2026)
└── output/
    ├── psd_sunspot_tahunan.png      # Grafik 3 panel Sunspot Tahunan
    ├── psd_sunspot_bulanan.png      # Grafik 4 panel Sunspot Bulanan (termasuk dB penuh 0–6 siklus/thn)
    └── perbandingan_psd_sunspot.png # Grafik perbandingan 3 panel Tahunan vs Bulanan
```

---

## Formulasi Matematis (Teorema Wiener–Khinchin Diskrit)

1. **Autokorelasi Sampel Ternormalisasi ($-1 \le r_k \le 1$, $r_0 = 1$):**
   $$r_k = \frac{\sum_{t=k+1}^{n}(y_t - \bar{y})(y_{t-k} - \bar{y})}{\sum_{t=1}^{n}(y_t - \bar{y})^2}, \qquad \gamma_0 = \frac{1}{n}\sum_{t=1}^{n}(y_t - \bar{y})^2$$
2. **PSD melalui Autokorelasi (Teorema Wiener–Khinchin Diskrit):**
   $$S_{xx}(f) = \frac{\gamma_0}{f_s}\sum_{k=-(n-1)}^{n-1} r_k\,e^{-j2\pi f k / f_s}$$
3. **Hubungan Total Daya Sinyal:**
   $$P = \int_{-\infty}^{\infty} S_{xx}(f)\,df = \gamma_0, \qquad P_{[f_1, f_2]} = \int_{f_1}^{f_2} S_{xx}(f)\,df$$

---

## Ringkasan Hasil Perhitungan

| Parameter | Sunspot Tahunan (`1700–2025`) | Sunspot Bulanan (`1749–2026`) |
| :--- | :---: | :---: |
| Jumlah Sampel ($N$) | 326 | 3.335 |
| Frekuensi Sampling ($f_s$) | 1,0 sampel/tahun | 12,0 sampel/tahun |
| Batas Nyquist ($f_s/2$) | 0,50 siklus/tahun | 6,00 siklus/tahun |
| Daya Domain Waktu ($R_{xx}[0]$) | 3.822,3620 | 4.560,3509 |
| Integral PSD ($\sum S_{xx}[k]\Delta f$) | 3.822,3620 | 4.560,3509 |
| Frekuensi Puncak ($f_0$) | 0,09063 siklus/tahun | 0,09177 siklus/tahun |
| **Periode Dominan ($1/f_0$)** | **11,03 tahun** | **10,90 tahun** |
| Daya Pita Siklus 8–14 Tahun | 2.645,03 (69,2%) | 2.811,81 (61,7%) |

![Perbandingan PSD Sunspot Tahunan vs Bulanan](output/perbandingan_psd_sunspot.png)

---

## Cara Menjalankan

Pastikan Python 3 dengan `numpy` dan `matplotlib` sudah terpasang:

```bash
pip install numpy matplotlib
```

- **Menjalankan Notebook Interaktif:** buka `PSD_Sunspot_Autokorelasi.ipynb` di VS Code atau Jupyter Notebook lalu jalankan **Run All**.

## Sumber Data
- SILSO World Data Center, Royal Observatory of Belgium: https://www.sidc.be/SILSO/datafiles
