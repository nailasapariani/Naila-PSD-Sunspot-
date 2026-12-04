# Naila-PSD-Sunspot-

**Panduan Lengkap Proyek Akhir Digital Signal Processing (Pengolahan Sinyal Digital)**  
Universitas Padjadjaran — Semester 5  
**Penulis:** Naila Tiara

Repositori ini berisi implementasi program **Power Spectral Density (PSD)** untuk **sembarang sinyal diskrit** melalui **autokorelasi sampel ternormalisasi** (**Teorema Wiener–Khinchin Diskrit**), mengacu langsung pada dua modul kuliah (`Auto Korelasi Materi.pdf` dan `PSD Materi.pdf`), dengan studi kasus data astronomi **Sunspot Tahunan (1700–2025)** dan **Sunspot Bulanan (1749–2026)** dari SILSO (V2.0).

---

## Daftar Isi
1. [Flowchart Alur Program](#flowchart-alur-program)
2. [Struktur Repositori](#struktur-repositori)
3. [Panduan Landasan Teori (Step-by-Step)](#panduan-landasan-teori-step-by-step)
4. [Panduan Instalasi & Menjalankan Notebook](#panduan-instalasi--menjalankan-notebook)
5. [Panduan Memakai Fungsi untuk Sembarang Sinyal](#panduan-memakai-fungsi-untuk-sembarang-sinyal)
6. [Hasil Contoh Kasus: Sunspot Tahunan vs Bulanan](#hasil-contoh-kasus-sunspot-tahunan-vs-bulanan)
7. [Sumber Data & Referensi](#sumber-data--referensi)

---

## Flowchart Alur Program

Diagram alir hitam putih berikut merangkum seluruh tahapan algoritma dari input data sunspot tahunan dan bulanan, perhitungan autokorelasi sampel ternormalisasi ($r_k$), evaluasi Teorema Wiener–Khinchin Diskrit, percabangan *one-sided/two-sided* PSD, hingga verifikasi matematis dan visualisasi perbandingan:

<p align="center">
  <img src="output/flowchart_psd_autokorelasi.png" alt="Flowchart Perhitungan PSD melalui Autokorelasi" width="760">
</p>

> Berkas gambar flowchart beresolusi tinggi (300 DPI, hitam putih) tersedia di [`output/flowchart_psd_autokorelasi.png`](output/flowchart_psd_autokorelasi.png).

---

## Struktur Repositori

```text
.
├── README.md                                 # Panduan utama proyek (file ini)
├── Laporan_PSD_Sunspot.tex                   # Sumber laporan projek akhir (LaTeX)
├── PSD_Sunspot_Autokorelasi.ipynb            # Notebook utama: fungsi umum, Sunspot Tahunan, Bulanan & Perbandingan
├── Auto Korelasi Materi.pdf                  # Modul kuliah: Analisis Autokorelasi Sampel (r_k)
├── PSD Materi.pdf                            # Modul kuliah: Power Spectral Density & Tugas Akhir
├── data/
│   ├── SN_y_tot_V2.0.csv                     # Dataset resmi SILSO Sunspot Tahunan (1700–2025, fs = 1/thn)
│   └── SN_m_tot_V2.0.csv                     # Dataset resmi SILSO Sunspot Bulanan (1749–2026, fs = 12/thn)
└── output/
    ├── flowchart_psd_autokorelasi.png        # Flowchart hitam putih alur program PSD via Autokorelasi
    ├── psd_sunspot_tahunan.png               # Grafik 3 panel hasil pengolahan Sunspot Tahunan
    ├── psd_sunspot_bulanan.png               # Grafik 4 panel hasil pengolahan Sunspot Bulanan
    └── perbandingan_psd_sunspot.png          # Grafik perbandingan 3 panel Tahunan vs Bulanan
```

---

## Panduan Landasan Teori (Step-by-Step)

Alur perhitungan di dalam [`PSD_Sunspot_Autokorelasi.ipynb`](PSD_Sunspot_Autokorelasi.ipynb) menggabungkan kedua modul secara berurutan:

### Tahap 1 & 2 — Autokorelasi Sampel Ternormalisasi (`Auto Korelasi Materi.pdf`)
Untuk deret waktu diskrit $y_1, y_2, \dots, y_n$:
1. **Rata-rata sampel:**
   $$\bar{y} = \frac{1}{n}\sum_{t=1}^{n} y_t$$
2. **Simpangan, penyebut, dan varians ($\gamma_0$):**
   $$d_t = y_t - \bar{y}, \qquad \text{penyebut} = \sum_{t=1}^{n}(y_t - \bar{y})^2, \qquad \gamma_0 = \frac{1}{n}\sum_{t=1}^{n}(y_t - \bar{y})^2$$
3. **Autokorelasi sampel ternormalisasi** ($-1 \le r_k \le 1$, $r_0 = 1$, dan simetris $r_{-k} = r_k$):
   $$r_k = \frac{\sum_{t=k+1}^{n}(y_t - \bar{y})(y_{t-k} - \bar{y})}{\sum_{t=1}^{n}(y_t - \bar{y})^2}, \qquad \gamma_k = \gamma_0 \cdot r_k$$

> **Verifikasi Contoh Soal Modul (`Auto Korelasi Materi.pdf` hal. 2–4):**  
> Untuk $y = [1, 2, 3, 4, 5, 4, 3, 6, 3, 2, 1]$ ($n = 11$), fungsi `hitung_autokorelasi_sampel(y)` di notebook menghasilkan nilai yang **100% identik** dengan perhitungan manual di PDF:  
> $\bar{y} = 3{,}0909$, penyebut $= 24{,}9091$, $r_0 = 1{,}0000$, $r_1 = 0{,}3026$, dan $r_2 = -0{,}0262$.

### Tahap 3 & 4 — Teorema Wiener–Khinchin Diskrit & One-Sided PSD (`PSD Materi.pdf`)
1. **Teorema Wiener–Khinchin Diskrit** pada grid frekuensi $f_i = i \cdot \Delta f$ dengan $M = 2n - 1$ dan $\Delta f = f_s / M$:
   $$S_{xx}(f) = \frac{1}{f_s}\sum_{k=-(n-1)}^{n-1} \gamma_k\,e^{-j2\pi f k / f_s} = \frac{\gamma_0}{f_s}\sum_{k=-(n-1)}^{n-1} r_k\,e^{-j2\pi f k / f_s}$$
2. **One-Sided PSD** (untuk sinyal riil pada $0 \le f \le f_s/2$): nilai PSD pada frekuensi positif non-DC ($f > 0$) **dikalikan 2** agar total daya tetap terjaga.

### Tahap 5 — Verifikasi Total Daya, Periodogram, & Daya Pita Frekuensi
- **Kekekalan Total Daya:**
  $$P = \int_{-\infty}^{\infty} S_{xx}(f)\,df \approx \sum S_{xx}(f_i)\,\Delta f = \gamma_0$$
- **Ekuivalensi Periodogram:**
  $$\hat{S}_{xx}[k] = \frac{1}{f_s N}\left|X[k]\right|^2$$
- **Daya pada Pita Frekuensi Tertentu $[f_1, f_2]$:**
  $$P_{[f_1, f_2]} = \int_{f_1}^{f_2} S_{xx}(f)\,df$$

---

## Panduan Instalasi & Menjalankan Notebook

### 1. Clone Repositori
```bash
git clone https://github.com/nailasapariani/Naila-PSD-Sunspot-.git
cd Naila-PSD-Sunspot-
```

### 2. Install Library yang Dibutuhkan
Pastikan **Python 3.10+** sudah terpasang, lalu install dependensi:
```bash
pip install numpy matplotlib jupyter
```

### 3. Jalankan Notebook
- **Via VS Code:** buka `PSD_Sunspot_Autokorelasi.ipynb` → pilih kernel Python → klik **Run All**.
- **Via Jupyter Notebook:**
  ```bash
  jupyter notebook PSD_Sunspot_Autokorelasi.ipynb
  ```

### Peta Bagian di Dalam Notebook (`PSD_Sunspot_Autokorelasi.ipynb`)
| Bagian | Isi Sel |
| :--- | :--- |
| **Bagian 1** | Implementasi fungsi umum (`hitung_autokorelasi_sampel`, `hitung_psd_autokorelasi`, `hitung_psd_periodogram`, `hitung_total_daya`, `hitung_daya_pita`) + verifikasi contoh soal PDF. |
| **Bagian 2** | Pengolahan khusus **Sunspot Tahunan** (`SN_y_tot_V2.0.csv`, $f_s = 1$/thn): inspeksi data, perhitungan $r_k$ & PSD, daya pita siklus 8–14 thn & modulasi >30 thn, dan plot 3 panel. |
| **Bagian 3** | Pengolahan khusus **Sunspot Bulanan** (`SN_m_tot_V2.0.csv`, $f_s = 12$/thn): inspeksi data, perhitungan $r_k$ & PSD, daya pita siklus 8–14 thn & frekuensi tinggi >0,5 siklus/thn, dan plot 4 panel (termasuk skala dB penuh $0$–$6$ siklus/thn). |
| **Bagian 4** | **Perbandingan Tahunan vs Bulanan:** overlay autokorelasi $r_k \in [-1, 1]$, PSD skala linear, PSD skala dB, dan tabel ringkasan metrik. |
| **Bagian 5** | Kesimpulan utama hasil analisis matematis dan fisis. |

---

## Panduan Memakai Fungsi untuk Sembarang Sinyal

Fungsi di Bagian 1 notebook bersifat umum dan dapat langsung dipakai untuk **sembarang sinyal diskrit** `y` dengan frekuensi sampling `fs`:

```python
import numpy as np

# Contoh: sembarang sinyal gabungan sinus 5 Hz + noise dengan fs = 100 Hz
fs = 100.0
t = np.arange(0, 4.0, 1.0 / fs)
y = 2.0 * np.sin(2 * np.pi * 5.0 * t) + 0.3 * np.random.default_rng(0).standard_normal(len(t))

# Hitung autokorelasi sampel & PSD via Teorema Wiener-Khinchin
hasil = hitung_psd_autokorelasi(y, fs=fs, one_sided=True)

print("Autokorelasi r_0 :", hasil["r_pos"][0])
print("Daya waktu γ_0   :", hasil["gamma_0"])
print("Integral PSD     :", hasil["daya_psd"])
```

---

## Hasil Contoh Kasus: Sunspot Tahunan vs Bulanan

### Ringkasan Perbandingan Metrik

| Parameter | Sunspot Tahunan (`1700–2025`) | Sunspot Bulanan (`1749–2026`) |
| :--- | :---: | :---: |
| Jumlah Sampel ($n$) | 326 | 3.335 |
| Frekuensi Sampling ($f_s$) | 1,0 sampel/tahun | 12,0 sampel/tahun |
| Batas Nyquist ($f_s/2$) | 0,50 siklus/tahun | 6,00 siklus/tahun |
| Rata-rata Sampel ($\bar{y}$) | 78,8963 | 82,1797 |
| Autokorelasi Lag 0 ($r_0$) | 1,0000 | 1,0000 |
| Autokorelasi Lag ~11 Tahun | $r_{11} = 0{,}6410$ | $r_{131} = 0{,}5584$ |
| Varians / Daya Waktu ($\gamma_0$) | **3.822,3620** | **4.560,3509** |
| Integral PSD ($\sum S_{xx}\Delta f$) | **3.822,3620** (selisih `3,18e-12`) | **4.560,3509** (selisih `9,91e-11`) |
| Selisih Maks. vs Periodogram | `1,85e-09` | `1,09e-08` |
| Frekuensi Puncak ($f_0$) | **0,09063 siklus/tahun** | **0,09177 siklus/tahun** |
| **Periode Dominan ($1/f_0$)** | **11,03 tahun** | **10,90 tahun** |
| Daya Pita Siklus 8–14 Tahun | 2.645,03 (**69,2%**) | 2.811,81 (**61,7%**) |
| Daya Khas Masing-masing | Modulasi >30 thn: **18,1%** | Frekuensi tinggi >0,5: **10,5%** |

### Visualisasi Hasil

#### 1. Pengolahan Data Sunspot Tahunan (`fs = 1 sampel/tahun`)
![Hasil PSD Sunspot Tahunan](output/psd_sunspot_tahunan.png)

#### 2. Pengolahan Data Sunspot Bulanan (`fs = 12 sampel/tahun`)
![Hasil PSD Sunspot Bulanan](output/psd_sunspot_bulanan.png)

#### 3. Perbandingan Sunspot Tahunan vs Bulanan
![Perbandingan PSD Sunspot Tahunan vs Bulanan](output/perbandingan_psd_sunspot.png)

### Poin Interpretasi Utama
1. **Validasi Matematis Eksak:** Nilai integral PSD sama persis dengan varians $\gamma_0$ dan ekuivalen dengan Periodogram (galat $\sim 10^{-8}$–$10^{-9}$).
2. **Deteksi Siklus Matahari (*Schwabe Cycle* ~11 Tahun):** Terkonfirmasi pada dua domain sekaligus — puncak autokorelasi positif berulang di lag $\pm 11$ tahun ($r_{11} = 0{,}6410$ dan $r_{131} = 0{,}5584$) serta puncak tajam PSD di **11,03 tahun** (tahunan) dan **10,90 tahun** (bulanan).
3. **Pengaruh Frekuensi Sampling ($f_s$):** Data bulanan ($f_s = 12$/thn) memiliki total daya lebih besar (`4.560,35` vs `3.822,36`) karena masih memuat fluktuasi jangka pendek pada $0{,}5 < f \le 6{,}0$ siklus/tahun (**10,5%** total daya) yang sudah ter-rata-ratakan (*low-pass filtered*) pada data tahunan.

---

## Sumber Data & Referensi

### Sumber Data Observasi
1. **SILSO World Data Center (2026)** — *The International Sunspot Number (Version 2.0): Yearly Mean (`SN_y_tot_V2.0.csv`, 1700–2025) & Monthly Mean (`SN_m_tot_V2.0.csv`, Jan 1749–Nov 2026)*, Royal Observatory of Belgium, Brussels. Tersedia di: https://www.sidc.be/SILSO/datafiles

### Modul Mata Kuliah
2. Modul Mata Kuliah Pemrosesan Sinyal Digital untuk Sensor dan Citra: `Auto Korelasi Materi.pdf` & `PSD Materi.pdf`, Program Studi Fisika, FMIPA Universitas Padjadjaran.

### Referensi Fisika Matahari, Siklus Bintik Matahari, & Angin Matahari
3. **Lazar, M. (ed.) (2012)** *Exploring the Solar Wind*. Rijeka: InTech. ISBN 978-953-51-0339-4. DOI: https://doi.org/10.5772/2079
4. **Visakh Kumar, U.L. & Kurian, P.J. (2012)** 'Solar wind: origin, properties and impact on Earth', dalam Lazar, M. (ed.) *Exploring the Solar Wind*. Rijeka: InTech, hlm. 29–46.
5. **Wang, X., Klecker, B. & Wurz, P. (2012)** 'Solar wind composition associated with the solar activity', dalam Lazar, M. (ed.) *Exploring the Solar Wind*. Rijeka: InTech, hlm. 49–68.
6. **Tlatov, A.G. & Filippov, B.P. (2012)** 'Impact of the large-scale solar magnetic field on the solar corona and solar wind', dalam Lazar, M. (ed.) *Exploring the Solar Wind*. Rijeka: InTech, hlm. 261–284.
7. **Kudela, K. (2012)** 'Variability of low energy cosmic rays near Earth', dalam Lazar, M. (ed.) *Exploring the Solar Wind*. Rijeka: InTech, hlm. 285–314.
8. **Hathaway, D.H. (2015)** 'The solar cycle', *Living Reviews in Solar Physics*, 12(1), hlm. 1–87.

### Referensi Pemrosesan Sinyal Digital & Analisis Spektral
9. **Blackman, R.B. & Tukey, J.W. (1958)** *The Measurement of Power Spectra from the Point of View of Communications Engineering*. New York: Dover Publications.
10. **Harris, F.J. (1978)** 'On the use of windows for harmonic analysis with the discrete Fourier transform', *Proceedings of the IEEE*, 66(1), hlm. 51–83.
11. **Kay, S.M. (1988)** *Modern Spectral Estimation: Theory and Application*. Englewood Cliffs, NJ: Prentice Hall.
12. **Oppenheim, A.V. & Schafer, R.W. (2010)** *Discrete-Time Signal Processing*. Edisi ke-3. Upper Saddle River, NJ: Pearson.
13. **Proakis, J.G. & Manolakis, D.G. (2007)** *Digital Signal Processing: Principles, Algorithms, and Applications*. Edisi ke-4. Upper Saddle River, NJ: Pearson.
14. **Stoica, P. & Moses, R.L. (2005)** *Spectral Analysis of Signals*. Upper Saddle River, NJ: Pearson Prentice Hall.
15. **Welch, P.D. (1967)** 'The use of fast Fourier transform for the estimation of power spectra: a method based on time averaging over short, modified periodograms', *IEEE Transactions on Audio and Electroacoustics*, 15(2), hlm. 70–73.
