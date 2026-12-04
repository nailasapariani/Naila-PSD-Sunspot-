# Laporan Tugas Akhir Digital Signal Processing: Perhitungan Power Spectral Density (PSD) melalui Autokorelasi pada Data Sunspot Tahunan dan Bulanan

**Nama:** Naila Tiara  
**Program Studi / Universitas:** Universitas Padjadjaran (Semester 5)  
**Mata Kuliah:** Digital Signal Processing (Pengolahan Sinyal Digital)  
**Topik:** Estimasi Power Spectral Density (PSD) melalui Fungsi Autokorelasi (Teorema Wiener–Khinchin Diskrit)

---

## 1. Pendahuluan

### 1.1 Latar Belakang
Dalam pengolahan sinyal digital (*Digital Signal Processing* / DSP), memahami bagaimana daya suatu sinyal tersebar pada berbagai komponen frekuensi merupakan langkah penting untuk analisis spektral. Berbeda dengan spektrum amplitudo biasa (seperti FFT standar) yang nilainya dapat berubah bergantung pada durasi perekaman atau resolusi frekuensi, **Power Spectral Density (PSD)** atau kerapatan daya spektral menormalisasi nilai daya terhadap lebar pita frekuensi (*frequency bin*). Oleh karena itu, PSD sangat ideal digunakan untuk menganalisis sinyal acak (*random signals*), sinyal kuasi-periodik, dan derau (*noise*) yang berlangsung terus-menerus.

Salah satu pendekatan matematis paling fundamental untuk menghitung PSD adalah melalui **fungsi autokorelasi** berdasarkan **Teorema Wiener–Khinchin**, yaitu bahwa PSD merupakan pasangan Transformasi Fourier dari fungsi autokorelasi sinyal. Sebagai contoh kasus nyata untuk menguji implementasi program, digunakan deret waktu astronomi klasik berupa **data jumlah bintik matahari (*sunspot number*)** tahunan dan bulanan dari SILSO (*Sunspot Index and Long-term Solar Observations*), yang diketahui memiliki siklus alami matahari (*Schwabe cycle*) sekitar 11 tahun disertai fluktuasi acak.

### 1.2 Tujuan
Sesuai dengan instruksi Tugas Akhir pada modul mata kuliah Digital Signal Processing, tujuan dari pengerjaan tugas ini adalah:
1. Merancang dan mengimplementasikan program Python untuk menghitung **Power Spectral Density (PSD)** dari sembarang sinyal diskrit melalui **fungsi autokorelasi** (Teorema Wiener–Khinchin Diskrit).
2. Menerapkan program tersebut pada contoh kasus nyata menggunakan data **Sunspot Tahunan (1700–2025)** dan **Sunspot Bulanan (1749–2026)**.
3. Memverifikasi kebenaran perhitungan secara matematis (kesetaraan dengan Periodogram dan kekekalan total daya terhadap Rₓₓ[0]) serta secara fisis (deteksi siklus matahari ~11 tahun).

---

## 2. Dasar Teori

### 2.1 Konsep Utama Power Spectral Density (PSD)
**Power Spectral Density (PSD)** menggambarkan bagaimana daya (energi per satuan waktu) dari suatu sinyal didistribusikan ke berbagai komponen frekuensi. Tiga konsep utama PSD meliputi:
- **Transformasi Domain:** Mengubah sinyal dari domain waktu (amplitudo terhadap waktu) menjadi domain frekuensi (distribusi daya terhadap frekuensi) melalui Transformasi Fourier dari fungsi autokorelasi atau metode FFT.
- **Satuan Pengukuran:** Karena mengukur kerapatan daya per satuan lebar pita (*bandwidth*), satuan PSD umumnya dinyatakan dalam W/Hz (atau dBm/Hz dan dB/Hz pada skala logaritmik). Pada data sunspot, satuan PSD dinyatakan dalam SSN² / (siklus/tahun) atau skala logaritmik dB.
- **Total Daya sebagai Luas Area:** Luas area di bawah kurva grafik PSD pada rentang frekuensi tertentu merepresentasikan total daya rata-rata sinyal pada rentang frekuensi tersebut.

### 2.2 Formulasi Matematis Sinyal Waktu-Kontinu
Untuk sinyal daya waktu-kontinu x(t) yang berlangsung terus-menerus, PSD didefinisikan melalui dua pendekatan yang ekuivalen menurut **Teorema Wiener–Khinchin**:

1. **Definisi Langsung (Limit Transformasi Fourier):**
   - Sₓₓ(f) = lim (T → ∞) (1 / T) · E[ |Xₜ(f)|² ]
   - dengan Xₜ(f) = ∫₋ᵀ/₂ᵀ/₂ x(t) e^(−j2πft) dt merupakan Transformasi Fourier dari sinyal yang dibatasi pada jendela [−T/2, T/2].

2. **Teorema Wiener–Khinchin (Melalui Autokorelasi):**
   - Untuk proses stokastik stasioner (*wide-sense stationary*), PSD merupakan Transformasi Fourier dari fungsi autokorelasi Rₓₓ(τ):
   - Rₓₓ(τ) = E[ x(t) · x*(t − τ) ]
   - Sₓₓ(f) = ∫₋∞∞ Rₓₓ(τ) e^(−j2πfτ) dτ

### 2.3 Formulasi Matematis Sinyal Waktu-Diskrit (DSP)
Dalam pemrosesan sinyal digital di komputer, sinyal dicuplik pada frekuensi sampling fₛ (periode pencuplikan Tₛ = 1/fₛ) sebanyak N sampel: x[0], x[1], ..., x[N − 1].

1. **Fungsi Autokorelasi Diskrit (Estimasi Biased):**
   - Rₓₓ[m] = E[ x[n] · x*[n − m] ] ≈ (1 / N) · ∑ₙ x[n] · x*[n − m], untuk lag m = −(N − 1), ..., 0, ..., +(N − 1)
   - Pembagian dengan N (estimasi *biased*) digunakan karena menjamin hasil PSD selalu bernilai non-negatif dan ekuivalen persis dengan estimasi Periodogram.

2. **Teorema Wiener–Khinchin Diskrit (PSD via Autokorelasi):**
   - Sₓₓ(f) = (1 / fₛ) · ∑ₘ Rₓₓ[m] · e^(−j2πfm / fₛ)

3. **Periodogram (Estimasi Dasar sebagai Pembanding):**
   - Ŝₓₓ[k] = (1 / (fₛ · N)) · |X[k]|²
   - dengan X[k] adalah Discrete Fourier Transform (DFT/FFT) dari x[n].

4. **Spektrum Satu Sisi (One-Sided PSD):**
   - Untuk sinyal bernilai riil yang ditampilkan pada rentang frekuensi satu sisi 0 ≤ f ≤ fₛ/2, nilai PSD pada frekuensi positif non-DC (dan non-Nyquist) dikalikan 2 agar total daya sinyal tetap terjaga.

### 2.4 Hubungan dengan Total Daya Sinyal
Integral (atau penjumlahan diskrit) PSD di seluruh rentang frekuensi menghasilkan total daya rata-rata sinyal (P), yang nilainya sama dengan autokorelasi pada lag nol Rₓₓ[0]:
- P = ∫₋∞∞ Sₓₓ(f) df = Rₓₓ[0] = E[ |x[n]|² ]

Sedangkan daya sinyal pada pita frekuensi tertentu antara f₁ dan f₂ dihitung dengan mengintegralkan PSD pada batas frekuensi tersebut:
- P[f₁, f₂] = ∫_(f₁)^(f₂) Sₓₓ(f) df

---

## 3. Metodologi dan Implementasi Program

### 3.1 Deskripsi Dataset Sunspot (SILSO V2.0)
Data yang digunakan adalah dataset historis resmi dari **SILSO (*World Data Center, Royal Observatory of Belgium*)** dengan dua resolusi waktu yang seragam dan bebas dari nilai kosong (*missing values*):

| Jenis Dataset | Nama File | Rentang Waktu | Jumlah Sampel (N) | Frekuensi Sampling (fₛ) | Batas Nyquist (fₛ/2) |
| :--- | :--- | :---: | :---: | :---: | :---: |
| Sunspot Tahunan | `SN_y_tot_V2.0.csv` | 1700 – 2025 | 326 | 1,0 sampel/tahun | 0,5 siklus/tahun |
| Sunspot Bulanan | `SN_m_tot_V2.0.csv` | Jan 1749 – Nov 2026 | 3.335 | 12,0 sampel/tahun | 6,0 siklus/tahun |

### 3.2 Tahapan Perhitungan
1. **Prapemrosesan (Penghapusan Komponen DC):** Karena jumlah bintik matahari selalu bernilai ≥ 0, nilai rata-rata sinyal (komponen DC) dikurangi terlebih dahulu: x_proc[n] = x[n] − x̄. Langkah ini mencegah munculnya puncak DC besar di f = 0 yang dapat menutupi spektrum siklus matahari.
2. **Perhitungan Autokorelasi Diskrit:** Menghitung Rₓₓ[m] untuk semua pergeseran lag m = −(N − 1) hingga +(N − 1).
3. **Transformasi Fourier (Teorema Wiener–Khinchin Diskrit):** Menyusun Rₓₓ[m] agar lag m = 0 berada pada indeks 0 dan lag negatif berada di akhir array (pergeseran sirkular), lalu menerapkan FFT dan membaginya dengan fₛ.
4. **Konversi One-Sided PSD:** Mengambil rentang frekuensi 0 ≤ f ≤ fₛ/2 dan mengalikan komponen frekuensi positif non-DC dengan faktor 2.
5. **Verifikasi Matematis:** Membandingkan luas area di bawah kurva PSD (∑ Sₓₓ[k] Δf) terhadap daya domain waktu Rₓₓ[0], membandingkan kurva PSD Wiener–Khinchin terhadap Periodogram, serta menghitung porsi daya pada pita siklus matahari (periode 8–14 tahun atau f ∈ [1/14, 1/8] siklus/tahun).

### 3.3 Potongan Kode Program Python
Program dibuat secara modular pada Python (`PSD_Sunspot_Autokorelasi.ipynb` dan `psd_sunspot.py`) sehingga dapat menerima sembarang sinyal diskrit `x[n]` dan frekuensi sampling `fs`:

```python
import numpy as np

def hitung_autokorelasi(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Menghitung fungsi autokorelasi diskrit (biased) dari sembarang sinyal x[n]."""
    x = np.asarray(x, dtype=np.float64)
    N = len(x)
    r_xx = np.correlate(x, x, mode="full") / N
    lags = np.arange(-(N - 1), N)
    return lags, r_xx

def hitung_psd_autokorelasi(x: np.ndarray, fs: float, remove_mean: bool = True, one_sided: bool = True) -> dict:
    """Menghitung PSD melalui autokorelasi (Teorema Wiener-Khinchin Diskrit)."""
    x = np.asarray(x, dtype=np.float64)
    N = len(x)
    mean_val = float(np.mean(x))
    x_proc = x - mean_val if remove_mean else x.copy()

    # 1. Autokorelasi diskrit R_xx[m] (panjang M = 2N - 1)
    lags, r_xx = hitung_autokorelasi(x_proc)
    M = len(r_xx)

    # 2. Transformasi Fourier dari R_xx[m] dibagi fs
    s_two_sided = np.real(np.fft.fft(np.fft.ifftshift(r_xx))) / fs
    s_two_sided = np.maximum(s_two_sided, 0.0)
    df = fs / M

    # 3. One-sided PSD: frekuensi positif non-DC dikali 2
    if one_sided:
        freqs = np.arange(N) * df
        psd = s_two_sided[:N].copy()
        psd[1:] *= 2.0
    else:
        freqs = np.fft.fftshift(np.fft.fftfreq(M, d=1.0 / fs))
        psd = np.fft.fftshift(s_two_sided)

    return {
        "mean": mean_val,
        "lags": lags,
        "r_xx": r_xx,
        "freqs": freqs,
        "psd": psd,
        "df": df,
        "daya_waktu": float(r_xx[N - 1]),
        "daya_psd": float(np.sum(psd) * df),
    }

def hitung_daya_pita(freqs: np.ndarray, psd: np.ndarray, f1: float, f2: float) -> float:
    """Menghitung daya sinyal pada pita frekuensi tertentu [f1, f2]."""
    mask = (freqs >= f1) & (freqs <= f2)
    return float(np.trapezoid(psd[mask], freqs[mask]))
```

---

## 4. Hasil dan Pembahasan

### 4.1 Contoh Kasus 1: Data Sunspot Tahunan (SILSO 1700–2025)
Hasil eksekusi perhitungan PSD melalui autokorelasi pada 326 data sunspot tahunan (fₛ = 1 sampel/tahun) menunjukkan bahwa sinyal memiliki komponen DC sebesar 78,8963 dan total daya (variansi) sebesar **3.822,3620 SSN²**.

![Analisis PSD via Autokorelasi — Data Sunspot Tahunan (SILSO 1700–2025)](output/psd_sunspot_tahunan.png)

Dari grafik tiga panel di atas dapat diamati hal-hal berikut:
1. **Domain Waktu:** Jumlah sunspot tahunan berosilasi naik-turun secara kuasi-periodik dengan amplitudo puncak yang bervariasi antar siklus.
2. **Fungsi Autokorelasi Rₓₓ[m]:** Puncak maksimum berada di lag m = 0 (Rₓₓ[0] = 3.822,3620), kemudian muncul puncak-puncak sekunder yang berulang secara teratur setiap kelipatan **±11,01 tahun**, menandakan korelasi periodik yang kuat.
3. **Kurva PSD Sₓₓ(f):** Puncak spektral paling dominan terdeteksi tepat pada frekuensi **f₀ = 0,09082 siklus/tahun**, yang bersesuaian dengan periode dominan **T₀ = 1/f₀ = 11,01 tahun** dengan nilai PSD puncak 380.600,63 SSN²/(siklus/tahun).
4. **Daya Pita Siklus Matahari:** Integrasi PSD pada pita 8–14 tahun (f ∈ [0,0714; 0,1250] siklus/tahun) menghasilkan daya sebesar **2.660,80 SSN²**, atau **69,6%** dari total daya sinyal tahunan.
5. **Verifikasi Matematis:** Integral PSD (3.822,3620) sama persis dengan Rₓₓ[0] (selisih 4,55 × 10⁻¹³), dan selisih maksimum terhadap Periodogram hanya 1,16 × 10⁻¹⁰.

### 4.2 Contoh Kasus 2: Data Sunspot Bulanan (SILSO 1749–2026)
Hasil eksekusi pada 3.335 data sunspot bulanan (fₛ = 12 sampel/tahun) menghasilkan komponen DC sebesar 82,1797 dan total daya sebesar **4.560,3509 SSN²**.

![Analisis PSD via Autokorelasi — Data Sunspot Bulanan (SILSO 1749–2026)](output/psd_sunspot_bulanan.png)

Dari hasil analisis data bulanan diperoleh:
1. **Domain Waktu:** Selain gelombang siklus ~11 tahun, terlihat jelas fluktuasi tajam bulan-ke-bulan yang sebelumnya tidak tampak pada data rata-rata tahunan.
2. **Fungsi Autokorelasi Rₓₓ[m]:** Kurva autokorelasi terlihat sangat halus karena resolusi pencuplikan 12 kali lebih rapat, dengan puncak maksimum Rₓₓ[0] = 4.560,3509 dan osilasi berulang setiap **±11,01 tahun**.
3. **Kurva PSD Sₓₓ(f):** Puncak utama kembali muncul tepat pada **f₀ = 0,09082 siklus/tahun** (periode **11,01 tahun**) dengan nilai PSD puncak 309.564,46 SSN²/(siklus/tahun).
4. **Daya Pita Siklus Matahari:** Daya pada pita 8–14 tahun tercatat sebesar **2.823,42 SSN²**, yang menyumbang **61,9%** dari total daya sinyal bulanan.
5. **Verifikasi Matematis:** Integral PSD (4.560,3509) identik dengan Rₓₓ[0] (selisih 0,00), dan selisih maksimum terhadap Periodogram hanya 5,82 × 10⁻¹¹.

### 4.3 Perbandingan Data Sunspot Tahunan vs Bulanan

| Parameter | Sunspot Tahunan (1700–2025) | Sunspot Bulanan (1749–2026) |
| :--- | :---: | :---: |
| Jumlah Sampel (N) | 326 | 3.335 |
| Frekuensi Sampling (fₛ) | 1,0 sampel/tahun | 12,0 sampel/tahun |
| Frekuensi Nyquist (fₛ/2) | 0,50 siklus/tahun | 6,00 siklus/tahun |
| Rata-rata / Komponen DC | 78,8963 | 82,1797 |
| Daya Domain Waktu Rₓₓ[0] | 3.822,3620 | 4.560,3509 |
| Integral PSD (∑ Sₓₓ[k] Δf) | 3.822,3620 | 4.560,3509 |
| Selisih Total Daya | 4,55 × 10⁻¹³ | 0,00 |
| Selisih Maks. vs Periodogram | 1,16 × 10⁻¹⁰ | 5,82 × 10⁻¹¹ |
| Frekuensi Puncak (f₀) | 0,09082 siklus/tahun | 0,09082 siklus/tahun |
| **Periode Dominan (1/f₀)** | **11,01 tahun** | **11,01 tahun** |
| Nilai PSD Puncak | 380.600,63 | 309.564,46 |
| Daya Pita 8–14 Tahun | 2.660,80 (69,6%) | 2.823,42 (61,9%) |

![Perbandingan PSD Sunspot: Tahunan vs Bulanan](output/perbandingan_psd_sunspot.png)

**Analisis Perbandingan:**
- **Konsistensi Siklus Utama:** Pada rentang frekuensi bersama (0 – 0,5 siklus/tahun), kedua spektrum saling tumpang tindih dengan sangat baik dan sama-sama mengidentifikasi puncak siklus matahari (*Schwabe cycle*) tepat di **11,01 tahun**. Terlihat pula komponen frekuensi sangat rendah (~0,01 siklus/tahun atau periode ~80–100 tahun) yang berkaitan dengan modulasi jangka panjang (*Gleissberg cycle*).
- **Pengaruh Frekuensi Sampling (fₛ):** Data bulanan memiliki total daya lebih besar (4.560,35 vs 3.822,36) dan porsi daya di pita 8–14 tahun lebih kecil secara persentase (61,9% vs 69,6%). Hal ini terjadi karena proses perataan tahunan pada data tahunan bekerja sebagai *low-pass filter* yang meredam variasi cepat bulan-ke-bulan, sedangkan data bulanan tetap mempertahankan fluktuasi dan derau frekuensi tinggi pada rentang 0,5 < f ≤ 6,0 siklus/tahun (terlihat jelas pada panel skala logaritmik dB).

---

## 5. Kesimpulan

1. Program Python untuk menghitung **Power Spectral Density (PSD)** dari sembarang sinyal diskrit melalui **autokorelasi (Teorema Wiener–Khinchin Diskrit)** telah berhasil dirancang dan diimplementasikan.
2. Hasil pengujian pada data sunspot tahunan dan bulanan membuktikan validitas matematis program secara eksak: kurva PSD via autokorelasi ekuivalen dengan Periodogram (galat ~10⁻¹⁰) dan memenuhi kekekalan total daya ∫ Sₓₓ(f) df = Rₓₓ[0] hingga presisi mesin.
3. Secara fisis, metode PSD via autokorelasi berhasil mendeteksi komponen frekuensi paling dominan pada aktivitas bintik matahari di **f₀ = 0,09082 siklus/tahun** atau periode **11,01 tahun**, yang bersesuaian dengan siklus matahari (*Schwabe cycle*) serta menyumbang **69,6%** (data tahunan) dan **61,9%** (data bulanan) dari total daya sinyal.
4. Penggunaan frekuensi sampling yang lebih tinggi pada data bulanan (fₛ = 12 sampel/tahun) memperluas batas Nyquist hingga 6,0 siklus/tahun sehingga mampu menampilkan karakteristik derau dan fluktuasi jangka pendek yang tidak terlihat pada data tahunan.

---

## Daftar Pustaka

1. Modul Mata Kuliah Digital Signal Processing: *Power Spectral Density (PSD)*, Universitas Padjadjaran.
2. SILSO World Data Center. *The International Sunspot Number (Version 2.0) — Yearly Mean (`SN_y_tot_V2.0.csv`) and Monthly Mean (`SN_m_tot_V2.0.csv`)*. Royal Observatory of Belgium, Brussels. https://www.sidc.be/SILSO/datafiles
