"""
Program Perhitungan Power Spectral Density (PSD) melalui Autokorelasi
(Teorema Wiener-Khinchin Diskrit) untuk Sembarang Sinyal
---------------------------------------------------------------------
Contoh Kasus: Data Sunspot Tahunan dan Bulanan (SILSO V2.0)

Mengacu pada formulasi matematis:
1. Autokorelasi diskrit (estimasi biased agar PSD selalu non-negatif):
       R_xx[m] = (1/N) * sum_{n} x[n] * conj(x[n - m])
2. Teorema Wiener-Khinchin Diskrit:
       S_xx(f) = (1/f_s) * sum_{m=-(N-1)}^{N-1} R_xx[m] * exp(-j * 2*pi*f*m / f_s)
3. Hubungan dengan Total Daya Sinyal:
       P = integral S_xx(f) df = R_xx[0] = (1/N) * sum_{n=0}^{N-1} |x[n]|^2
"""

from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt


# =============================================================================
# 1. FUNGSI UMUM PSD VIA AUTOKORELASI (UNTUK SEMBARANG SINYAL DISKRIT x[n])
# =============================================================================

def hitung_autokorelasi(x: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """
    Menghitung fungsi autokorelasi diskrit (biased) dari sembarang sinyal x[n].

    Parameter
    ---------
    x : np.ndarray
        Deret sinyal diskrit 1D dengan panjang N.

    Return
    ------
    lags : np.ndarray
        Indeks lag m dari -(N-1) hingga +(N-1).
    r_xx : np.ndarray
        Nilai autokorelasi diskrit R_xx[m] untuk setiap lag m.
    """
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    # R_xx[m] = (1/N) * sum_n x[n] * x*[n - m]
    r_xx = np.correlate(x, x, mode="full") / n
    lags = np.arange(-(n - 1), n)
    return lags, r_xx


def hitung_psd_autokorelasi(
    x: np.ndarray,
    fs: float,
    remove_mean: bool = True,
    one_sided: bool = True,
    nfft: int | None = None,
) -> dict[str, np.ndarray | float]:
    """
    Menghitung Power Spectral Density (PSD) dari sembarang sinyal diskrit x[n]
    menggunakan Teorema Wiener-Khinchin Diskrit (melalui autokorelasi).

    Parameter
    ---------
    x : np.ndarray
        Sinyal diskrit 1D (panjang N).
    fs : float
        Frekuensi sampling (misal: 1 sampel/tahun atau 12 sampel/tahun).
    remove_mean : bool
        Jika True, komponen DC (rata-rata sinyal) dihilangkan terlebih dahulu.
    one_sided : bool
        Jika True (untuk sinyal riil), mengembalikan spektrum satu sisi 0 <= f <= fs/2
        dengan komponen non-DC (dan non-Nyquist) dikalikan 2 agar total daya terjaga.
    nfft : int | None
        Jumlah titik FFT (>= 2*N - 1). Default: 2*N - 1.

    Return
    ------
    dict berisi lags, r_xx, freqs, psd, df, total_power_time, total_power_psd, x_proc.
    """
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    mean_val = float(np.mean(x))
    x_proc = x - mean_val if remove_mean else x.copy()

    # Langkah 1: Hitung autokorelasi diskrit R_xx[m] untuk m = -(N-1) .. +(N-1)
    lags, r_xx = hitung_autokorelasi(x_proc)

    # Langkah 2: Susun R_xx[m] dalam format circular agar lag m < 0 berada di akhir array
    # sehingga FFT menghitung persis: sum_{m=-(N-1)}^{N-1} R_xx[m] * exp(-j 2*pi k m / M)
    min_len = 2 * n - 1
    m_fft = min_len if nfft is None else max(int(nfft), min_len)

    r_circ = np.zeros(m_fft, dtype=np.float64)
    r_circ[:n] = r_xx[n - 1 :]          # lag m = 0, 1, ..., N-1
    r_circ[m_fft - (n - 1) :] = r_xx[: n - 1]  # lag m = -(N-1), ..., -1

    # Langkah 3: Terapkan Transformasi Fourier (Teorema Wiener-Khinchin) dibagi f_s
    s_two_sided = np.real(np.fft.fft(r_circ)) / fs
    # Jaga dari galat numerik negatif sangat kecil (~ -1e-16)
    s_two_sided = np.maximum(s_two_sided, 0.0)

    df = fs / m_fft

    if one_sided:
        # Spektrum satu sisi untuk sinyal riil: 0 <= f <= fs/2
        n_pos = m_fft // 2 + 1
        freqs = np.arange(n_pos) * df
        psd = s_two_sided[:n_pos].copy()
        if m_fft % 2 == 0:
            # M genap: indeks 0 (DC) dan M/2 (Nyquist) tidak dikali 2
            psd[1:-1] *= 2.0
        else:
            # M ganjil: hanya indeks 0 (DC) yang tidak dikali 2
            psd[1:] *= 2.0
    else:
        freqs = np.fft.fftshift(np.fft.fftfreq(m_fft, d=1.0 / fs))
        psd = np.fft.fftshift(s_two_sided)

    # Verifikasi total daya (Domain Waktu vs Integral PSD)
    total_power_time = float(r_xx[n - 1])  # R_xx[0] = (1/N) * sum |x_proc[n]|^2
    total_power_psd = float(np.sum(psd) * df)

    return {
        "x_proc": x_proc,
        "mean": mean_val,
        "lags": lags,
        "r_xx": r_xx,
        "freqs": freqs,
        "psd": psd,
        "df": df,
        "m_fft": m_fft,
        "total_power_time": total_power_time,
        "total_power_psd": total_power_psd,
    }


def hitung_psd_periodogram(
    x: np.ndarray,
    fs: float,
    remove_mean: bool = True,
    one_sided: bool = True,
    nfft: int | None = None,
) -> tuple[np.ndarray, np.ndarray]:
    """
    Pembanding menggunakan rumus Periodogram: S_hat[k] = (1 / (fs * N)) * |X[k]|^2.
    Menurut Teorema Wiener-Khinchin, hasilnya harus identik dengan PSD via autokorelasi.
    """
    x = np.asarray(x, dtype=np.float64)
    n = len(x)
    x_proc = x - np.mean(x) if remove_mean else x.copy()
    m_fft = (2 * n - 1) if nfft is None else max(int(nfft), 2 * n - 1)

    X = np.fft.fft(x_proc, n=m_fft)
    s_two_sided = (np.abs(X) ** 2) / (fs * n)
    df = fs / m_fft

    if one_sided:
        n_pos = m_fft // 2 + 1
        freqs = np.arange(n_pos) * df
        psd = s_two_sided[:n_pos].copy()
        if m_fft % 2 == 0:
            psd[1:-1] *= 2.0
        else:
            psd[1:] *= 2.0
    else:
        freqs = np.fft.fftshift(np.fft.fftfreq(m_fft, d=1.0 / fs))
        psd = np.fft.fftshift(s_two_sided)

    return freqs, psd


def hitung_daya_pita(freqs: np.ndarray, psd: np.ndarray, f1: float, f2: float) -> float:
    """
    Menghitung daya sinyal pada pita frekuensi tertentu [f1, f2]:
        P_[f1, f2] = integral_{f1}^{f2} S_xx(f) df
    """
    mask = (freqs >= f1) & (freqs <= f2)
    return float(np.trapezoid(psd[mask], freqs[mask]))


# =============================================================================
# 2. PEMUATAN DATASET SUNSPOT RESMI SILSO (TAHUNAN & BULANAN)
# =============================================================================

def muat_sunspot_tahunan(filepath: Path) -> tuple[np.ndarray, np.ndarray]:
    """Memuat SN_y_tot_V2.0.csv -> (tahun, jumlah_sunspot)."""
    data = np.loadtxt(filepath, delimiter=";")
    tahun = data[:, 0]
    ssn = data[:, 1]
    return tahun, ssn


def muat_sunspot_bulanan(filepath: Path) -> tuple[np.ndarray, np.ndarray]:
    """Memuat SN_m_tot_V2.0.csv -> (tahun_desimal, jumlah_sunspot)."""
    data = np.loadtxt(filepath, delimiter=";")
    tahun_desimal = data[:, 2]
    ssn = data[:, 3]
    return tahun_desimal, ssn


# =============================================================================
# 3. ANALISIS, RINGKASAN, DAN VISUALISASI
# =============================================================================

def analisis_kasus(
    nama: str,
    t: np.ndarray,
    x: np.ndarray,
    fs: float,
    output_png: Path,
    max_lag_tahun: float = 50.0,
    f_plot_max: float = 0.5,
) -> dict:
    """Menjalankan analisis lengkap PSD via autokorelasi dan menyimpan plot 3 panel."""
    # Gunakan zero-padding secukupnya agar puncak frekuensi terbaca tajam
    nfft = max(4096, 2 ** int(np.ceil(np.log2(2 * len(x) - 1))))
    res = hitung_psd_autokorelasi(x, fs=fs, remove_mean=True, one_sided=True, nfft=nfft)
    _, psd_per = hitung_psd_periodogram(x, fs=fs, remove_mean=True, one_sided=True, nfft=nfft)

    freqs = res["freqs"]
    psd = res["psd"]
    lags_tahun = res["lags"] / fs
    r_xx = res["r_xx"]

    # Cari puncak dominan (abaikan f = 0)
    idx_peak = int(np.argmax(psd[1:])) + 1
    f_peak = float(freqs[idx_peak])
    t_peak = 1.0 / f_peak
    psd_peak = float(psd[idx_peak])

    # Hitung daya pada pita siklus matahari (periode 8 - 14 tahun => f in [1/14, 1/8] siklus/tahun)
    f_low, f_high = 1.0 / 14.0, 1.0 / 8.0
    p_band = hitung_daya_pita(freqs, psd, f_low, f_high)
    p_band_pct = 100.0 * p_band / res["total_power_psd"]

    # Cek kesetaraan Teorema Wiener-Khinchin vs Periodogram
    max_diff_per = float(np.max(np.abs(psd - psd_per)))

    print(f"\n{'=' * 70}")
    print(f"CONTOH KASUS: {nama}")
    print(f"{'=' * 70}")
    print(f"Rentang waktu          : {t[0]:.2f} s.d. {t[-1]:.2f} ({len(x)} sampel)")
    print(f"Frekuensi sampling fs  : {fs:.1f} sampel/tahun (Nyquist = {fs/2:.2f} siklus/tahun)")
    print(f"Rata-rata (DC) dihapus : {res['mean']:.4f}")
    print(f"R_xx[0] (Daya waktu)   : {res['total_power_time']:.4f}")
    print(f"Integral PSD (Daya)    : {res['total_power_psd']:.4f}")
    print(f"Selisih Daya (|P_t-P_f|): {abs(res['total_power_time'] - res['total_power_psd']):.2e}")
    print(f"Max |PSD_WK - Periodog|: {max_diff_per:.2e}  (bukti ekuivalensi Wiener-Khinchin)")
    print(f"Frekuensi puncak (f0)  : {f_peak:.5f} siklus/tahun")
    print(f"Periode dominan (1/f0) : {t_peak:.2f} tahun  (siklus matahari ~11 tahun)")
    print(f"Nilai PSD puncak       : {psd_peak:.2f} SSN^2 / (siklus/tahun)")
    print(
        f"Daya pita 8-14 tahun   : {p_band:.2f} ({p_band_pct:.1f}% dari total daya sinyal)"
    )

    # Buat visualisasi 3 panel
    fig, axes = plt.subplots(3, 1, figsize=(10.5, 9.5), constrained_layout=True)
    fig.suptitle(f"Analisis PSD via Autokorelasi — {nama}", fontsize=13, fontweight="bold")

    # Panel 1: Domain Waktu
    axes[0].plot(t, x, color="#1f77b4", linewidth=0.9, label="Jumlah Sunspot Asli")
    axes[0].axhline(res["mean"], color="#d62728", linestyle="--", linewidth=1.0,
                    label=f"Rata-rata (DC) = {res['mean']:.2f}")
    axes[0].set_title("1. Sinyal Domain Waktu")
    axes[0].set_xlabel("Tahun")
    axes[0].set_ylabel("Jumlah Sunspot (SSN)")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="upper right")

    # Panel 2: Fungsi Autokorelasi R_xx[m]
    lag_mask = np.abs(lags_tahun) <= max_lag_tahun
    axes[1].plot(lags_tahun[lag_mask], r_xx[lag_mask], color="#2ca02c", linewidth=1.1)
    axes[1].axvline(0, color="gray", linestyle=":", linewidth=0.9)
    axes[1].axvline(t_peak, color="#d62728", linestyle="--", linewidth=0.9, alpha=0.8,
                    label=f"Lag ≈ +{t_peak:.2f} tahun")
    axes[1].axvline(-t_peak, color="#d62728", linestyle="--", linewidth=0.9, alpha=0.8)
    axes[1].set_title(f"2. Fungsi Autokorelasi Diskrit $R_{{xx}}[m]$ (ditampilkan lag ±{int(max_lag_tahun)} tahun)")
    axes[1].set_xlabel("Lag (Tahun)")
    axes[1].set_ylabel("$R_{xx}[m]$ ($\\mathrm{SSN}^2$)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="upper right")

    # Panel 3: Power Spectral Density S_xx(f)
    f_mask = freqs <= f_plot_max
    axes[2].plot(freqs[f_mask], psd[f_mask], color="#9467bd", linewidth=1.3,
                 label="PSD via Autokorelasi (Wiener–Khinchin)")
    axes[2].axvspan(f_low, f_high, color="#ff7f0e", alpha=0.15,
                    label=f"Pita 8–14 tahun ({p_band_pct:.1f}% total daya)")
    axes[2].scatter([f_peak], [psd_peak], color="#d62728", zorder=5)
    axes[2].annotate(
        f"Puncak: f = {f_peak:.4f} siklus/thn\n(Periode = {t_peak:.2f} tahun)",
        xy=(f_peak, psd_peak),
        xytext=(f_peak + 0.06, psd_peak * 0.78),
        arrowprops=dict(arrowstyle="->", color="#d62728", lw=1.2),
        fontsize=9.5,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor="#d62728", alpha=0.9),
    )
    axes[2].set_title(f"3. One-Sided Power Spectral Density $S_{{xx}}(f)$ (0 – {f_plot_max} siklus/tahun)")
    axes[2].set_xlabel("Frekuensi (siklus / tahun)")
    axes[2].set_ylabel("PSD ($\\mathrm{SSN}^2$ / [siklus/tahun])")
    axes[2].grid(True, alpha=0.3)
    axes[2].legend(loc="upper right")

    output_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_png, dpi=150)
    plt.close(fig)

    res["f_peak"] = f_peak
    res["t_peak"] = t_peak
    res["psd_peak"] = psd_peak
    res["p_band_pct"] = p_band_pct
    return res


def buat_plot_perbandingan(res_tahunan: dict, res_bulanan: dict, output_png: Path) -> None:
    """Membuat grafik perbandingan PSD Tahunan vs Bulanan (linear & skala dB)."""
    fig, axes = plt.subplots(2, 1, figsize=(10.5, 7.2), constrained_layout=True)
    fig.suptitle("Perbandingan PSD Sunspot: Tahunan ($f_s=1$/thn) vs Bulanan ($f_s=12$/thn)",
                 fontsize=13, fontweight="bold")

    # Panel atas: Linear (0 - 0.5 siklus/tahun = rentang bersama)
    my = res_tahunan["freqs"] <= 0.5
    mm = res_bulanan["freqs"] <= 0.5
    axes[0].plot(res_tahunan["freqs"][my], res_tahunan["psd"][my],
                 color="#1f77b4", linewidth=1.4, label=f"Tahunan (puncak {res_tahunan['t_peak']:.2f} thn)")
    axes[0].plot(res_bulanan["freqs"][mm], res_bulanan["psd"][mm],
                 color="#d62728", linewidth=1.1, alpha=0.85,
                 label=f"Bulanan (puncak {res_bulanan['t_peak']:.2f} thn)")
    axes[0].set_title("Skala Linear pada Rentang Frekuensi Bersama (0 – 0,5 siklus/tahun)")
    axes[0].set_xlabel("Frekuensi (siklus / tahun)")
    axes[0].set_ylabel("PSD ($\\mathrm{SSN}^2$ / [siklus/tahun])")
    axes[0].grid(True, alpha=0.3)
    axes[0].legend(loc="upper right")

    # Panel bawah: Skala dB hingga Nyquist Bulanan (6 siklus/tahun), abaikan f=0 (DC=0)
    eps = 1e-12
    axes[1].plot(res_tahunan["freqs"][1:], 10 * np.log10(res_tahunan["psd"][1:] + eps),
                 color="#1f77b4", linewidth=1.3, label="Tahunan (Nyquist = 0,5 siklus/thn)")
    axes[1].plot(res_bulanan["freqs"][1:], 10 * np.log10(res_bulanan["psd"][1:] + eps),
                 color="#d62728", linewidth=0.9, alpha=0.8, label="Bulanan (Nyquist = 6,0 siklus/thn)")
    axes[1].set_title("Skala Logaritmik (dB) — Menunjukkan Rentang Frekuensi Tinggi pada Data Bulanan")
    axes[1].set_xlabel("Frekuensi (siklus / tahun)")
    axes[1].set_ylabel("PSD (dB)")
    axes[1].grid(True, alpha=0.3)
    axes[1].legend(loc="upper right")

    output_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_png, dpi=150)
    plt.close(fig)


def main() -> None:
    base_dir = Path(__file__).resolve().parent
    data_dir = base_dir / "data"
    out_dir = base_dir / "output"

    # Kasus 1: Data Sunspot Tahunan
    t_y, x_y = muat_sunspot_tahunan(data_dir / "SN_y_tot_V2.0.csv")
    res_y = analisis_kasus(
        nama="Data Sunspot Tahunan (SILSO 1700–2025)",
        t=t_y,
        x=x_y,
        fs=1.0,
        output_png=out_dir / "psd_sunspot_tahunan.png",
        max_lag_tahun=50.0,
        f_plot_max=0.5,
    )

    # Kasus 2: Data Sunspot Bulanan
    t_m, x_m = muat_sunspot_bulanan(data_dir / "SN_m_tot_V2.0.csv")
    res_m = analisis_kasus(
        nama="Data Sunspot Bulanan (SILSO 1749–2026)",
        t=t_m,
        x=x_m,
        fs=12.0,
        output_png=out_dir / "psd_sunspot_bulanan.png",
        max_lag_tahun=50.0,
        f_plot_max=0.5,
    )

    # Plot Perbandingan Tahunan vs Bulanan
    buat_plot_perbandingan(res_y, res_m, out_dir / "perbandingan_psd_sunspot.png")

    print(f"\nGrafik tersimpan di folder: {out_dir}")


if __name__ == "__main__":
    main()
