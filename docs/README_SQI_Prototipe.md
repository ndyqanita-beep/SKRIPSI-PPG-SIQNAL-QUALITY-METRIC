# IMPLEMENTASI SISTEM ANALISIS SQI (SIGNAL QUALITY INDEX) PPG

## DENGAN ARSITEKTUR PROTOTIPE FINAL (ESP32-S3 + MAX30102 + SSD1306 OLED)

Dokumen ini menjelaskan implementasi mandiri (*standalone*) sistem analisis kualitas sinyal PPG (**Signal Quality Index / SQI**) yang diadaptasi dari `sketches/SQI_Analysis_PPG/` ke dalam arsitektur perangkat keras dan rantai akuisisi **Prototipe Final**.

Sistem ini dibuat sebagai **sistem tersendiri** (tidak menimpa atau mencemari firmware utama yang ada) pada direktori:

```text
sketches/SQI_Prototipe_Final/SQI_Prototipe_Final.ino
```

---

## 1. Perbandingan Arsitektur: Lama vs Prototipe Final

| Parameter / Fitur             | Sistem Lama (`SQI_Analysis_PPG.ino`)           | Sistem Prototipe Final (`SQI_Prototipe_Final.ino`)                                                                                                                         |
| :---------------------------- | :----------------------------------------------- | :--------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| **Metode Akuisisi**     | Polling I2C langsung 50 Hz pada loop/while       | **Hardware ISR 400 Hz** (GPIO 4 `FALLING`, FIFO A_FULL batch 24 sampel)                                                                                              |
| **Antialiasing Filter** | Tidak ada di akuisisi fisik                      | **2nd-order Butterworth LPF** ($F_c = 10\text{ Hz}$ @ 400 Hz)                                                                                                        |
| **Desimasi**            | Tidak ada                                        | **Desimasi 8x** ($400 / 8 = 50.0\text{ Hz}$) menghasilkan sinyal presisi bebas jitter                                                                                |
| **Deteksi Jari**        | Tidak ada (hanya delay 3 detik statis)           | **Schmitt Trigger Adaptif** (ON $\ge 72\text{k}$, OFF $< 50\text{k}$, Debounce 50 ms)                                                                              |
| **Mode Low Power**      | Tidak ada (sistem aktif terus menerus)           | **Low Power Standby Otomatis** (OLED OFF total, Sensor LED 4, Auto-Wakeup)                                                                                             |
| **Manajemen Memori**    | Mengharuskan OPI PSRAM (berhenti jika tidak ada) | **Smart Allocation** (PSRAM diprioritaskan, otomatis fallback ke internal SRAM)                                                                                        |
| **Tampilan Layar OLED** | Teks statis sederhana (BPM saja)                 | **UI Komprehensif Real-time** (Progress bar, waktu, status sinyal, hasil SQM lengkap)                                                                                  |
| **Kontrol Sesi**        | Program berhenti permanen setelah 1 kali rekam   | **Siklus Sesi Otomatis** (Rekam $\rightarrow$ Kunci Hasil $\rightarrow$ Cabut Jari $\rightarrow$ Standby $\rightarrow$ Tempel Lagi $\rightarrow$ Rekam Baru) |

---

## 2. Rantai Akuisisi & Preprocessing Sinyal (400 Hz $\rightarrow$ 50 Hz)

1. **MAX30102 Configuration**:
   - Sample Rate: **400 Hz**
   - LED Mode: Red + IR (Mode 2)
   - Pulse Width: 411 $\mu\text{s}$ (Resolusi ADC 18-bit)
   - LED Brightness: Level 40 (Aktif)
   - FIFO Config: Batch 24 sampel per event interupsi (~60 ms)
2. **Hardware Interrupt & RAM Buffer**:
   - Pin `GPIO 4` mendeteksi edge `FALLING` dari pin `INT` MAX30102.
   - Timestamp dicatat dengan resolusi mikrodetik via `esp_timer_get_time()`.
   - Data batch dibaca dan disimpan dalam ring buffer RAM (1024 sampel).
3. **LPF & Desimasi 8x**:
   - Sinyal mentah IR difilter oleh IIR Butterworth Low-Pass Filter orde 2 ($F_c = 10\text{ Hz}$).
   - Setiap 8 sampel, diambil 1 sampel untuk membentuk deret waktu 50.0 Hz.
   - **Fase Warm-up (2.0 Detik / 100 Sampel Pertama)**:
     Saat jari pertama kali menyentuh sensor, terjadi lonjakan DC optik awal dan filter IIR memerlukan waktu stabilisasi (*settling time*). Oleh karena itu, 100 sampel pertama pada 50 Hz sengaja dibuang (*discarded*).
     - Pada fase ini Serial Monitor mencetak: `[WARM-UP] Stabilisasi Kontak: X.Xs / 2.0s`.
     - OLED menampilkan: `STABILISASI SINYAL` dengan progress bar warm-up 2.0 detik.
   - **Fase Perekaman Valid (60.0 Detik / 3000 Sampel)**:
     Setelah warm-up 2 detik terpenuhi, sistem langsung mengunci dan menyimpan 3000 sampel terkalibrasi (`rawPPG[0]` s.d. `rawPPG[2999]`) untuk dieksekusi oleh pipeline SQI.
     - Serial Monitor mencetak: `[REKAM SQI] Progres: X.Xs / 60.0s (X%)`.
   - **Perhitungan ISR Counter Hardware**:
     Pencacah event interupsi (`ISRs`) di-reset ke `0` tepat saat jari terdeteksi dan di-reset ulang setiap kali ada sesi pengukuran baru atau saat jari sempat terlepas.

---

## 3. Sistem Mode Hemat Daya (Low Power Standby)

Sistem mengadopsi mekanisme hemat daya teruji dari `Prototype_Final.ino`:

1. **Pemicu Masuk Low Power**:
   - Jika jari terlepas (`IR < 50.000` dengan konfirmasi debounce 20 sampel @ 400 Hz), sistem mendeteksi `fingerPresent = false`.
   - Timer 3 detik (`NO_FINGER_TIMEOUT_MS = 3000`) berjalan. Jika jari tidak dikembalikan dalam 3 detik, fungsi `enterLowPowerMode()` dipanggil.
2. **Kondisi Mode Low Power**:
   - Interupsi hardware GPIO 4 dinonaktifkan (`detachInterrupt`).
   - Layar OLED dimatikan total via `SSD1306_DISPLAYOFF` (konsumsi daya layar mendekati ~0 mA).
   - Sensor MAX30102 diturunkan ke mode siaga: arus LED Red = 0, LED IR = 4 (`LOW_POWER_LED_BRIGHTNESS`).
   - Interupsi internal sensor dinonaktifkan (`REG_INT_ENABLE_1 = 0x00`) dan FIFO dibersihkan.
   - **Kebijakan Log Hening (Zero-Spam)**: Sistem hanya mencetak banner disclaimer informasi satu kali saat memasuki mode low power. Selama berada dalam mode siaga, Serial Monitor sepenuhnya hening (tidak ada logging periodik yang membebani daya atau memenuhi layar).
3. **Pembangun Otomatis (Wakeup)**:
   - Rutinitas `lowPowerService()` memeriksa sensor setiap 150 ms dengan arus sangat rendah.
   - Jika jari ditempelkan kembali (`irVal >= 4640`), 2 sampel konfirmasi (~300 ms) akan memicu fungsi `startActiveSession()`.
   - Layar OLED menyala kembali (`SSD1306_DISPLAYON`), LED sensor kembali ke kecerahan 40, interupsi 400 Hz aktif kembali, ISR counter dimulai ulang dari 0, dan sesi pengukuran dimulai kembali secara otomatis.

---

## 4. Pipeline Analisis SQI (Signal Quality Index)

Setelah 3000 sampel (60 detik @ 50 Hz) terkumpul, sistem mengeksekusi pipeline matematika SQI:

### A. Preprocessing Domain Waktu

1. **Baseline Removal ($0.6\text{ s}$ Moving Mean)**:
   - Menghitung mean lokal jendela 30 sampel ($15$ kiri, $14$ kanan).
   - $v[n] = rawPPG[n] - \text{baseline}[n]$.
2. **Bandpass Filtering ($0.5 - 3.5\text{ Hz}$)**:
   - Sinyal $v[n]$ dilewatkan ke Biquad HPF 0.5 Hz lalu Biquad LPF 3.5 Hz $\rightarrow z[n]$.
3. **Moving Maximum ($0.5\text{ s}$)**:
   - Menghitung envelope amplitudo maksimum absolut dalam rentang 25 sampel.
4. **Normalisasi**:
   - $w[n] = z[n] / \text{movingMax}[n]$.
5. **Deteksi Puncak Sistolik**:
   - Syarat: $w[i] > w[i-1]$ dan $w[i] \ge w[i+1]$ serta $w[i] > 0.5$.
   - Refractory period: $\ge 15$ sampel ($0.3\text{ s}$). Jika ada dua kandidat terlalu dekat, kandidat tertinggi yang dipertahankan.
6. **IBI $\rightarrow$ Heart Rate**:
   - $IBI = (peakIndices[k] - peakIndices[k-1]) / 50.0$.
   - $HR_{raw} = 60.0 / IBI$ (Valid jika $40 - 200\text{ BPM}$).
7. **40-Beat Robust Outlier Handling (Median / MAD)**:
   - Window moving 40 beat.
   - $MAD = \text{median}(|HR_i - \text{median}|)$.
   - $\text{Scaled MAD} = 1.4826 \times MAD$.
   - Outlier jika: $|HR - \text{median}| > 3.0 \times \text{Scaled MAD}$.
8. **40-Beat Moving Mean**:
   - Menghasilkan nilai HR domain waktu yang sangat halus dan tahan derau ($HR_{TD}$).

### B. Analisis Domain Frekuensi (PSD)

1. **Windowing & Hop**:
   - Durasi jendela: $30\text{ s}$ (1500 sampel).
   - Jarak geser (*hop*): $7.5\text{ s}$ (375 sampel).
   - Total frame pada 60 detik: **5 frame** (Frame 1: 0s, Frame 2: 7.5s, Frame 3: 15s, Frame 4: 22.5s, Frame 5: 30s).
2. **Hamming Window & FFT 2048-point**:
   - Jendela Hamming diaplikasikan langsung pada sinyal $v[n]$ bebas baseline (bukan pada $z[n]$).
   - Zero-padding dari 1500 sampel menjadi 2048 titik FFT.
3. **Modified Periodogram PSD**:
   - $PSD(f_k) = \frac{|X[k]|^2}{F_s \sum w[n]^2}$, dengan koreksi *one-sided* faktor 2.
   - Pencarian puncak pada rentang fisiologis $40 - 200\text{ BPM}$ ($0.667 - 3.333\text{ Hz}$).
   - $HR_{PSD} = f_{peak} \times 60$.
4. **Half-Power Bandwidth / FWHM (Lebar Puncak PSD)**:
   - Menentukan titik potong daya 50% di sisi kiri ($f_{left}$) dan sisi kanan ($f_{right}$) melalui interpolasi linier.
   - $\text{Peak Width} = f_{right} - f_{left}$ (dalam satuan Hz dan ekuivalen BPM).

### C. Metrik Kualitas Sinyal (Signal Quality Metrics / SQM)

1. **Self-Consistency (Kesesuaian Antar-Domain)**:
   - Titik tengah jendela PSD diselaraskan dengan interpolasi linier terhadap HR domain waktu.
   - Dinyatakan **AGREE** jika:
     $$
     \Delta HR = |HR_{Time} - HR_{PSD}| \le 10\text{ BPM}
     $$
   - Skor Self-Consistency:
     $$
     SC (\%) = \frac{\text{Jumlah Frame Agree}}{\text{Jumlah Frame Valid}} \times 100\%
     $$
2. **STD-Width (Variasi Lebar Puncak Spektral)**:
   - Standar deviasi sampel ($N-1$) dari lebar puncak PSD antar frame.
   - Mengindikasikan stabilitas ritme denyut jantung dan ada/tidaknya dispersi akibat artefak gerak.

---

## 5. Tampilan Layar OLED SSD1306 (128x64)

Sistem menampilkan 4 status antarmuka visual yang intuitif:

### 1. Status Menunggu Jari (`SESSION_WAIT_FINGER`)

```text
+------------------------------------+
|        SQI PPG MONITOR             |  <- Header Putih
|------------------------------------|
|           TEMPELKAN JARI           |  <- Instruksi Pengguna
| Sensor Siaga 400Hz                 |  <- Status Rata Kiri
| Standby in: 3s                     |  <- Hitung Mundur Sleep (Rata Kiri)
+------------------------------------+
```

### 2. Status Akuisisi (`SESSION_ACQUIRING`)

**A. Fase 1: Stabilisasi Kontak (Warm-up 2.0 Detik)**

```text
+------------------------------------+
|       STABILISASI SINYAL           |  <- Header Putih
|------------------------------------|
| Warm-up: 1.2 / 2.0 s               |  <- Countdown Warm-up
| [========                      ]   |  <- Progress Bar Stabilisasi
| Raw IR: 162450                     |  <- Sinyal Optik
| Menstabilkan kontak..              |
+------------------------------------+
```

**B. Fase 2: Perekaman 60 Detik (Data Valid SQI)**

```text
+------------------------------------+
|       AKUISISI SQI (60s)           |  <- Header Putih
|------------------------------------|
| Waktu: 28.5 / 60.0 s               |  <- Waktu Akuisisi (Tanpa %)
| [==========                    ]   |  <- Progress Bar 60 Detik
| Raw IR: 165720                     |  <- Sinyal Optik
| Tetap tempelkan jari               |
+------------------------------------+
```

### 3. Status Komputasi (`SESSION_ANALYZING`)

```text
+------------------------------------+
|         MENGANALISIS...            |  <- Header
|------------------------------------|
|        EKSEKUSI PIPELINE           |
|        Time-Domain & PSD           |
|         Harap Tunggu...            |
+------------------------------------+
```

### 4. Status Hasil Akhir Terkunci (`SESSION_RESULT_LOCKED`)

```text
+------------------------------------+
|      HASIL SQI PPG (LOCK)          |  <- Header Lock
|------------------------------------|
| HR:  74 BPM       PSD:  73 BPM     |  <- HR Waktu vs Frekuensi
| SC: 100.0% (5/5)                   |  <- Self-Consistency
| STD-W: 2.15 BPM                    |  <- Lebar Puncak PSD
| Sinyal: SANGAT BAIK                |  <- Kesimpulan Kualitas
+------------------------------------+
```

*(Saat jari dicabut, baris terbawah menampilkan `Cabut -> Sleep 3s...` sebelum layar mati dan sistem memasuki mode Low Power).*

---

## 6. Protokol Pengambilan Data via Serial Monitor (115200 Baud — Alur Identik RM4)

Seluruh pengambilan data validasi (sinyal mentah 50 Hz 60 detik, 5 frame SQM, hasil sistem, dan nilai referensi pulse oximeter) dilakukan langsung melalui **Serial Monitor Arduino IDE** (pastikan opsi line ending disetel ke **Newline** atau **Both NL & CR**):

| Perintah                        | Fungsi                                                                                                                                                                                                                                                                         |
| :------------------------------ | :----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `ID,S01`                      | Mengatur Subject ID tanpa re-upload firmware (default: `S01`).                                                                                                                                                                                                               |
| `N`                           | Memulai trial kondisi **Normal** (contoh: `N` atau `N2` untuk ulangan ke-2).                                                                                                                                                                                         |
| `W`                           | Memulai trial kondisi **After walking**.                                                                                                                                                                                                                                 |
| `R`                           | Memulai trial kondisi **After Running**.                                                                                                                                                                                                                                 |
| `REF,hr` atau `REF,hr,kual` | Memasukkan HR pulse oximeter referensi setelah pengukuran 60 detik selesai & jari dicabut (contoh: `REF,78` atau `REF,78,SB`). Gunakan `-1` jika tidak tersedia. Kode kualitas opsional: `SB` (*Sangat Baik*), `CB` (*Cukup Baik*), `KO` (*Kurang Optimal*). |
| `CANCEL`                      | Membatalkan input referensi dan kembali ke mode `STANDBY` (OLED OFF).                                                                                                                                                                                                        |
| `WAKE`                        | Membangunkan sesi pengukuran mandiri (*spot-check* non-trial).                                                                                                                                                                                                               |
| `RESET`                       | Melakukan *software restart* pada mikrokontroler ESP32-S3.                                                                                                                                                                                                                   |
| `HELP`                        | Menampilkan daftar bantuan perintah pada Serial Monitor.                                                                                                                                                                                                                       |

### Urutan Pengambilan Data per Subjek:

1. Ketik `ID,S01` lalu tekan Enter.
2. Ketik kondisi trial (`N`, `W`, atau `R`) lalu tekan Enter $\rightarrow$ OLED menampilkan `Trial: Normal #1 | Tempelkan Jari`.
3. Subjek menempelkan jari selama **62 detik** (2 detik *warm-up* + 60 detik akuisisi) hingga muncul `HASIL SQI PPG (LOCK)`.
4. Subjek mencabut jari selama 3 detik $\rightarrow$ Firmware otomatis mencetak blok `TRIAL_WAVEFORM_CSV_BEGIN` (3000 sampel) & `TRIAL_SQM_CSV_BEGIN` (5 frame), mematikan interupsi sensor ke *Low Power*, dan menampilkan `Ketik REF di PC`.
5. Ketik `REF,78` (sesuai angka pulse oximeter pembanding) $\rightarrow$ Firmware mencetak blok `TRIAL_SUMMARY_CSV ... TRIAL_SUMMARY_CSV_END` dan mematikan OLED (`STANDBY`).
6. Ulangi langkah 2–5 untuk kondisi berikutnya (`W`, `R`) atau subjek berikutnya (`ID,S02`).
7. Setelah selesai, **copy seluruh isi Serial Monitor** dan simpan ke file `serial_log.txt`.

---

## 7. Evaluasi Statistik & Plotting Hasil Sistem (`analyze_sqi.py`)

Skrip [analyze_sqi.py](<file:///c:/Users/LENOVO/Downloads/BISMILLAH%20SKRIPSI/sketches/SQI_Prototipe_Final/analyze_sqi.py>) membaca langsung `serial_log.txt` (identik dengan alur `RM4_vital_sign_val_100Hz/analyze_rm4.py`, termasuk otomatis membersihkan timestamp `HH:MM:SS.mmm ->` jika fitur *Show timestamp* aktif).

### Metrik & Grafik yang Dihasilkan (`sqi_results/`):

- **Akurasi & Error**: `MAE`, `RMSE`, `Mean Bias`, `SD of Error`, `Min/Max Error`, serta `95% Limits of Agreement (Bland-Altman LoA)` untuk:
  1. `HR_TD` (Time-Domain Mean-40) vs Alat Referensi (Pulse Oximeter)
  2. `HR_PSD` (Frequency-Domain PSD Mean) vs Alat Referensi (Pulse Oximeter)
  3. Konsistensi Internal `HR_PSD` vs `HR_TD`
- **Korelasi**: **Pearson Correlation ($r$, $R^2$, *p-value*)** dan **Spearman Rank ($\rho$, *p-value*)**, termasuk plot korelasi metrik kualitas sinyal (`SC %` dan `STD-Width BPM`) terhadap `|Error HR|`.
- **Kesepakatan Kategorikal (Cohen's Kappa)**: **Unweighted Cohen's Kappa ($\kappa$)** serta **Linear & Quadratic Weighted Kappa ($\kappa_w$)** lengkap dengan $P_o$, $P_e$, 95% CI, skala **Landis & Koch (1977)**, dan *Confusion Matrix*:
  1. Klasifikasi Kualitas Sinyal SQI 3-Kelas (`SANGAT BAIK`, `CUKUP BAIK`, `KURANG OPTIMAL`) & Biner (`LAYAK` vs `TIDAK LAYAK`)
  2. Kesepakatan Zona Klinis & Intensitas Fisiologis HR antara Sistem vs Alat Referensi
- **Waveform 60 Detik & Quality Control (QC)**: Plot sinyal 50 Hz (*Filtered IR* + *Baseline-Removed Pulsatile AC*), plot dinamika 5 frame PSD, serta tabel `waveform_qc.csv` (pemeriksaan 3000 sampel, gap waktu, dan *drop* jari).

### Cara Menjalankan Analisis:

```bash
# Membaca otomatis serial_log.txt di folder ini -> output ke folder sqi_results/
python analyze_sqi.py

# Atau menentukan nama file log .txt secara spesifik:
python analyze_sqi.py serial_log.txt --out sqi_results

# Mode demo untuk verifikasi contoh grafik tanpa perangkat keras:
python analyze_sqi.py --demo
```

---

## 8. Ringkasan File

- **Firmware Utama**: [`sketches/SQI_Prototipe_Final/SQI_Prototipe_Final.ino`](<file:///c:/Users/LENOVO/Downloads/BISMILLAH%20SKRIPSI/sketches/SQI_Prototipe_Final/SQI_Prototipe_Final.ino>)
- **Header DSP & Struktur Trial**: [`sketches/SQI_Prototipe_Final/sqi_dsp.h`](<file:///c:/Users/LENOVO/Downloads/BISMILLAH%20SKRIPSI/sketches/SQI_Prototipe_Final/sqi_dsp.h>)
- **Skrip Evaluasi & Plotting**: [`sketches/SQI_Prototipe_Final/analyze_sqi.py`](<file:///c:/Users/LENOVO/Downloads/BISMILLAH%20SKRIPSI/sketches/SQI_Prototipe_Final/analyze_sqi.py>)
- **Dokumentasi**: [`sketches/SQI_Prototipe_Final/README_SQI_Prototipe.md`](<file:///c:/Users/LENOVO/Downloads/BISMILLAH%20SKRIPSI/sketches/SQI_Prototipe_Final/README_SQI_Prototipe.md>)
