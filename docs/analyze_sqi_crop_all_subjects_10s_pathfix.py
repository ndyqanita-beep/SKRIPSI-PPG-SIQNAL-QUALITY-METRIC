#!/usr/bin/env python3
"""
SQI PPG Prototype Final - Offline Validation, Statistical & Plotting Analyzer
=============================================================================
Direferensikan langsung dari alur `RM4_vital_sign_val_100Hz/analyze_rm4.py`
dengan seluruh data (sinyal 60 detik, frame SQM, hasil sistem, dan nilai referensi)
diambil langsung dari log Serial Monitor yang disimpan ke file teks (`serial_log.txt`).

Alur Pengambilan Data (Identik RM4):
  1. Buka Serial Monitor Arduino IDE (115200 baud, Newline / Both NL & CR).
  2. Set ID subjek bila perlu : `ID,S01`
  3. Mulai sesi trial kondisi : `N` (Normal), `W` (After walking), atau `R` (After Running)
  4. Tempelkan jari 62 detik (2s warm-up + 60s rekaman) hingga hasil terkunci di OLED.
  5. Cabut jari selama 3 detik -> Firmware mencetak `TRIAL_WAVEFORM_CSV_BEGIN` & `TRIAL_SQM_CSV_BEGIN`
     lalu meminta input referensi.
  6. Ketik nilai HR pulse oximeter pembanding: `REF,78` (atau `REF,78,SB` dengan label kualitas opsional)
     -> Firmware mencetak `TRIAL_SUMMARY_CSV ... TRIAL_SUMMARY_CSV_END`.
  7. Copy seluruh isi Serial Monitor ke `serial_log.txt`, lalu jalankan:
       python analyze_sqi.py
       python analyze_sqi.py serial_log.txt --out sqi_results
"""

import argparse
import csv
import math
import os
import re
import tempfile
from pathlib import Path
from typing import Dict, List, Optional, Tuple

os.environ.setdefault("MPLCONFIGDIR", os.path.join(tempfile.gettempdir(), "mpl_sqi_cache"))
import matplotlib
matplotlib.use("Agg")
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

# ============================================================
# KONFIGURASI GAYA VISUAL & SPESIFIKASI PARAMETER (REF: RM4)
# ============================================================
CONDITION_ORDER = [
    "Normal",
    "After walking",
    "After Running",
    "Diam",
    "Gerak Ringan",
    "Gerak Berat",
]

# ============================================================
# KONFIGURASI CROP GRAFIK WAVEFORM
# ============================================================
PLOT_SUBJECTS = None  # None = tampilkan semua subject
PLOT_CONDITIONS = None  # None = tampilkan semua kondisi yang tersedia
DISPLAY_SECONDS = 10.0  # tampilkan 0-10 detik pertama pada grafik waveform


CONDITION_SHORT = {
    "Normal": "Norm",
    "After walking": "Walk",
    "After Running": "Run",
    "Diam": "Diam",
    "Gerak Ringan": "G.Rng",
    "Gerak Berat": "G.Brt",
}

CONDITION_STYLE = {
    "Normal": {"marker": "o", "color": "#2980b9", "label": "Normal"},
    "After walking": {"marker": "s", "color": "#e67e22", "label": "After walking"},
    "After Running": {"marker": "^", "color": "#c0392b", "label": "After Running"},
    "Diam": {"marker": "o", "color": "#2980b9", "label": "Diam"},
    "Gerak Ringan": {"marker": "s", "color": "#e67e22", "label": "Gerak Ringan"},
    "Gerak Berat": {"marker": "^", "color": "#c0392b", "label": "Gerak Berat"},
}

FALLBACK_PALETTE = [
    ("#2980b9", "o"),
    ("#e67e22", "s"),
    ("#c0392b", "^"),
    ("#16a085", "D"),
    ("#8e44ad", "P"),
    ("#2c3e50", "v"),
]

PARAM_SPECS = [
    {
        "key": "hr_td",
        "sys_col": "system_hr_td_bpm",
        "ref_col": "ref_hr_bpm",
        "name": "Heart Rate Time-Domain (HR_TD vs Ref)",
        "short": "HR_TD",
        "ref_short": "Ref HR",
        "unit": "BPM",
        "pipeline": "50 Hz (LPF 10 Hz @ 400 Hz + Decimation x8)",
        "method": "Peak Detection + 40-Beat MAD Outlier + Mean-40",
        "color": "#e74c3c",
        "clinical_limit": 5.0,
    },
    {
        "key": "hr_psd",
        "sys_col": "system_hr_psd_bpm",
        "ref_col": "ref_hr_bpm",
        "name": "Heart Rate Frequency-Domain (HR_PSD vs Ref)",
        "short": "HR_PSD",
        "ref_short": "Ref HR",
        "unit": "BPM",
        "pipeline": "50 Hz (30s Window, 7.5s Hop, 5 Frames)",
        "method": "Hamming + 2048-pt FFT Modified Periodogram",
        "color": "#2980b9",
        "clinical_limit": 5.0,
    },
    {
        "key": "hr_domain",
        "sys_col": "system_hr_psd_bpm",
        "ref_col": "system_hr_td_bpm",
        "name": "Internal Cross-Domain Agreement (HR_PSD vs HR_TD)",
        "short": "HR_PSD",
        "ref_short": "HR_TD",
        "unit": "BPM",
        "pipeline": "50 Hz Dual-Domain SQM Verification",
        "method": "Frequency PSD Mean vs Time-Domain Mean-40",
        "color": "#8e44ad",
        "clinical_limit": 10.0,
    },
]

QUALITY_3_CLASSES = ["KURANG OPTIMAL", "CUKUP BAIK", "SANGAT BAIK"]
QUALITY_2_CLASSES = ["TIDAK LAYAK", "LAYAK"]
HR_CLINICAL_3_ZONES = ["Bradikardia (<60)", "Normokardia (60-100)", "Takikardia (>100)"]
HR_PHYSIO_4_ZONES = ["<75 BPM", "75-90 BPM", "90-110 BPM", ">110 BPM"]


# ============================================================
# UTILITAS KONVERSI & KLASIFIKASI KATEGORI
# ============================================================
def safe_float(val) -> float:
    if val is None:
        return math.nan
    if isinstance(val, (int, float)):
        return float(val) if math.isfinite(float(val)) else math.nan
    s = str(val).strip()
    if not s or s.upper() in {"NA", "NAN", "NONE", "NULL", "-", "--"}:
        return math.nan
    try:
        v = float(s)
        return v if math.isfinite(v) else math.nan
    except ValueError:
        return math.nan


def get_condition_style(cond: str, idx: int = 0) -> dict:
    c_clean = str(cond).strip() if cond is not None else "Normal"
    if c_clean in CONDITION_STYLE:
        return CONDITION_STYLE[c_clean]
    for k, st in CONDITION_STYLE.items():
        if k.lower() == c_clean.lower():
            return st
    color, marker = FALLBACK_PALETTE[idx % len(FALLBACK_PALETTE)]
    return {"marker": marker, "color": color, "label": c_clean or "Trial"}


def ordered_conditions(present_values) -> List[str]:
    present = []
    for v in present_values:
        s = str(v).strip()
        if s and s not in present:
            present.append(s)
    ordered = [c for c in CONDITION_ORDER if c in present]
    for c in present:
        if c not in ordered:
            ordered.append(c)
    return ordered


def classify_system_sqi_3(sc_pct: float, std_width_bpm: float, raw_label: str = "") -> str:
    """Sesuai aturan persis di SQI_Prototipe_Final.ino (baris 1420-1427)."""
    norm = normalize_quality_3(raw_label)
    if norm:
        return norm
    if not math.isfinite(sc_pct):
        return ""
    if sc_pct >= 80.0 and (not math.isfinite(std_width_bpm) or std_width_bpm <= 4.0):
        return "SANGAT BAIK"
    if sc_pct >= 60.0:
        return "CUKUP BAIK"
    return "KURANG OPTIMAL"


def normalize_quality_3(label) -> str:
    if label is None:
        return ""
    s = str(label).strip().upper()
    if not s or s in {"NA", "NAN", "NONE", "-"}:
        return ""
    if any(k in s for k in ["SANGAT BAIK", "EXCELLENT", "VERY GOOD", "GOOD", "CLEAN"]) or s == "3":
        if s == "BAIK":
            return "SANGAT BAIK"
        return "SANGAT BAIK"
    if s == "BAIK":
        return "SANGAT BAIK"
    if any(k in s for k in ["CUKUP", "FAIR", "MODERATE", "ACCEPTABLE", "SEDANG"]) or s == "2":
        return "CUKUP BAIK"
    if any(k in s for k in ["KURANG", "BURUK", "BANYAK NOISE", "NOISE", "BAD", "POOR", "UNACCEPTABLE", "REJECT"]) or s in {"0", "1"}:
        return "KURANG OPTIMAL"
    return ""


def normalize_quality_2(label_or_3class: str) -> str:
    if not label_or_3class:
        return ""
    s = str(label_or_3class).strip().upper()
    if s in {"LAYAK", "ACCEPTABLE", "VALID", "PASS"}:
        return "LAYAK"
    if s in {"TIDAK LAYAK", "UNACCEPTABLE", "INVALID", "FAIL"}:
        return "TIDAK LAYAK"
    q3 = normalize_quality_3(s)
    if q3 in {"SANGAT BAIK", "CUKUP BAIK"}:
        return "LAYAK"
    if q3 == "KURANG OPTIMAL":
        return "TIDAK LAYAK"
    return ""


def derive_ref_quality_from_hr_error(sys_hr: float, ref_hr: float) -> Tuple[str, str]:
    """
    Menurunkan kualitas acuan objektif berbasis deviasi terhadap alat referensi (IEC 60601-2-27):
      - |Error| <= 3.0 BPM       -> SANGAT BAIK (LAYAK)
      - 3.0 < |Error| <= 5.0 BPM -> CUKUP BAIK  (LAYAK)
      - |Error| > 5.0 BPM        -> KURANG OPTIMAL (TIDAK LAYAK)
    """
    if not (math.isfinite(sys_hr) and math.isfinite(ref_hr)):
        return "", ""
    err = abs(sys_hr - ref_hr)
    tol_iec = max(5.0, 0.10 * abs(ref_hr))
    if err <= 3.0:
        return "SANGAT BAIK", "LAYAK"
    if err <= 5.0:
        return "CUKUP BAIK", "LAYAK"
    return "KURANG OPTIMAL", ("LAYAK" if err <= tol_iec else "TIDAK LAYAK")


def classify_hr_clinical_zone(hr: float) -> str:
    if not math.isfinite(hr):
        return ""
    if hr < 60.0:
        return "Bradikardia (<60)"
    if hr <= 100.0:
        return "Normokardia (60-100)"
    return "Takikardia (>100)"


def classify_hr_physio_zone(hr: float) -> str:
    if not math.isfinite(hr):
        return ""
    if hr < 75.0:
        return "<75 BPM"
    if hr <= 90.0:
        return "75-90 BPM"
    if hr <= 110.0:
        return "90-110 BPM"
    return ">110 BPM"


# ============================================================
# STATISTIK MURNI: KORELASI (PEARSON & SPEARMAN) & COHEN'S KAPPA
# ============================================================
def student_t_two_tailed_pvalue(t_stat: float, df: int) -> float:
    """Menghitung two-tailed p-value distribusi Student-t secara numerik presisi tinggi tanpa SciPy."""
    if not math.isfinite(t_stat) or df <= 0:
        return math.nan
    t_abs = abs(float(t_stat))
    if t_abs == 0.0:
        return 1.0
    if df > 300:
        # Normal approximation untuk df besar
        return float(math.erfc(t_abs / math.sqrt(2.0)))

    # Integrasi Simpson pada PDF Student-t dari 0 s.d. |t|
    # Transformasi u = t / (1 + t) tidak diperlukan bila t moderat; untuk t sangat besar gunakan batas atas
    if t_abs > 50.0 and df >= 2:
        return 0.0
    n_steps = 2000
    u = np.linspace(0.0, t_abs, n_steps + 1)
    log_c = math.lgamma((df + 1.0) / 2.0) - 0.5 * math.log(df * math.pi) - math.lgamma(df / 2.0)
    pdf = np.exp(log_c - ((df + 1.0) / 2.0) * np.log1p((u * u) / df))
    h = t_abs / n_steps
    integral = (h / 3.0) * (pdf[0] + pdf[-1] + 4.0 * np.sum(pdf[1:-1:2]) + 2.0 * np.sum(pdf[2:-2:2]))
    p = max(0.0, min(1.0, 2.0 * (0.5 - float(integral))))
    return p


def correlation_metrics(x: np.ndarray, y: np.ndarray) -> Dict[str, float]:
    """Menghitung Pearson r, R^2, p-value dan Spearman rho, p-value."""
    mask = np.isfinite(x) & np.isfinite(y)
    xv = x[mask].astype(float)
    yv = y[mask].astype(float)
    n = int(xv.size)
    out = {
        "pearson_r": math.nan,
        "r_squared": math.nan,
        "pearson_p": math.nan,
        "spearman_rho": math.nan,
        "spearman_p": math.nan,
    }
    if n < 2:
        return out

    # Pearson r
    sx = float(np.std(xv, ddof=1))
    sy = float(np.std(yv, ddof=1))
    if sx > 1e-12 and sy > 1e-12:
        r = float(np.corrcoef(xv, yv)[0, 1])
        r = max(-1.0, min(1.0, r))
        out["pearson_r"] = r
        out["r_squared"] = r * r
        if n >= 3:
            if abs(r) >= 1.0 - 1e-15:
                out["pearson_p"] = 0.0
            else:
                t_val = r * math.sqrt((n - 2) / max(1e-15, 1.0 - r * r))
                out["pearson_p"] = student_t_two_tailed_pvalue(t_val, n - 2)

    # Spearman rank rho (average tie handling)
    rx = pd.Series(xv).rank(method="average").to_numpy(float)
    ry = pd.Series(yv).rank(method="average").to_numpy(float)
    srx = float(np.std(rx, ddof=1))
    sry = float(np.std(ry, ddof=1))
    if srx > 1e-12 and sry > 1e-12:
        rho = float(np.corrcoef(rx, ry)[0, 1])
        rho = max(-1.0, min(1.0, rho))
        out["spearman_rho"] = rho
        if n >= 3:
            if abs(rho) >= 1.0 - 1e-15:
                out["spearman_p"] = 0.0
            else:
                t_rho = rho * math.sqrt((n - 2) / max(1e-15, 1.0 - rho * rho))
                out["spearman_p"] = student_t_two_tailed_pvalue(t_rho, n - 2)

    return out


def interpret_kappa(k: float) -> str:
    """Skala interpretasi kesepakatan Landis & Koch (1977)."""
    if not math.isfinite(k):
        return "Undefined (Single-Class / N<2)"
    if k < 0.0:
        return "Poor (<0.00)"
    if k <= 0.20:
        return "Slight (0.00-0.20)"
    if k <= 0.40:
        return "Fair (0.21-0.40)"
    if k <= 0.60:
        return "Moderate (0.41-0.60)"
    if k <= 0.80:
        return "Substantial (0.61-0.80)"
    return "Almost Perfect (0.81-1.00)"


def cohen_kappa_analysis(
    ref_labels: List[str],
    sys_labels: List[str],
    categories: List[str],
) -> Dict:
    """
    Menghitung matriks konfusi serta metrik kesepakatan kategorikal lengkap:
      - Unweighted Cohen's Kappa (kappa)
      - Linear Weighted Kappa (kappa_linear)
      - Quadratic Weighted Kappa (kappa_quadratic)
      - Observed Agreement (Po) & Expected Chance Agreement (Pe)
      - Standard Error (SE) & 95% Confidence Interval
      - Interpretasi Landis & Koch (1977)
    """
    cat_to_idx = {c: i for i, c in enumerate(categories)}
    m = len(categories)
    conf_mat = np.zeros((m, m), dtype=int)

    for r_lbl, s_lbl in zip(ref_labels, sys_labels):
        if r_lbl in cat_to_idx and s_lbl in cat_to_idx:
            conf_mat[cat_to_idx[r_lbl], cat_to_idx[s_lbl]] += 1

    n = int(conf_mat.sum())
    if n == 0:
        return {
            "n": 0,
            "categories": categories,
            "matrix": conf_mat,
            "po": math.nan,
            "pe": math.nan,
            "kappa": math.nan,
            "kappa_linear": math.nan,
            "kappa_quadratic": math.nan,
            "se": math.nan,
            "ci95_low": math.nan,
            "ci95_high": math.nan,
            "interpretation": "No Valid Pairs",
            "note": "",
        }

    p_mat = conf_mat.astype(float) / float(n)
    row_marg = p_mat.sum(axis=1)  # Reference marginals
    col_marg = p_mat.sum(axis=0)  # System marginals

    po = float(np.trace(p_mat))
    pe = float(np.dot(row_marg, col_marg))

    note = ""
    if abs(1.0 - pe) < 1e-12:
        # Kasus semua sampel jatuh di 1 kelas yang sama (Po=1.0, Pe=1.0 -> paradoks prevalensi tunggal)
        kappa = 1.0 if abs(po - 1.0) < 1e-12 else math.nan
        se = 0.0 if math.isfinite(kappa) else math.nan
        note = "Single-class marginal (Po=100%, Pe=100%)"
    else:
        kappa = (po - pe) / (1.0 - pe)
        # Standard error Fleiss, Cohen, & Everitt (1969)
        term1 = 0.0
        for i in range(m):
            term1 += p_mat[i, i] * ((1.0 - pe) - (row_marg[i] + col_marg[i]) * (1.0 - po)) ** 2
        term2 = 0.0
        for i in range(m):
            for j in range(m):
                if i != j:
                    term2 += p_mat[i, j] * ((col_marg[i] + row_marg[j]) * (1.0 - po)) ** 2
        var_num = term1 + term2 - (po * pe - 2.0 * pe + po) ** 2
        denom = float(n) * ((1.0 - pe) ** 4)
        se = math.sqrt(max(0.0, var_num / denom)) if denom > 0 else math.nan

    # Weighted Kappa (Linear & Quadratic) untuk kategori ordinal (m >= 2)
    kappa_lin = kappa
    kappa_quad = kappa
    if m >= 2:
        idx_grid = np.arange(m, dtype=float)
        diff_grid = np.abs(idx_grid[:, None] - idx_grid[None, :])
        w_lin = diff_grid / float(m - 1)
        w_quad = (diff_grid ** 2) / float((m - 1) ** 2)
        exp_mat = np.outer(row_marg, col_marg)

        denom_lin = float(np.sum(w_lin * exp_mat))
        denom_quad = float(np.sum(w_quad * exp_mat))
        if denom_lin > 1e-12:
            kappa_lin = 1.0 - float(np.sum(w_lin * p_mat)) / denom_lin
        elif abs(po - 1.0) < 1e-12:
            kappa_lin = 1.0
        else:
            kappa_lin = math.nan

        if denom_quad > 1e-12:
            kappa_quad = 1.0 - float(np.sum(w_quad * p_mat)) / denom_quad
        elif abs(po - 1.0) < 1e-12:
            kappa_quad = 1.0
        else:
            kappa_quad = math.nan

    ci_low = max(-1.0, kappa - 1.96 * se) if (math.isfinite(kappa) and math.isfinite(se)) else math.nan
    ci_high = min(1.0, kappa + 1.96 * se) if (math.isfinite(kappa) and math.isfinite(se)) else math.nan

    return {
        "n": n,
        "categories": categories,
        "matrix": conf_mat,
        "po": po,
        "pe": pe,
        "kappa": kappa,
        "kappa_linear": kappa_lin,
        "kappa_quadratic": kappa_quad,
        "se": se,
        "ci95_low": ci_low,
        "ci95_high": ci_high,
        "interpretation": interpret_kappa(kappa),
        "note": note,
    }


# ============================================================
# KONSTANTA QUALITY CONTROL SINYAL 50 Hz (60 DETIK = 3000 SAMPEL)
# ============================================================
QC_EXPECTED_SAMPLES = 3000
QC_EXPECTED_DT_S = 0.02
QC_GAP_S = 0.03            # interval > 30 ms dianggap gap sampel
QC_NO_FINGER_IR = 50000.0  # sesuai FINGER_IR_THRESHOLD_OFF pada SQI_Prototipe_Final.ino

# ============================================================
# PARSER BLOK LOG SERIAL MONITOR (ALUR IDENTIK analyze_rm4.py)
# ============================================================
ANSI_TS_PREFIX = re.compile(
    r"^\s*(?:\[\d{4}-\d{2}-\d{2}[ T]\d{2}:\d{2}:\d{2}(?:\.\d+)?\]|\d{2}:\d{2}:\d{2}(?:\.\d+)?)\s*(?:->)?\s*"
)


def clean_serial_lines(text: str) -> List[str]:
    lines = []
    for raw in text.splitlines():
        s = ANSI_TS_PREFIX.sub("", raw).strip("\r")
        lines.append(s)
    return lines


def parse_blocks(text: str) -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """
    Mengekstrak blok CSV terstruktur dari `serial_log.txt` (identik dengan `analyze_rm4.py`):
      1) `TRIAL_WAVEFORM_CSV_BEGIN ... TRIAL_WAVEFORM_CSV_END` (3000 sampel @ 50 Hz)
      2) `TRIAL_SQM_CSV_BEGIN ... TRIAL_SQM_CSV_END` (5 frame PSD vs Time-Domain)
      3) `TRIAL_SUMMARY_CSV ... TRIAL_SUMMARY_CSV_END` (Hasil Sistem + Referensi Oximeter)

    Serta mendukung fallback pembacaan blok teks laporan akademik apabila
    pengguna menyimpan log sebelum mengetik `REF,...`.
    """
    lines = clean_serial_lines(text)
    cleaned_text = "\n".join(lines)

    wave_pattern = re.compile(
        r"TRIAL_WAVEFORM_CSV_BEGIN\s*\n(.*?)\nTRIAL_WAVEFORM_CSV_END",
        re.DOTALL,
    )
    sqm_pattern = re.compile(
        r"TRIAL_SQM_CSV_BEGIN\s*\n(.*?)\nTRIAL_SQM_CSV_END",
        re.DOTALL,
    )
    sum_pattern = re.compile(
        r"TRIAL_SUMMARY_CSV\s*\n(.*?)\nTRIAL_SUMMARY_CSV_END",
        re.DOTALL,
    )

    waveform_rows = []
    frame_rows = []
    summary_rows = []

    # 1. Parse Waveform 50 Hz (60 detik = 3000 sampel)
    for block in wave_pattern.findall(cleaned_text):
        for row in csv.DictReader(block.strip().splitlines()):
            if not row:
                continue
            try:
                s_idx_val = int(float(row["sample_index"]))
                t_val = safe_float(row.get("time_s"))
                if not math.isfinite(t_val):
                    ts_us = safe_float(row.get("timestamp_us"))
                    t_val = (ts_us / 1e6) if math.isfinite(ts_us) else (s_idx_val / 50.0)
                waveform_rows.append({
                    "subject_id": str(row["subject_id"]).strip(),
                    "condition": str(row["condition"]).strip(),
                    "trial": int(float(row["trial"])),
                    "sample_index": s_idx_val,
                    "time_s": float(t_val),
                    "filtered_ir": float(row["filtered_ir"]),
                })
            except (KeyError, ValueError):
                continue

    # 2. Parse SQM 5-Frame Dynamics
    for block in sqm_pattern.findall(cleaned_text):
        for row in csv.DictReader(block.strip().splitlines()):
            if not row:
                continue
            try:
                frame_rows.append({
                    "subject_id": str(row["subject_id"]).strip(),
                    "condition": str(row["condition"]).strip(),
                    "trial": int(float(row["trial"])),
                    "frame": int(float(row["frame"])),
                    "start_s": safe_float(row.get("start_s")),
                    "hr_psd_bpm": safe_float(row.get("hr_psd_bpm")),
                    "hr_time_bpm": safe_float(row.get("hr_time_bpm")),
                    "diff_bpm": safe_float(row.get("diff_bpm")),
                    "agree": int(float(row.get("agree", 0))),
                    "width_hz": safe_float(row.get("width_hz")),
                    "width_bpm": safe_float(row.get("width_bpm")),
                })
            except (KeyError, ValueError):
                continue

    # 3. Parse Trial Summary + Reference
    for block in sum_pattern.findall(cleaned_text):
        for row in csv.DictReader(block.strip().splitlines()):
            if row:
                summary_rows.append(normalize_input_row(row, len(summary_rows) + 1))

    # Fallback: jika `TRIAL_SUMMARY_CSV` belum ada (mis. log disimpan sebelum input REF),
    # ekstrak dari blok teks `RINGKASAN METRIK KUALITAS SINYAL`
    if not summary_rows:
        fb_sum, fb_frames = _parse_human_readable_fallback(lines)
        summary_rows.extend(fb_sum)
        if not frame_rows and fb_frames:
            frame_rows.extend(fb_frames)

    wave_df = pd.DataFrame(waveform_rows)
    sum_df = pd.DataFrame(summary_rows)
    frm_df = pd.DataFrame(frame_rows)

    if not sum_df.empty:
        sum_df = sum_df.drop_duplicates(subset=["subject_id", "condition", "trial"], keep="last").reset_index(drop=True)
        sum_df["session_idx"] = np.arange(1, len(sum_df) + 1, dtype=int)

    if not frm_df.empty:
        frm_df = frm_df.drop_duplicates(subset=["subject_id", "condition", "trial", "frame"], keep="last").reset_index(drop=True)
        if not sum_df.empty:
            key_to_idx = {
                (str(r["subject_id"]).strip(), str(r["condition"]).strip(), int(r["trial"])): int(r["session_idx"])
                for _, r in sum_df.iterrows()
            }
            frm_df["session_idx"] = [
                key_to_idx.get((str(r["subject_id"]).strip(), str(r["condition"]).strip(), int(r["trial"])), i + 1)
                for i, (_, r) in enumerate(frm_df.iterrows())
            ]
        elif "session_idx" not in frm_df.columns:
            frm_df["session_idx"] = 1

    if not wave_df.empty:
        wave_df = wave_df.drop_duplicates(subset=["subject_id", "condition", "trial", "sample_index"], keep="last").reset_index(drop=True)

    return wave_df, sum_df, frm_df


def _parse_human_readable_fallback(lines: List[str]) -> Tuple[List[dict], List[dict]]:
    """Fallback pembaca laporan teks apabila `TRIAL_SUMMARY_CSV` belum tercetak."""
    summary_records = []
    frame_records = []

    pending_meta = {"subject_id": "S01", "condition": "Normal", "trial": 1}
    current_beats = math.nan
    current_frames = []
    in_frame_table = False

    trial_start_re = re.compile(
        r"SQI TRIAL START\s*\|\s*SUBJECT=([^|]+)\|\s*CONDITION=([^|]+)\|\s*TRIAL=(\d+)",
        re.IGNORECASE,
    )
    frame_row_re = re.compile(
        r"^\s*(\d+)\s*\|\s*([0-9.]+)\s*\|\s*(NaN|[0-9.]+)\s*\|\s*(NaN|[0-9.]+)\s*\|\s*"
        r"(NaN|[0-9.]+)\s*\|\s*(AGREE[^|]*|NOT AGREE[^|]*)\|\s*(NaN|[0-9.]+)\s*\|\s*(NaN|[0-9.]+)",
        re.IGNORECASE,
    )

    i = 0
    n_lines = len(lines)
    while i < n_lines:
        ln = lines[i].strip()
        m_start = trial_start_re.search(ln)
        if m_start:
            pending_meta["subject_id"] = m_start.group(1).strip()
            pending_meta["condition"] = m_start.group(2).strip()
            pending_meta["trial"] = int(m_start.group(3))

        m_beat = re.search(r"Total Detak Terdet\s*:\s*(\d+)", ln, re.IGNORECASE)
        if m_beat:
            current_beats = int(m_beat.group(1))

        if "TABEL HASIL FRAME-BY-FRAME SQM" in ln.upper():
            in_frame_table = True
            current_frames = []
            i += 1
            continue

        if in_frame_table:
            if ln.startswith("===") or "RINGKASAN METRIK KUALITAS SINYAL" in ln.upper():
                in_frame_table = False
            else:
                mf = frame_row_re.match(ln)
                if mf:
                    current_frames.append({
                        "frame": int(mf.group(1)),
                        "start_s": safe_float(mf.group(2)),
                        "hr_psd_bpm": safe_float(mf.group(3)),
                        "hr_time_bpm": safe_float(mf.group(4)),
                        "diff_bpm": safe_float(mf.group(5)),
                        "agree": 1 if "AGREE" in mf.group(6).upper() and "NOT" not in mf.group(6).upper() else 0,
                        "width_hz": safe_float(mf.group(7)),
                        "width_bpm": safe_float(mf.group(8)),
                    })

        if "RINGKASAN METRIK KUALITAS SINYAL" in ln.upper():
            hr_td = math.nan
            hr_psd = math.nan
            sc_pct = math.nan
            agree_f = math.nan
            valid_f = math.nan
            std_w_bpm = math.nan
            std_w_hz = math.nan
            raw_qual = ""

            j = i + 1
            while j < min(n_lines, i + 25):
                sub_ln = lines[j].strip()
                if j > i + 2 and sub_ln.startswith("==="):
                    break
                m1 = re.search(r"HR Utama.*?:\s*(NaN|[0-9.]+)", sub_ln, re.IGNORECASE)
                if m1:
                    hr_td = safe_float(m1.group(1))
                m2 = re.search(r"HR Pembanding.*?:\s*(NaN|[0-9.]+)", sub_ln, re.IGNORECASE)
                if m2:
                    hr_psd = safe_float(m2.group(1))
                m3 = re.search(r"Self-Consistency.*?:\s*(NaN|[0-9.]+)\s*%?\s*(?:\((\d+)\s*/\s*(\d+))?", sub_ln, re.IGNORECASE)
                if m3:
                    sc_pct = safe_float(m3.group(1))
                    if m3.group(2) and m3.group(3):
                        agree_f = int(m3.group(2))
                        valid_f = int(m3.group(3))
                m4 = re.search(r"STD-Width.*?:\s*(NaN|[0-9.]+)\s*BPM(?:\s*\(\s*(NaN|[0-9.]+)\s*Hz\))?", sub_ln, re.IGNORECASE)
                if m4:
                    std_w_bpm = safe_float(m4.group(1))
                    if m4.group(2):
                        std_w_hz = safe_float(m4.group(2))
                m5 = re.search(r"Kesimpulan Kualitas Sinyal\s*:\s*(.+)$", sub_ln, re.IGNORECASE)
                if m5:
                    raw_qual = m5.group(1).strip()
                j += 1

            session_idx = len(summary_records) + 1
            subj = pending_meta["subject_id"] or f"S{session_idx:02d}"
            cond = pending_meta["condition"] or "Normal"
            tr_no = int(pending_meta["trial"])

            summary_records.append({
                "session_idx": session_idx,
                "subject_id": subj,
                "condition": cond,
                "trial": tr_no,
                "system_hr_td_bpm": hr_td,
                "system_hr_psd_bpm": hr_psd,
                "ref_hr_bpm": math.nan,
                "sc_pct": sc_pct,
                "agree_frames": agree_f,
                "valid_frames": valid_f,
                "std_width_bpm": std_w_bpm,
                "std_width_hz": std_w_hz,
                "beat_count": current_beats,
                "system_quality": classify_system_sqi_3(sc_pct, std_w_bpm, raw_qual),
                "ref_quality": "",
                "samples_50hz": 3000,
            })

            for fr in current_frames:
                fr_copy = dict(fr)
                fr_copy["session_idx"] = session_idx
                fr_copy["subject_id"] = subj
                fr_copy["condition"] = cond
                fr_copy["trial"] = tr_no
                frame_records.append(fr_copy)

            current_beats = math.nan
            current_frames = []
            i = j
            continue

        i += 1

    return summary_records, frame_records


def normalize_input_row(row: dict, idx: int) -> dict:
    """Membaca baris CSV `TRIAL_SUMMARY_CSV` maupun CSV eksternal secara konsisten."""
    lower_map = {str(k).strip().lower(): v for k, v in row.items() if k is not None}

    def pick(*keys):
        for k in keys:
            if k in lower_map and str(lower_map[k]).strip() != "":
                return lower_map[k]
        return None

    s_idx = safe_float(pick("session_idx", "no", "id_sesi"))
    session_idx = int(s_idx) if math.isfinite(s_idx) else idx
    subj = str(pick("subject_id", "subject", "subjek", "id") or f"S{session_idx:02d}").strip()
    cond = str(pick("condition", "kondisi", "state", "activity") or "Normal").strip()
    tr_raw = safe_float(pick("trial", "percobaan", "ulang"))
    trial = int(tr_raw) if math.isfinite(tr_raw) else 1

    hr_td = safe_float(pick("system_hr_td_bpm", "system_hr_bpm", "hr_td_bpm", "hr_td", "sys_hr_td", "hr_time", "system_hr"))
    hr_psd = safe_float(pick("system_hr_psd_bpm", "hr_psd_bpm", "hr_psd", "sys_hr_psd", "psd_hr"))
    ref_hr = safe_float(pick("ref_hr_bpm", "ref_hr", "reference_hr", "oximeter_hr", "hr_ref", "ref"))
    sc_pct = safe_float(pick("sc_pct", "self_consistency", "sc", "self_consistency_pct"))
    agree_f = safe_float(pick("agree_frames", "agree"))
    valid_f = safe_float(pick("valid_frames", "frames"))
    std_w_bpm = safe_float(pick("std_width_bpm", "std_w_bpm", "std_width", "std_w"))
    std_w_hz = safe_float(pick("std_width_hz", "std_w_hz"))
    beats = safe_float(pick("beat_count", "beats", "robust_beats", "total_beats"))
    samp50 = safe_float(pick("samples_50hz", "n_samples"))

    sys_q_raw = str(pick("system_quality", "sys_quality", "sqi_label", "kualitas_sistem") or "").strip()
    ref_q_raw = str(pick("ref_quality", "reference_quality", "ground_truth_quality", "kualitas_ref") or "").strip()
    if ref_q_raw.upper() in {"NA", "NAN", "NONE", "-1"}:
        ref_q_raw = ""

    return {
        "session_idx": session_idx,
        "subject_id": subj,
        "condition": cond,
        "trial": trial,
        "system_hr_td_bpm": hr_td,
        "system_hr_psd_bpm": hr_psd,
        "ref_hr_bpm": ref_hr,
        "sc_pct": sc_pct,
        "agree_frames": int(agree_f) if math.isfinite(agree_f) else math.nan,
        "valid_frames": int(valid_f) if math.isfinite(valid_f) else math.nan,
        "std_width_bpm": std_w_bpm,
        "std_width_hz": std_w_hz,
        "beat_count": int(beats) if math.isfinite(beats) else math.nan,
        "system_quality": classify_system_sqi_3(sc_pct, std_w_bpm, sys_q_raw),
        "ref_quality": ref_q_raw,
        "samples_50hz": int(samp50) if math.isfinite(samp50) else 3000,
    }


def load_csv_trials(csv_path: Path) -> pd.DataFrame:
    rows = []
    with csv_path.open("r", encoding="utf-8-sig", errors="replace") as f:
        reader = csv.DictReader(line for line in f if not line.lstrip().startswith("#"))
        for idx, row in enumerate(reader, start=1):
            if not row:
                continue
            rows.append(normalize_input_row(row, idx))
    return pd.DataFrame(rows)


# ============================================================
# PERHITUNGAN ERROR, TABEL RINGKASAN & ANALISIS KAPPA
# ============================================================
def sort_trials_df(df: pd.DataFrame) -> pd.DataFrame:
    if df.empty:
        return df
    out = df.copy()
    conds = ordered_conditions(out["condition"].tolist())
    cond_map = {c: i for i, c in enumerate(conds)}
    out["_cond_order"] = out["condition"].map(lambda c: cond_map.get(str(c).strip(), 99))
    out = out.sort_values(["_cond_order", "subject_id", "trial", "session_idx"]).drop(columns=["_cond_order"]).reset_index(drop=True)
    return out


def enrich_summary_columns(df: pd.DataFrame) -> pd.DataFrame:
    out = df.copy()

    # Pastikan klasifikasi kualitas sistem terisi
    sys_q3 = []
    sys_q2 = []
    ref_q3 = []
    ref_q2 = []
    ref_q_source = []

    for _, r in out.iterrows():
        sc = safe_float(r.get("sc_pct"))
        stdw = safe_float(r.get("std_width_bpm"))
        sq3 = classify_system_sqi_3(sc, stdw, str(r.get("system_quality", "")))
        sq2 = normalize_quality_2(sq3)
        sys_q3.append(sq3)
        sys_q2.append(sq2)

        raw_rq = str(r.get("ref_quality", "")).strip()
        rq3_explicit = normalize_quality_3(raw_rq)
        rq2_explicit = normalize_quality_2(raw_rq)
        if rq3_explicit or rq2_explicit:
            ref_q3.append(rq3_explicit)
            ref_q2.append(rq2_explicit or normalize_quality_2(rq3_explicit))
            ref_q_source.append("Explicit Label")
        else:
            dq3, dq2 = derive_ref_quality_from_hr_error(
                safe_float(r.get("system_hr_td_bpm")),
                safe_float(r.get("ref_hr_bpm")),
            )
            ref_q3.append(dq3)
            ref_q2.append(dq2)
            ref_q_source.append("Derived (IEC HR Error)" if dq3 else "")

    out["system_quality_3"] = sys_q3
    out["system_quality_binary"] = sys_q2
    out["ref_quality_3"] = ref_q3
    out["ref_quality_binary"] = ref_q2
    out["ref_quality_source"] = ref_q_source

    # Zona HR untuk analisis Cohen's Kappa
    out["hr_td_zone_clinical"] = out["system_hr_td_bpm"].map(lambda v: classify_hr_clinical_zone(safe_float(v)))
    out["hr_psd_zone_clinical"] = out["system_hr_psd_bpm"].map(lambda v: classify_hr_clinical_zone(safe_float(v)))
    out["ref_hr_zone_clinical"] = out["ref_hr_bpm"].map(lambda v: classify_hr_clinical_zone(safe_float(v)))

    out["hr_td_zone_physio"] = out["system_hr_td_bpm"].map(lambda v: classify_hr_physio_zone(safe_float(v)))
    out["hr_psd_zone_physio"] = out["system_hr_psd_bpm"].map(lambda v: classify_hr_physio_zone(safe_float(v)))
    out["ref_hr_zone_physio"] = out["ref_hr_bpm"].map(lambda v: classify_hr_physio_zone(safe_float(v)))

    # Kolom Signed Error & Absolute Error untuk tiap spesifikasi
    for spec in PARAM_SPECS:
        key = spec["key"]
        s_col = spec["sys_col"]
        r_col = spec["ref_col"]
        if s_col in out.columns and r_col in out.columns:
            sv = pd.to_numeric(out[s_col], errors="coerce")
            rv = pd.to_numeric(out[r_col], errors="coerce")
            out[f"{key}_signed_error"] = sv - rv
            out[f"{key}_abs_error"] = (sv - rv).abs()

    return out


def metric_summary(df: pd.DataFrame, spec: dict) -> dict:
    s_col = spec["sys_col"]
    r_col = spec["ref_col"]
    key = spec["key"]

    empty_res = {
        "n": 0,
        "system_mean": math.nan,
        "system_sd": math.nan,
        "ref_mean": math.nan,
        "ref_sd": math.nan,
        "MAE": math.nan,
        "RMSE": math.nan,
        "sd_error": math.nan,
        "bias": math.nan,
        "min_abs_error": math.nan,
        "max_abs_error": math.nan,
        "loa_lower": math.nan,
        "loa_upper": math.nan,
        "pearson_r": math.nan,
        "r_squared": math.nan,
        "pearson_p": math.nan,
        "spearman_rho": math.nan,
        "spearman_p": math.nan,
        "kappa_zone_physio": math.nan,
        "kappa_zone_physio_quad": math.nan,
        "kappa_zone_clinical": math.nan,
    }

    if df.empty or s_col not in df.columns or r_col not in df.columns:
        return empty_res

    s = pd.to_numeric(df[s_col], errors="coerce")
    r = pd.to_numeric(df[r_col], errors="coerce")
    valid = s.notna() & r.notna()
    n = int(valid.sum())
    if n == 0:
        if s.notna().any():
            empty_res["system_mean"] = float(s.mean())
            empty_res["system_sd"] = float(s.std(ddof=1)) if s.notna().sum() > 1 else 0.0
        return empty_res

    sv = s[valid].to_numpy(dtype=float)
    rv = r[valid].to_numpy(dtype=float)
    sev = sv - rv
    aev = np.abs(sev)

    mae = float(np.mean(aev))
    rmse = float(np.sqrt(np.mean(np.square(sev))))
    bias = float(np.mean(sev))
    sd_err = float(np.std(sev, ddof=1)) if n > 1 else 0.0
    loa_lower = bias - 1.96 * sd_err if n > 1 else math.nan
    loa_upper = bias + 1.96 * sd_err if n > 1 else math.nan

    corr = correlation_metrics(rv, sv)

    # Cohen's Kappa pada zona HR antara pasangan yang dibandingkan
    sys_z_clin = [classify_hr_clinical_zone(v) for v in sv]
    ref_z_clin = [classify_hr_clinical_zone(v) for v in rv]
    k_clin = cohen_kappa_analysis(ref_z_clin, sys_z_clin, HR_CLINICAL_3_ZONES)

    sys_z_phys = [classify_hr_physio_zone(v) for v in sv]
    ref_z_phys = [classify_hr_physio_zone(v) for v in rv]
    k_phys = cohen_kappa_analysis(ref_z_phys, sys_z_phys, HR_PHYSIO_4_ZONES)

    return {
        "n": n,
        "system_mean": float(np.mean(sv)),
        "system_sd": float(np.std(sv, ddof=1)) if n > 1 else 0.0,
        "ref_mean": float(np.mean(rv)),
        "ref_sd": float(np.std(rv, ddof=1)) if n > 1 else 0.0,
        "MAE": mae,
        "RMSE": rmse,
        "sd_error": sd_err,
        "bias": bias,
        "min_abs_error": float(np.min(aev)),
        "max_abs_error": float(np.max(aev)),
        "loa_lower": loa_lower,
        "loa_upper": loa_upper,
        "pearson_r": corr["pearson_r"],
        "r_squared": corr["r_squared"],
        "pearson_p": corr["pearson_p"],
        "spearman_rho": corr["spearman_rho"],
        "spearman_p": corr["spearman_p"],
        "kappa_zone_physio": k_phys["kappa"],
        "kappa_zone_physio_quad": k_phys["kappa_quadratic"],
        "kappa_zone_clinical": k_clin["kappa"],
    }


def make_condition_summary(df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    conds = ordered_conditions(df["condition"].tolist())

    for cond in conds:
        grp = df[df["condition"] == cond]
        if grp.empty:
            continue
        row = {
            "condition": cond,
            "trials_total": len(grp),
            "sc_mean_pct": float(pd.to_numeric(grp["sc_pct"], errors="coerce").mean()),
            "std_width_mean_bpm": float(pd.to_numeric(grp["std_width_bpm"], errors="coerce").mean()),
        }
        for spec in PARAM_SPECS:
            k = spec["key"]
            m = metric_summary(grp, spec)
            row[f"{k}_n"] = m["n"]
            row[f"{k}_MAE"] = m["MAE"]
            row[f"{k}_RMSE"] = m["RMSE"]
            row[f"{k}_bias"] = m["bias"]
            row[f"{k}_pearson_r"] = m["pearson_r"]
            row[f"{k}_kappa_physio"] = m["kappa_zone_physio"]
        rows.append(row)

    # Baris ALL (Gabungan seluruh kondisi)
    if not df.empty:
        row_all = {
            "condition": "ALL",
            "trials_total": len(df),
            "sc_mean_pct": float(pd.to_numeric(df["sc_pct"], errors="coerce").mean()),
            "std_width_mean_bpm": float(pd.to_numeric(df["std_width_bpm"], errors="coerce").mean()),
        }
        for spec in PARAM_SPECS:
            k = spec["key"]
            m = metric_summary(df, spec)
            row_all[f"{k}_n"] = m["n"]
            row_all[f"{k}_MAE"] = m["MAE"]
            row_all[f"{k}_RMSE"] = m["RMSE"]
            row_all[f"{k}_bias"] = m["bias"]
            row_all[f"{k}_pearson_r"] = m["pearson_r"]
            row_all[f"{k}_kappa_physio"] = m["kappa_zone_physio"]
        rows.append(row_all)

    return pd.DataFrame(rows)


def make_overall_summary(df: pd.DataFrame, frames_df: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for spec in PARAM_SPECS:
        m = metric_summary(df, spec)
        rows.append({
            "parameter": spec["name"],
            "short_name": f"{spec['short']} vs {spec['ref_short']}",
            "unit": spec["unit"],
            "pipeline": spec["pipeline"],
            "method": spec["method"],
            "trials_N": m["n"],
            "system_mean": m["system_mean"],
            "system_sd": m["system_sd"],
            "ref_mean": m["ref_mean"],
            "ref_sd": m["ref_sd"],
            "MAE": m["MAE"],
            "RMSE": m["RMSE"],
            "sd_of_error": m["sd_error"],
            "bias_mean_error": m["bias"],
            "loa_95_lower": m["loa_lower"],
            "loa_95_upper": m["loa_upper"],
            "min_abs_error": m["min_abs_error"],
            "max_abs_error": m["max_abs_error"],
            "pearson_r": m["pearson_r"],
            "r_squared": m["r_squared"],
            "pearson_p": m["pearson_p"],
            "spearman_rho": m["spearman_rho"],
            "spearman_p": m["spearman_p"],
            "cohen_kappa_physio": m["kappa_zone_physio"],
            "weighted_kappa_quad": m["kappa_zone_physio_quad"],
            "cohen_kappa_clinical": m["kappa_zone_clinical"],
        })

    # Tambahkan evaluasi Frame-by-Frame (5 frame per sesi) jika tersedia dari serial_log.txt
    if not frames_df.empty and {"hr_psd_bpm", "hr_time_bpm"}.issubset(frames_df.columns):
        f_spec = {
            "key": "frame_psd_td",
            "sys_col": "hr_psd_bpm",
            "ref_col": "hr_time_bpm",
            "name": "Frame-by-Frame PSD vs Time-Domain HR (All 30s Windows)",
            "short": "Frame_PSD",
            "ref_short": "Frame_TD",
            "unit": "BPM",
            "pipeline": "50 Hz Sliding Window (30s Window, 7.5s Hop)",
            "method": "Per-Frame PSD Peak vs Interpolated TD HR",
        }
        mf = metric_summary(frames_df, f_spec)
        rows.append({
            "parameter": f_spec["name"],
            "short_name": "Frame PSD vs TD",
            "unit": "BPM",
            "pipeline": f_spec["pipeline"],
            "method": f_spec["method"],
            "trials_N": mf["n"],
            "system_mean": mf["system_mean"],
            "system_sd": mf["system_sd"],
            "ref_mean": mf["ref_mean"],
            "ref_sd": mf["ref_sd"],
            "MAE": mf["MAE"],
            "RMSE": mf["RMSE"],
            "sd_of_error": mf["sd_error"],
            "bias_mean_error": mf["bias"],
            "loa_95_lower": mf["loa_lower"],
            "loa_95_upper": mf["loa_upper"],
            "min_abs_error": mf["min_abs_error"],
            "max_abs_error": mf["max_abs_error"],
            "pearson_r": mf["pearson_r"],
            "r_squared": mf["r_squared"],
            "pearson_p": mf["pearson_p"],
            "spearman_rho": mf["spearman_rho"],
            "spearman_p": mf["spearman_p"],
            "cohen_kappa_physio": mf["kappa_zone_physio"],
            "weighted_kappa_quad": mf["kappa_zone_physio_quad"],
            "cohen_kappa_clinical": mf["kappa_zone_clinical"],
        })

    return pd.DataFrame(rows)


def compute_all_kappa_evaluations(df: pd.DataFrame) -> Tuple[pd.DataFrame, Dict[str, Dict]]:
    """Menyusun tabel ringkasan dan objek matriks untuk seluruh dimensi evaluasi Cohen's Kappa."""
    kappa_objects: Dict[str, Dict] = {}
    summary_rows = []

    evaluations = [
        (
            "sqi_quality_3class",
            "Klasifikasi Kualitas Sinyal SQI (3 Kelas: Sangat Baik / Cukup Baik / Kurang Optimal)",
            "ref_quality_3",
            "system_quality_3",
            QUALITY_3_CLASSES,
        ),
        (
            "sqi_quality_binary",
            "Kelayakan Sinyal SQI Biner (Layak vs Tidak Layak)",
            "ref_quality_binary",
            "system_quality_binary",
            QUALITY_2_CLASSES,
        ),
        (
            "hr_td_physio_zone",
            "Zona Intensitas Fisiologis HR_TD vs Ref HR (<75, 75-90, 90-110, >110 BPM)",
            "ref_hr_zone_physio",
            "hr_td_zone_physio",
            HR_PHYSIO_4_ZONES,
        ),
        (
            "hr_psd_physio_zone",
            "Zona Intensitas Fisiologis HR_PSD vs Ref HR (<75, 75-90, 90-110, >110 BPM)",
            "ref_hr_zone_physio",
            "hr_psd_zone_physio",
            HR_PHYSIO_4_ZONES,
        ),
        (
            "hr_td_clinical_zone",
            "Zona Klinis HR_TD vs Ref HR (Bradikardia / Normokardia / Takikardia)",
            "ref_hr_zone_clinical",
            "hr_td_zone_clinical",
            HR_CLINICAL_3_ZONES,
        ),
        (
            "hr_domain_physio_zone",
            "Kesepakatan Internal Zona Fisiologis HR_PSD vs HR_TD",
            "hr_td_zone_physio",
            "hr_psd_zone_physio",
            HR_PHYSIO_4_ZONES,
        ),
    ]

    for key, title, ref_col, sys_col, cats in evaluations:
        if ref_col not in df.columns or sys_col not in df.columns:
            continue
        valid_sub = df[(df[ref_col] != "") & (df[sys_col] != "")]
        res = cohen_kappa_analysis(
            valid_sub[ref_col].tolist(),
            valid_sub[sys_col].tolist(),
            cats,
        )
        res["title"] = title
        kappa_objects[key] = res
        summary_rows.append({
            "evaluation_id": key,
            "description": title,
            "n_pairs": res["n"],
            "observed_agreement_pct": res["po"] * 100.0 if math.isfinite(res["po"]) else math.nan,
            "expected_agreement_pct": res["pe"] * 100.0 if math.isfinite(res["pe"]) else math.nan,
            "cohen_kappa": res["kappa"],
            "weighted_kappa_linear": res["kappa_linear"],
            "weighted_kappa_quadratic": res["kappa_quadratic"],
            "standard_error": res["se"],
            "ci95_lower": res["ci95_low"],
            "ci95_upper": res["ci95_high"],
            "landis_koch_scale": res["interpretation"],
            "notes": res["note"],
        })

    return pd.DataFrame(summary_rows), kappa_objects


# ============================================================
# PLOTTING ENGINE (PUBLICATION-GRADE VISUALIZATION - REF RM4)
# ============================================================
def scatter_plot(df: pd.DataFrame, spec: dict, path: Path):
    s_col = spec["sys_col"]
    r_col = spec["ref_col"]
    if s_col not in df.columns or r_col not in df.columns:
        return

    x = pd.to_numeric(df[r_col], errors="coerce")
    y = pd.to_numeric(df[s_col], errors="coerce")
    valid_mask = x.notna() & y.notna()
    if not valid_mask.any():
        return

    valid_df = df[valid_mask].copy()
    xv = pd.to_numeric(valid_df[r_col]).to_numpy(float)
    yv = pd.to_numeric(valid_df[s_col]).to_numpy(float)
    m = metric_summary(valid_df, spec)

    fig, ax = plt.subplots(figsize=(7.8, 5.8), dpi=180)

    conds = ordered_conditions(valid_df["condition"].tolist())
    for idx_c, cond in enumerate(conds):
        sub = valid_df[valid_df["condition"] == cond]
        if sub.empty:
            continue
        style = get_condition_style(cond, idx_c)
        sx = pd.to_numeric(sub[r_col]).to_numpy(float)
        sy = pd.to_numeric(sub[s_col]).to_numpy(float)
        ax.scatter(
            sx,
            sy,
            color=style["color"],
            marker=style["marker"],
            s=75,
            edgecolors="#2c3e50",
            linewidths=1.1,
            zorder=5,
            label=f"{style['label']} (n={len(sub)})",
        )
        for _, r_row in sub.iterrows():
            rx = float(r_row[r_col])
            ry = float(r_row[s_col])
            ax.annotate(
                str(r_row["subject_id"]),
                (rx, ry),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=7.5,
                color="#2c3e50",
                fontweight="bold",
                zorder=6,
            )

    min_val = min(xv.min(), yv.min())
    max_val = max(xv.max(), yv.max())
    pad = (max_val - min_val) * 0.16 if max_val > min_val else 2.5
    line_lo = min_val - pad
    line_hi = max_val + pad * 1.15
    ax.plot(
        [line_lo, line_hi],
        [line_lo, line_hi],
        linestyle="--",
        color="#7f8c8d",
        linewidth=1.5,
        zorder=3,
        label="Identity Line (y = x)",
    )

    if len(xv) >= 2 and np.std(xv) > 1e-4:
        fit = np.polyfit(xv, yv, 1)
        fit_fn = np.poly1d(fit)
        x_trend = np.linspace(line_lo, line_hi, 60)
        sign_ch = "+" if fit[1] >= 0 else "-"
        ax.plot(
            x_trend,
            fit_fn(x_trend),
            linestyle="-",
            color=spec["color"],
            alpha=0.82,
            linewidth=1.8,
            zorder=4,
            label=f"Linear Fit (y = {fit[0]:.2f}x {sign_ch} {abs(fit[1]):.2f})",
        )

    ax.set_xlim(line_lo, line_hi)
    ax.set_ylim(line_lo, line_hi)
    ax.set_title(
        f"{spec['name']}\nPipeline: {spec['pipeline']} | Method: {spec['method']}",
        fontsize=10.2,
        fontweight="bold",
        pad=10,
    )
    ax.set_xlabel(f"{spec['ref_short']} ({spec['unit']})", fontsize=10, fontweight="bold")
    ax.set_ylabel(f"{spec['short']} ({spec['unit']})", fontsize=10, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")

    stats_lines = [
        f"N = {m['n']} trials",
        f"MAE = {m['MAE']:.2f} {spec['unit']}",
        f"RMSE = {m['RMSE']:.2f} {spec['unit']}",
        f"Bias = {m['bias']:+.2f} \u00b1 {m['sd_error']:.2f} {spec['unit']}",
    ]
    if math.isfinite(m["pearson_r"]):
        if math.isfinite(m["pearson_p"]):
            p_txt = "p<0.0001" if m["pearson_p"] < 1e-4 else f"p={m['pearson_p']:.4f}"
        else:
            p_txt = ""
        stats_lines.append(f"Pearson r = {m['pearson_r']:.3f} (R\u00b2={m['r_squared']:.3f}{', ' + p_txt if p_txt else ''})")
    if math.isfinite(m["spearman_rho"]):
        stats_lines.append(f"Spearman \u03c1 = {m['spearman_rho']:.3f}")
    if math.isfinite(m["kappa_zone_physio"]):
        stats_lines.append(f"Cohen's \u03ba (Zone) = {m['kappa_zone_physio']:.3f} (\u03ba_w={m['kappa_zone_physio_quad']:.3f})")

    ax.text(
        0.04,
        0.96,
        "\n".join(stats_lines),
        transform=ax.transAxes,
        fontsize=8.2,
        verticalalignment="top",
        bbox=dict(boxstyle="round,pad=0.45", facecolor="#ffffff", edgecolor="#bdc3c7", alpha=0.93),
        zorder=7,
    )
    ax.legend(loc="lower right", fontsize=8, framealpha=0.92)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def error_plot(df: pd.DataFrame, spec: dict, path: Path):
    abs_col = f"{spec['key']}_abs_error"
    if abs_col not in df.columns:
        return

    valid = sort_trials_df(df[pd.to_numeric(df[abs_col], errors="coerce").notna()].copy())
    if valid.empty:
        return

    vals = pd.to_numeric(valid[abs_col], errors="coerce").to_numpy(float)
    rmse = float(np.sqrt(np.mean(np.square(vals))))
    mae = float(np.mean(vals))

    labels = [
        f"{r.get('subject_id', 'S')}\n{CONDITION_SHORT.get(str(r.get('condition', '')).strip(), str(r.get('condition', ''))[:5])}"
        for _, r in valid.iterrows()
    ]
    conds = ordered_conditions(valid["condition"].tolist())
    cond_color_map = {c: get_condition_style(c, i)["color"] for i, c in enumerate(conds)}
    bar_colors = [cond_color_map.get(str(r.get("condition", "")).strip(), spec["color"]) for _, r in valid.iterrows()]

    x_idx = np.arange(len(vals))
    fig, ax = plt.subplots(figsize=(max(8.0, len(vals) * 0.68), 5.3), dpi=180)
    bars = ax.bar(x_idx, vals, color=bar_colors, alpha=0.88, edgecolor="#2c3e50", width=0.58, zorder=3)

    mae_line = ax.axhline(
        mae,
        color="#c0392b",
        linestyle="--",
        linewidth=1.6,
        zorder=4,
        label=f"MAE = {mae:.2f} {spec['unit']} | RMSE = {rmse:.2f} {spec['unit']}",
    )
    legend_handles = [mae_line]

    clin_lim = spec.get("clinical_limit")
    if clin_lim is not None:
        lim_lbl = f"Clinical / SQM Threshold ({clin_lim:.1f} {spec['unit']})"
        lim_line = ax.axhline(clin_lim, color="#27ae60", linestyle="-.", linewidth=1.4, zorder=4, label=lim_lbl)
        legend_handles.append(lim_line)

    for idx_c, cond in enumerate(conds):
        st = get_condition_style(cond, idx_c)
        legend_handles.append(
            mpatches.Patch(facecolor=st["color"], edgecolor="#2c3e50", alpha=0.88, label=f"Condition: {st['label']}")
        )

    ax.set_xticks(x_idx)
    ax.set_xticklabels(labels, fontsize=8.5)
    ax.set_title(
        f"Absolute Error per Trial: {spec['name']} (N = {len(vals)})\nPipeline: {spec['pipeline']}",
        fontsize=10.3,
        fontweight="bold",
        pad=10,
    )
    ax.set_xlabel("Subject & Trial Condition", fontsize=9.5, fontweight="bold")
    ax.set_ylabel(f"Absolute Error |{spec['short']} - {spec['ref_short']}| ({spec['unit']})", fontsize=10, fontweight="bold")
    top_y = max(vals.max() * 1.22, mae * 1.30, (clin_lim or 1.0) * 1.18, 1.0)
    ax.set_ylim(0, top_y)
    ax.grid(True, linestyle=":", alpha=0.5, axis="y", color="#bdc3c7")
    ax.legend(handles=legend_handles, loc="upper right", fontsize=8, framealpha=0.92)

    for bar in bars:
        h = bar.get_height()
        ax.annotate(
            f"{h:.2f}",
            xy=(bar.get_x() + bar.get_width() / 2.0, h),
            xytext=(0, 3),
            textcoords="offset points",
            ha="center",
            va="bottom",
            fontsize=8,
            fontweight="bold",
        )

    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def bland_altman_plot(df: pd.DataFrame, spec: dict, path: Path):
    s_col = spec["sys_col"]
    r_col = spec["ref_col"]
    if s_col not in df.columns or r_col not in df.columns:
        return

    valid_mask = pd.to_numeric(df[s_col], errors="coerce").notna() & pd.to_numeric(df[r_col], errors="coerce").notna()
    if valid_mask.sum() < 2:
        return

    valid_df = df[valid_mask].copy()
    s = pd.to_numeric(valid_df[s_col]).to_numpy(float)
    r = pd.to_numeric(valid_df[r_col]).to_numpy(float)
    mean_val = (s + r) / 2.0
    diff_val = s - r

    bias = float(np.mean(diff_val))
    sd = float(np.std(diff_val, ddof=1))
    upper_loa = bias + 1.96 * sd
    lower_loa = bias - 1.96 * sd

    fig, ax = plt.subplots(figsize=(7.8, 5.4), dpi=180)
    conds = ordered_conditions(valid_df["condition"].tolist())
    for idx_c, cond in enumerate(conds):
        sub = valid_df[valid_df["condition"] == cond]
        if sub.empty:
            continue
        st = get_condition_style(cond, idx_c)
        sub_s = pd.to_numeric(sub[s_col]).to_numpy(float)
        sub_r = pd.to_numeric(sub[r_col]).to_numpy(float)
        sub_mean = (sub_s + sub_r) / 2.0
        sub_diff = sub_s - sub_r
        ax.scatter(
            sub_mean,
            sub_diff,
            color=st["color"],
            marker=st["marker"],
            s=70,
            edgecolors="#2c3e50",
            linewidths=1.1,
            zorder=5,
            label=f"{st['label']} (n={len(sub)})",
        )
        for (_, r_row), mx, dy in zip(sub.iterrows(), sub_mean, sub_diff):
            ax.annotate(
                str(r_row["subject_id"]),
                (mx, dy),
                xytext=(4, 4),
                textcoords="offset points",
                fontsize=7.5,
                color="#2c3e50",
                fontweight="bold",
                zorder=6,
            )

    ax.axhline(bias, color="#2c3e50", linestyle="-", linewidth=1.8, label=f"Mean Bias = {bias:+.2f} {spec['unit']}")
    ax.axhline(upper_loa, color="#e74c3c", linestyle="--", linewidth=1.5, label=f"+1.96 SD = {upper_loa:+.2f} {spec['unit']}")
    ax.axhline(lower_loa, color="#e74c3c", linestyle="--", linewidth=1.5, label=f"-1.96 SD = {lower_loa:+.2f} {spec['unit']}")
    ax.axhline(0, color="#95a5a6", linestyle=":", linewidth=1.0)

    y_min = min(diff_val.min(), lower_loa)
    y_max = max(diff_val.max(), upper_loa)
    y_pad = max((y_max - y_min) * 0.24, 0.8)
    ax.set_ylim(y_min - y_pad, y_max + y_pad)

    ax.set_title(
        f"Bland-Altman Agreement Plot: {spec['name']} (N = {len(valid_df)})\nDifference ({spec['short']} - {spec['ref_short']}) vs Mean",
        fontsize=10.3,
        fontweight="bold",
        pad=10,
    )
    ax.set_xlabel(f"Mean of {spec['short']} and {spec['ref_short']} ({spec['unit']})", fontsize=10, fontweight="bold")
    ax.set_ylabel(f"Difference: {spec['short']} - {spec['ref_short']} ({spec['unit']})", fontsize=10, fontweight="bold")
    ax.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")
    ax.legend(loc="upper right", fontsize=8, ncol=2, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def sqi_vs_error_correlation_plot(df: pd.DataFrame, path: Path):
    """Plot korelasi metrik SQM (SC % dan STD-Width BPM) terhadap |Error HR_TD|."""
    if "hr_td_abs_error" not in df.columns:
        return
    valid_sc = df[pd.to_numeric(df["sc_pct"], errors="coerce").notna() & pd.to_numeric(df["hr_td_abs_error"], errors="coerce").notna()]
    valid_sw = df[pd.to_numeric(df["std_width_bpm"], errors="coerce").notna() & pd.to_numeric(df["hr_td_abs_error"], errors="coerce").notna()]
    if valid_sc.empty and valid_sw.empty:
        return

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.4, 5.2), dpi=180)
    conds = ordered_conditions(df["condition"].tolist())

    # Panel 1: Self-Consistency (%) vs |HR_TD Error|
    if not valid_sc.empty:
        x1 = pd.to_numeric(valid_sc["sc_pct"]).to_numpy(float)
        y1 = pd.to_numeric(valid_sc["hr_td_abs_error"]).to_numpy(float)
        c1 = correlation_metrics(x1, y1)
        for idx_c, cond in enumerate(conds):
            sub = valid_sc[valid_sc["condition"] == cond]
            if sub.empty:
                continue
            st = get_condition_style(cond, idx_c)
            ax1.scatter(
                pd.to_numeric(sub["sc_pct"]).to_numpy(float),
                pd.to_numeric(sub["hr_td_abs_error"]).to_numpy(float),
                color=st["color"],
                marker=st["marker"],
                s=70,
                edgecolors="#2c3e50",
                linewidths=1.0,
                label=f"{st['label']} (n={len(sub)})",
                zorder=5,
            )
        if len(x1) >= 2 and np.std(x1) > 1e-4:
            fit1 = np.poly1d(np.polyfit(x1, y1, 1))
            xs = np.linspace(max(0.0, x1.min() - 5.0), min(105.0, x1.max() + 5.0), 50)
            ax1.plot(xs, fit1(xs), color="#c0392b", linestyle="--", linewidth=1.6, label="Linear Trend")
        ax1.axvline(80.0, color="#27ae60", linestyle=":", linewidth=1.3, label="Threshold Sangat Baik (80%)")
        ax1.axvline(60.0, color="#e67e22", linestyle=":", linewidth=1.3, label="Threshold Layak (60%)")
        ax1.set_title("Self-Consistency (SC %) vs |HR_TD Error|", fontsize=10.2, fontweight="bold")
        ax1.set_xlabel("Self-Consistency SC (%)", fontsize=9.5, fontweight="bold")
        ax1.set_ylabel("|HR_TD - Ref HR| (BPM)", fontsize=9.5, fontweight="bold")
        ax1.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")
        ax1.text(
            0.04,
            0.95,
            f"N = {len(x1)}\nPearson r = {c1['pearson_r']:.3f}\nSpearman \u03c1 = {c1['spearman_rho']:.3f}",
            transform=ax1.transAxes,
            fontsize=8.3,
            va="top",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#ffffff", edgecolor="#bdc3c7", alpha=0.92),
        )
        ax1.legend(loc="upper right", fontsize=7.8, framealpha=0.9)
    else:
        ax1.set_visible(False)

    # Panel 2: STD-Width (BPM) vs |HR_TD Error|
    if not valid_sw.empty:
        x2 = pd.to_numeric(valid_sw["std_width_bpm"]).to_numpy(float)
        y2 = pd.to_numeric(valid_sw["hr_td_abs_error"]).to_numpy(float)
        c2 = correlation_metrics(x2, y2)
        for idx_c, cond in enumerate(conds):
            sub = valid_sw[valid_sw["condition"] == cond]
            if sub.empty:
                continue
            st = get_condition_style(cond, idx_c)
            ax2.scatter(
                pd.to_numeric(sub["std_width_bpm"]).to_numpy(float),
                pd.to_numeric(sub["hr_td_abs_error"]).to_numpy(float),
                color=st["color"],
                marker=st["marker"],
                s=70,
                edgecolors="#2c3e50",
                linewidths=1.0,
                label=f"{st['label']} (n={len(sub)})",
                zorder=5,
            )
        if len(x2) >= 2 and np.std(x2) > 1e-4:
            fit2 = np.poly1d(np.polyfit(x2, y2, 1))
            xs2 = np.linspace(max(0.0, x2.min() - 0.3), x2.max() + 0.5, 50)
            ax2.plot(xs2, fit2(xs2), color="#2980b9", linestyle="--", linewidth=1.6, label="Linear Trend")
        ax2.axvline(4.0, color="#27ae60", linestyle=":", linewidth=1.3, label="Threshold STD-W <= 4.0 BPM")
        ax2.set_title("Spectral STD-Width (BPM) vs |HR_TD Error|", fontsize=10.2, fontweight="bold")
        ax2.set_xlabel("PSD Peak STD-Width (BPM)", fontsize=9.5, fontweight="bold")
        ax2.set_ylabel("|HR_TD - Ref HR| (BPM)", fontsize=9.5, fontweight="bold")
        ax2.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")
        ax2.text(
            0.04,
            0.95,
            f"N = {len(x2)}\nPearson r = {c2['pearson_r']:.3f}\nSpearman \u03c1 = {c2['spearman_rho']:.3f}",
            transform=ax2.transAxes,
            fontsize=8.3,
            va="top",
            bbox=dict(boxstyle="round,pad=0.35", facecolor="#ffffff", edgecolor="#bdc3c7", alpha=0.92),
        )
        ax2.legend(loc="lower right", fontsize=7.8, framealpha=0.9)
    else:
        ax2.set_visible(False)

    fig.suptitle("SQI Signal Quality Parameters vs Heart Rate Estimation Error", fontsize=12, fontweight="bold", y=1.01)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def kappa_confusion_plot(kappa_objects: Dict[str, Dict], path: Path):
    """Visualisasi Confusion Matrix untuk Cohen's Kappa (Klasifikasi Kualitas SQI & Zona HR)."""
    panels = []
    for k_id in ["sqi_quality_3class", "hr_td_physio_zone"]:
        obj = kappa_objects.get(k_id)
        if obj and obj.get("n", 0) > 0:
            panels.append((k_id, obj))

    if not panels:
        for k_id, obj in kappa_objects.items():
            if obj and obj.get("n", 0) > 0:
                panels.append((k_id, obj))
            if len(panels) == 2:
                break

    if not panels:
        return

    n_panels = len(panels)
    fig, axes = plt.subplots(1, n_panels, figsize=(6.6 * n_panels, 5.8), dpi=180)
    if n_panels == 1:
        axes = [axes]

    for ax, (_, obj) in zip(axes, panels):
        mat = obj["matrix"]
        cats = obj["categories"]
        n_tot = obj["n"]
        im = ax.imshow(mat, cmap="Blues", aspect="equal")

        short_cats = [c.replace("KURANG OPTIMAL", "Kurang\nOptimal").replace("CUKUP BAIK", "Cukup\nBaik").replace("SANGAT BAIK", "Sangat\nBaik") for c in cats]
        ax.set_xticks(np.arange(len(cats)))
        ax.set_yticks(np.arange(len(cats)))
        ax.set_xticklabels(short_cats, fontsize=8.5, fontweight="bold")
        ax.set_yticklabels(short_cats, fontsize=8.5, fontweight="bold")
        ax.set_xlabel("System Classification", fontsize=9.5, fontweight="bold")
        ax.set_ylabel("Reference / Ground Truth", fontsize=9.5, fontweight="bold")

        max_cell = max(1, int(mat.max()))
        for r_i in range(len(cats)):
            for c_j in range(len(cats)):
                cnt = int(mat[r_i, c_j])
                pct = (100.0 * cnt / n_tot) if n_tot > 0 else 0.0
                txt_col = "#ffffff" if cnt > 0.55 * max_cell else "#2c3e50"
                ax.text(
                    c_j,
                    r_i,
                    f"{cnt}\n({pct:.1f}%)",
                    ha="center",
                    va="center",
                    color=txt_col,
                    fontsize=8.5,
                    fontweight="bold",
                )

        k_val = obj["kappa"]
        kw_val = obj["kappa_quadratic"]
        po_pct = obj["po"] * 100.0 if math.isfinite(obj["po"]) else math.nan
        pe_pct = obj["pe"] * 100.0 if math.isfinite(obj["pe"]) else math.nan
        k_str = f"{k_val:.3f}" if math.isfinite(k_val) else "NaN"
        kw_str = f"{kw_val:.3f}" if math.isfinite(kw_val) else "NaN"

        ax.set_title(
            f"{obj['title']}\n"
            f"N={n_tot} | Po={po_pct:.1f}% | Pe={pe_pct:.1f}% | \u03ba={k_str} (\u03ba_w={kw_str})\n"
            f"Scale: {obj['interpretation']}",
            fontsize=9.2,
            fontweight="bold",
            pad=10,
        )
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

    fig.suptitle("Cohen's Kappa (\u03ba) Categorical Agreement & Confusion Matrix", fontsize=12.5, fontweight="bold", y=1.02)
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def sqi_overview_plot(summary_df: pd.DataFrame, plot_dir: Path):
    """Grid 2x2 bergaya RM4 `vital_signs_overview.png` untuk evaluasi menyeluruh SQI Prototipe Final."""
    if summary_df.empty:
        return

    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.6), dpi=180)
    axes_flat = axes.flatten()
    conds = ordered_conditions(summary_df["condition"].tolist())

    for idx, spec in enumerate(PARAM_SPECS):
        ax = axes_flat[idx]
        s_col = spec["sys_col"]
        r_col = spec["ref_col"]
        if s_col not in summary_df.columns or r_col not in summary_df.columns:
            ax.set_visible(False)
            continue

        valid = summary_df[
            pd.to_numeric(summary_df[s_col], errors="coerce").notna()
            & pd.to_numeric(summary_df[r_col], errors="coerce").notna()
        ]
        if valid.empty:
            ax.text(0.5, 0.5, f"{spec['short']} vs {spec['ref_short']}\n(Menunggu Data Referensi)", ha="center", va="center", fontsize=10)
            ax.set_axis_off()
            continue

        xv = pd.to_numeric(valid[r_col]).to_numpy(float)
        yv = pd.to_numeric(valid[s_col]).to_numpy(float)
        m = metric_summary(valid, spec)

        for idx_c, cond in enumerate(conds):
            sub = valid[valid["condition"] == cond]
            if sub.empty:
                continue
            st = get_condition_style(cond, idx_c)
            ax.scatter(
                pd.to_numeric(sub[r_col]).to_numpy(float),
                pd.to_numeric(sub[s_col]).to_numpy(float),
                color=st["color"],
                marker=st["marker"],
                s=60,
                edgecolors="#2c3e50",
                linewidths=1.0,
                zorder=4,
                label=f"{st['label']} ({len(sub)})",
            )

        lo = min(xv.min(), yv.min())
        hi = max(xv.max(), yv.max())
        pad = (hi - lo) * 0.14 if hi > lo else 2.0
        pad_top = (hi - lo) * 0.28 if hi > lo else 3.0
        ax.plot([lo - pad, hi + pad_top], [lo - pad, hi + pad_top], linestyle="--", color="#7f8c8d", linewidth=1.2, zorder=3)
        ax.set_xlim(lo - pad, hi + pad)
        ax.set_ylim(lo - pad, hi + pad_top)

        ax.set_title(f"{spec['name']}\n{spec['pipeline']}", fontsize=9.5, fontweight="bold")
        ax.set_xlabel(f"{spec['ref_short']} ({spec['unit']})", fontsize=8.8, fontweight="bold")
        ax.set_ylabel(f"{spec['short']} ({spec['unit']})", fontsize=8.8, fontweight="bold")
        ax.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")
        ax.legend(loc="lower right", fontsize=7.8, framealpha=0.88)

        r_str = f"{m['pearson_r']:.3f}" if math.isfinite(m["pearson_r"]) else "NA"
        k_str = f"{m['kappa_zone_physio']:.3f}" if math.isfinite(m["kappa_zone_physio"]) else "NA"
        ax.text(
            0.04,
            0.95,
            f"N={m['n']} | MAE={m['MAE']:.2f} | RMSE={m['RMSE']:.2f} {spec['unit']}\n"
            f"Bias={m['bias']:+.2f} \u00b1 {m['sd_error']:.2f} | r={r_str} | \u03ba={k_str}",
            transform=ax.transAxes,
            fontsize=8.0,
            verticalalignment="top",
            bbox=dict(boxstyle="round,pad=0.32", facecolor="#ffffff", edgecolor="#bdc3c7", alpha=0.90),
        )

    # Panel 4: Peta Ruang Kualitas Sinyal SQM (SC % vs STD-Width BPM)
    ax4 = axes_flat[3]
    valid_sqm = summary_df[
        pd.to_numeric(summary_df["sc_pct"], errors="coerce").notna()
        & pd.to_numeric(summary_df["std_width_bpm"], errors="coerce").notna()
    ]
    if not valid_sqm.empty:
        for idx_c, cond in enumerate(conds):
            sub = valid_sqm[valid_sqm["condition"] == cond]
            if sub.empty:
                continue
            st = get_condition_style(cond, idx_c)
            ax4.scatter(
                pd.to_numeric(sub["std_width_bpm"]).to_numpy(float),
                pd.to_numeric(sub["sc_pct"]).to_numpy(float),
                color=st["color"],
                marker=st["marker"],
                s=68,
                edgecolors="#2c3e50",
                linewidths=1.0,
                zorder=5,
                label=f"{st['label']} ({len(sub)})",
            )
            for pt_i, (_, r_row) in enumerate(sub.iterrows()):
                y_off = 5 if (pt_i % 2 == 0) else -10
                ax4.annotate(
                    str(r_row["subject_id"]),
                    (float(r_row["std_width_bpm"]), float(r_row["sc_pct"])),
                    xytext=(3, y_off),
                    textcoords="offset points",
                    fontsize=7.3,
                    color="#2c3e50",
                    fontweight="bold",
                )
        ax4.axhline(80.0, color="#27ae60", linestyle="--", linewidth=1.3, label="SC >= 80% (Sangat Baik)")
        ax4.axhline(60.0, color="#e67e22", linestyle=":", linewidth=1.3, label="SC >= 60% (Cukup Baik)")
        ax4.axvline(4.0, color="#2980b9", linestyle="-.", linewidth=1.3, label="STD-W <= 4.0 BPM")
        ax4.set_ylim(-5, 108)
        ax4.set_title("SQM Decision Space: Self-Consistency vs STD-Width\nClassification Thresholds (SQI_Prototipe_Final)", fontsize=9.5, fontweight="bold")
        ax4.set_xlabel("Spectral Peak STD-Width (BPM)", fontsize=8.8, fontweight="bold")
        ax4.set_ylabel("Self-Consistency SC (%)", fontsize=8.8, fontweight="bold")
        ax4.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")
        ax4.legend(loc="lower right", fontsize=7.5, framealpha=0.88)
    else:
        ax4.set_visible(False)

    fig.suptitle(
        "SQI PPG Prototype Final Validation Overview (MAE, RMSE, Correlation r & Cohen's Kappa \u03ba)",
        fontsize=12.8,
        fontweight="bold",
        y=0.99,
    )
    fig.tight_layout()
    fig.savefig(plot_dir / "sqi_overview.png", bbox_inches="tight")
    plt.close(fig)


def waveform_plots(wave: pd.DataFrame, summary_df: pd.DataFrame, plot_dir: Path):
    """Plot waveform IR dan AC yang di-crop untuk semua subject dan kondisi (default)."""
    if wave.empty:
        print("[INFO] Data waveform kosong; grafik waveform dilewati.")
        return

    # Pastikan path output dinormalisasi (menghindari separator backslash ganda/triple).
    import os
    plot_dir_text = os.path.expanduser(os.fspath(plot_dir))
    plot_dir_text = re.sub(r"\\{2,}", r"\\", plot_dir_text)
    plot_dir = Path(os.path.normpath(plot_dir_text))
    plot_dir.mkdir(parents=True, exist_ok=True)

    meta_map = {}
    if not summary_df.empty:
        for _, r in summary_df.iterrows():
            meta_map[(str(r["subject_id"]).strip(), str(r["condition"]).strip(), int(r["trial"]))] = r

    wanted_subjects = (
        {str(s).strip().casefold() for s in PLOT_SUBJECTS}
        if PLOT_SUBJECTS is not None else None
    )
    wanted_conditions = (
        {str(c).strip().casefold() for c in PLOT_CONDITIONS}
        if PLOT_CONDITIONS is not None else None
    )

    for (subject, condition, trial), grp in wave.groupby(
        ["subject_id", "condition", "trial"], sort=False
    ):
        subject_clean = str(subject).strip()
        condition_clean = str(condition).strip()

        # Hanya tampilkan S01 dan tiga kondisi yang diminta.
        if wanted_subjects is not None and subject_clean.casefold() not in wanted_subjects:
            continue
        if wanted_conditions is not None and condition_clean.casefold() not in wanted_conditions:
            continue

        grp = grp.sort_values("sample_index")
        t_s = grp["time_s"].to_numpy(dtype=float)
        if t_s.size == 0:
            continue

        # Waktu relatif dimulai dari 0 detik untuk setiap trial.
        t_s = t_s - t_s[0]
        ir = grp["filtered_ir"].to_numpy(dtype=float)

        # Crop tampilan menjadi 0 sampai DISPLAY_SECONDS.
        crop_mask = (t_s >= 0.0) & (t_s <= DISPLAY_SECONDS)
        t_plot = t_s[crop_mask]
        ir_plot = ir[crop_mask]

        if t_plot.size < 2:
            print(
                f"[WARNING] Data {subject_clean} - {condition_clean} - "
                f"Trial {trial} tidak cukup untuk crop {DISPLAY_SECONDS:g} detik."
            )
            continue

        # Ekstraksi komponen pulsatil AC (baseline removal 0.6s = 30 sampel @ 50 Hz).
        if ir.size >= 30:
            kernel = np.ones(30, dtype=float) / 30.0
            dc_base = np.convolve(
                np.pad(ir, (15, 14), mode="edge"), kernel, mode="valid"
            )
            ac_ir = ir - dc_base
        else:
            ac_ir = ir - np.mean(ir)

        ac_plot = ac_ir[crop_mask]

        info = meta_map.get((subject_clean, condition_clean, int(trial)), {})
        sc_v = safe_float(info.get("sc_pct"))
        sw_v = safe_float(info.get("std_width_bpm"))
        q_lbl = info.get("system_quality_3") or info.get("system_quality") or ""
        sqm_tag = ""
        if math.isfinite(sc_v) and math.isfinite(sw_v):
            sqm_tag = f" | SC={sc_v:.1f}%, STD-W={sw_v:.2f} BPM ({q_lbl})"

        fig, (ax1, ax2) = plt.subplots(
            2, 1, figsize=(10.0, 5.8), dpi=180, sharex=True
        )

        ax1.plot(
            t_plot, ir_plot, color="#c0392b", linewidth=1.05,
            label="Filtered IR (50 Hz)"
        )
        ax1.set_title(
            f"PPG IR Waveform ({DISPLAY_SECONDS:g}s crop) | "
            f"Subject: {subject_clean} - {condition_clean} - Trial {int(trial)}{sqm_tag}\n"
            "Pipeline: MAX30102 400 Hz -> 2nd-order Butterworth LPF 10 Hz -> Decimation x8 (50 Hz)",
            fontsize=10.0, fontweight="bold", pad=7
        )
        ax1.set_ylabel("Filtered IR (ADC)", fontsize=9.2, fontweight="bold")
        ax1.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")
        ax1.legend(loc="upper right", fontsize=8.5)

        ax2.plot(
            t_plot, ac_plot, color="#2980b9", linewidth=0.95,
            label="Baseline-Removed Pulsatile AC (0.6s MovAvg)"
        )
        ax2.axhline(0.0, color="#7f8c8d", linestyle="--", linewidth=0.9)
        ax2.set_xlabel("Time (s)", fontsize=9.5, fontweight="bold")
        ax2.set_ylabel("Pulsatile AC (ADC)", fontsize=9.2, fontweight="bold")
        ax2.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")
        ax2.legend(loc="upper right", fontsize=8.5)

        # Kedua panel memakai batas waktu yang sama.
        ax1.set_xlim(0.0, DISPLAY_SECONDS)
        ax2.set_xlim(0.0, DISPLAY_SECONDS)

        safe_subject = re.sub(r"[^A-Za-z0-9_-]+", "_", subject_clean)
        safe_cond = re.sub(r"[^A-Za-z0-9_-]+", "_", condition_clean)
        filename = f"{safe_subject}_{safe_cond}_{int(trial)}_waveform_ir.png"
        output_path = Path(os.path.normpath(os.path.join(str(plot_dir), filename)))

        fig.tight_layout()
        fig.savefig(os.fspath(output_path), bbox_inches="tight")
        plt.close(fig)
        print(f"[PLOT] Tersimpan: {output_path}")


def waveform_qc(wave: pd.DataFrame) -> pd.DataFrame:
    """Pemeriksaan kendali mutu (Quality Control) sinyal 60 detik (3000 sampel @ 50 Hz) seperti analyze_rm4.py."""
    records = []
    if wave.empty:
        return pd.DataFrame(records)

    for (subject, condition, trial), grp in wave.groupby(["subject_id", "condition", "trial"], sort=False):
        grp = grp.sort_values("sample_index")
        ts = grp["time_s"].to_numpy(float)
        ir = grp["filtered_ir"].to_numpy(float)
        dt = np.diff(ts) if ts.size > 1 else np.array([0.0])
        gaps = dt[dt > QC_GAP_S]
        low = np.where(ir < QC_NO_FINGER_IR)[0]
        span = float(ts[-1] - ts[0]) if ts.size > 1 else 0.0

        issues = []
        if len(grp) != QC_EXPECTED_SAMPLES:
            issues.append(f"n={len(grp)} (expected {QC_EXPECTED_SAMPLES})")
        if gaps.size:
            issues.append(f"{gaps.size} gap (max {gaps.max() * 1000:.0f} ms)")
        if low.size:
            issues.append(f"{low.size} sampel drop (<50k) mulai t={ts[low[0]] - ts[0]:.2f}s")

        records.append({
            "subject_id": subject,
            "condition": condition,
            "trial": int(trial),
            "n_samples": int(len(grp)),
            "span_s": round(span, 3),
            "expected_span_s": round((QC_EXPECTED_SAMPLES - 1) * QC_EXPECTED_DT_S, 3),
            "n_gaps": int(gaps.size),
            "max_gap_ms": round(float(gaps.max()) * 1000, 1) if gaps.size else 0.0,
            "no_finger_samples": int(low.size),
            "status": "OK" if not issues else "WARN: " + "; ".join(issues),
        })
    return pd.DataFrame(records)


def frame_dynamics_plots(frames_df: pd.DataFrame, summary_df: pd.DataFrame, plot_dir: Path):
    """Plot dinamika 5 frame PSD (0s, 7.5s, 15s, 22.5s, 30s) per trial."""
    if frames_df.empty:
        return

    ref_map = {}
    if not summary_df.empty:
        for _, r in summary_df.iterrows():
            ref_map[(str(r["subject_id"]).strip(), str(r["condition"]).strip(), int(r["trial"]))] = r

    for (subj, cond, trial), grp in frames_df.groupby(["subject_id", "condition", "trial"], sort=False):
        grp = grp.sort_values("frame")
        meta = ref_map.get((str(subj).strip(), str(cond).strip(), int(trial)), {})
        ref_hr = safe_float(meta.get("ref_hr_bpm"))

        fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(8.8, 5.8), dpi=180, sharex=True)
        x_t = grp["start_s"].to_numpy(float)

        ax1.plot(x_t, grp["hr_time_bpm"], marker="o", color="#e74c3c", linewidth=1.6, label="HR_Time (Interpolated TD)")
        ax1.plot(x_t, grp["hr_psd_bpm"], marker="s", color="#2980b9", linewidth=1.6, label="HR_PSD (Modified Periodogram)")
        if math.isfinite(ref_hr):
            ax1.axhline(ref_hr, color="#27ae60", linestyle="--", linewidth=1.5, label=f"Ref Oximeter ({ref_hr:.1f} BPM)")
        ax1.set_title(
            f"SQM 5-Frame Dynamics (30s Window, 7.5s Hop) | {subj} - {cond} (Trial {int(trial)})",
            fontsize=10.2,
            fontweight="bold",
        )
        ax1.set_ylabel("Heart Rate (BPM)", fontsize=9.5, fontweight="bold")
        ax1.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")
        ax1.legend(loc="upper right", fontsize=8, framealpha=0.9)

        ax2.bar(x_t, grp["width_bpm"], width=3.2, color="#8e44ad", alpha=0.82, edgecolor="#2c3e50", label="PSD FWHM Peak Width (BPM)")
        ax2.set_xlabel("Frame Start Time (s)", fontsize=9.5, fontweight="bold")
        ax2.set_ylabel("Peak Width (BPM)", fontsize=9.5, fontweight="bold")
        ax2.set_xticks(x_t)
        ax2.grid(True, linestyle=":", alpha=0.5, color="#bdc3c7")
        ax2.legend(loc="upper right", fontsize=8, framealpha=0.9)

        safe_cond = re.sub(r"[^A-Za-z0-9_-]+", "_", str(cond).strip())
        fig.tight_layout()
        fig.savefig(plot_dir / f"{subj}_{safe_cond}_{int(trial)}_sqm_frames.png", bbox_inches="tight")
        plt.close(fig)


# ============================================================
# GENERATOR DATA DEMO REALISTIS (UNTUK UJI SKRIP TANPA HARDWARE)
# ============================================================
def build_demo_dataset() -> Tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame]:
    """Menghasilkan dataset contoh multi-kondisi (Normal, After walking, After Running) lengkap dengan waveform 50 Hz."""
    demo_rows = [
        {"session_idx": 1, "subject_id": "S01", "condition": "Normal", "trial": 1, "system_hr_td_bpm": 73.8, "system_hr_psd_bpm": 73.2, "ref_hr_bpm": 74.0, "sc_pct": 100.0, "agree_frames": 5, "valid_frames": 5, "std_width_bpm": 1.65, "std_width_hz": 0.0275, "beat_count": 74, "system_quality": "SANGAT BAIK", "ref_quality": "SANGAT BAIK", "samples_50hz": 3000},
        {"session_idx": 2, "subject_id": "S02", "condition": "Normal", "trial": 1, "system_hr_td_bpm": 81.4, "system_hr_psd_bpm": 80.9, "ref_hr_bpm": 80.0, "sc_pct": 100.0, "agree_frames": 5, "valid_frames": 5, "std_width_bpm": 1.92, "std_width_hz": 0.0320, "beat_count": 81, "system_quality": "SANGAT BAIK", "ref_quality": "SANGAT BAIK", "samples_50hz": 3000},
        {"session_idx": 3, "subject_id": "S03", "condition": "Normal", "trial": 1, "system_hr_td_bpm": 68.5, "system_hr_psd_bpm": 69.1, "ref_hr_bpm": 68.0, "sc_pct": 100.0, "agree_frames": 5, "valid_frames": 5, "std_width_bpm": 1.48, "std_width_hz": 0.0247, "beat_count": 69, "system_quality": "SANGAT BAIK", "ref_quality": "SANGAT BAIK", "samples_50hz": 3000},
        {"session_idx": 4, "subject_id": "S04", "condition": "Normal", "trial": 1, "system_hr_td_bpm": 76.2, "system_hr_psd_bpm": 75.0, "ref_hr_bpm": 75.0, "sc_pct": 100.0, "agree_frames": 5, "valid_frames": 5, "std_width_bpm": 2.10, "std_width_hz": 0.0350, "beat_count": 76, "system_quality": "SANGAT BAIK", "ref_quality": "SANGAT BAIK", "samples_50hz": 3000},
        {"session_idx": 5, "subject_id": "S01", "condition": "After walking", "trial": 1, "system_hr_td_bpm": 94.6, "system_hr_psd_bpm": 93.2, "ref_hr_bpm": 93.0, "sc_pct": 80.0, "agree_frames": 4, "valid_frames": 5, "std_width_bpm": 3.25, "std_width_hz": 0.0542, "beat_count": 95, "system_quality": "SANGAT BAIK", "ref_quality": "SANGAT BAIK", "samples_50hz": 3000},
        {"session_idx": 6, "subject_id": "S02", "condition": "After walking", "trial": 1, "system_hr_td_bpm": 101.8, "system_hr_psd_bpm": 98.4, "ref_hr_bpm": 98.0, "sc_pct": 80.0, "agree_frames": 4, "valid_frames": 5, "std_width_bpm": 4.35, "std_width_hz": 0.0725, "beat_count": 102, "system_quality": "CUKUP BAIK", "ref_quality": "CUKUP BAIK", "samples_50hz": 3000},
        {"session_idx": 7, "subject_id": "S03", "condition": "After walking", "trial": 1, "system_hr_td_bpm": 88.9, "system_hr_psd_bpm": 87.4, "ref_hr_bpm": 87.0, "sc_pct": 100.0, "agree_frames": 5, "valid_frames": 5, "std_width_bpm": 2.80, "std_width_hz": 0.0467, "beat_count": 89, "system_quality": "SANGAT BAIK", "ref_quality": "SANGAT BAIK", "samples_50hz": 3000},
        {"session_idx": 8, "subject_id": "S04", "condition": "After walking", "trial": 1, "system_hr_td_bpm": 96.4, "system_hr_psd_bpm": 92.5, "ref_hr_bpm": 92.0, "sc_pct": 60.0, "agree_frames": 3, "valid_frames": 5, "std_width_bpm": 4.60, "std_width_hz": 0.0767, "beat_count": 96, "system_quality": "CUKUP BAIK", "ref_quality": "CUKUP BAIK", "samples_50hz": 3000},
        {"session_idx": 9, "subject_id": "S01", "condition": "After Running", "trial": 1, "system_hr_td_bpm": 124.2, "system_hr_psd_bpm": 121.6, "ref_hr_bpm": 121.0, "sc_pct": 80.0, "agree_frames": 4, "valid_frames": 5, "std_width_bpm": 3.85, "std_width_hz": 0.0642, "beat_count": 124, "system_quality": "SANGAT BAIK", "ref_quality": "CUKUP BAIK", "samples_50hz": 3000},
        {"session_idx": 10, "subject_id": "S02", "condition": "After Running", "trial": 1, "system_hr_td_bpm": 131.5, "system_hr_psd_bpm": 125.0, "ref_hr_bpm": 125.0, "sc_pct": 40.0, "agree_frames": 2, "valid_frames": 5, "std_width_bpm": 6.40, "std_width_hz": 0.1067, "beat_count": 131, "system_quality": "KURANG OPTIMAL", "ref_quality": "KURANG OPTIMAL", "samples_50hz": 3000},
        {"session_idx": 11, "subject_id": "S03", "condition": "After Running", "trial": 1, "system_hr_td_bpm": 116.8, "system_hr_psd_bpm": 115.2, "ref_hr_bpm": 115.0, "sc_pct": 80.0, "agree_frames": 4, "valid_frames": 5, "std_width_bpm": 3.60, "std_width_hz": 0.0600, "beat_count": 117, "system_quality": "SANGAT BAIK", "ref_quality": "SANGAT BAIK", "samples_50hz": 3000},
        {"session_idx": 12, "subject_id": "S04", "condition": "After Running", "trial": 1, "system_hr_td_bpm": 128.4, "system_hr_psd_bpm": 123.8, "ref_hr_bpm": 124.0, "sc_pct": 60.0, "agree_frames": 3, "valid_frames": 5, "std_width_bpm": 4.90, "std_width_hz": 0.0817, "beat_count": 128, "system_quality": "CUKUP BAIK", "ref_quality": "CUKUP BAIK", "samples_50hz": 3000},
    ]

    demo_frames = []
    demo_waves = []
    rng = np.random.default_rng(42)
    t_vec = np.arange(3000, dtype=float) / 50.0

    for idx_r, r in enumerate(demo_rows):
        base_td = r["system_hr_td_bpm"]
        base_psd = r["system_hr_psd_bpm"]
        for f_i, st_s in enumerate([0.0, 7.5, 15.0, 22.5, 30.0], start=1):
            td_f = base_td + (f_i - 3) * 0.4
            psd_f = base_psd + (f_i - 3) * 0.6
            demo_frames.append({
                "session_idx": r["session_idx"],
                "subject_id": r["subject_id"],
                "condition": r["condition"],
                "trial": r["trial"],
                "frame": f_i,
                "start_s": st_s,
                "hr_psd_bpm": round(psd_f, 2),
                "hr_time_bpm": round(td_f, 2),
                "diff_bpm": round(abs(td_f - psd_f), 2),
                "agree": 1 if abs(td_f - psd_f) <= 10.0 else 0,
                "width_hz": round(0.038 + 0.003 * (f_i % 3), 4),
                "width_bpm": round((0.038 + 0.003 * (f_i % 3)) * 60.0, 2),
            })

        if idx_r < 3:
            f0 = base_td / 60.0
            ir_sig = (
                162000.0
                + 850.0 * np.sin(2.0 * np.pi * f0 * t_vec)
                + 280.0 * np.sin(4.0 * np.pi * f0 * t_vec + 0.6)
                + 180.0 * np.sin(2.0 * np.pi * 0.22 * t_vec)
                + rng.normal(0.0, 35.0, size=t_vec.size)
            )
            for s_i in range(3000):
                demo_waves.append({
                    "subject_id": r["subject_id"],
                    "condition": r["condition"],
                    "trial": r["trial"],
                    "sample_index": s_i,
                    "time_s": round(float(t_vec[s_i]), 2),
                    "filtered_ir": float(round(ir_sig[s_i])),
                })

    return pd.DataFrame(demo_waves), pd.DataFrame(demo_rows), pd.DataFrame(demo_frames)


# ============================================================
# MAIN PIPELINE EXECUTION (ALUR IDENTIK analyze_rm4.py)
# ============================================================
def main():
    parser = argparse.ArgumentParser(
        description="SQI Prototype Final Validation Analyzer (MAE, RMSE, Correlation, Cohen's Kappa)"
    )
    parser.add_argument(
        "logfile",
        nargs="?",
        default=None,
        help="Path ke file serial_log.txt (atau file CSV)",
    )
    parser.add_argument(
        "--out",
        default=None,
        help="Direktori output hasil analisis & plot (default: sqi_results)",
    )
    parser.add_argument(
        "--demo",
        action="store_true",
        help="Jalankan simulasi contoh data (12 trial multi-kondisi) ke folder sqi_results_demo",
    )
    args = parser.parse_args()

    script_dir = Path(__file__).resolve().parent
    wave_df = pd.DataFrame()
    frames_df = pd.DataFrame()

    if args.demo:
        wave_df, summary_df, frames_df = build_demo_dataset()
        out_dir = Path(args.out) if args.out else (script_dir / "sqi_results_demo")
        source_desc = "Built-in Synthetic Demo Dataset (12 Trials)"
    else:
        if args.logfile:
            log_path = Path(args.logfile)
            if not log_path.exists() and (script_dir / args.logfile).exists():
                log_path = script_dir / args.logfile
        else:
            if Path("serial_log.txt").exists():
                log_path = Path("serial_log.txt")
            else:
                log_path = script_dir / "serial_log.txt"

        out_dir = Path(args.out) if args.out else (log_path.parent / "sqi_results")

        if not log_path.exists():
            raise SystemExit(
                f"\n[ERROR] File log '{log_path}' tidak ditemukan!\n\n"
                f"Cara Penggunaan (Identik dengan RM4):\n"
                f"  1. Lakukan trial validasi pada firmware SQI_Prototipe_Final (ketik ID,S01 -> N / W / R -> REF,hr).\n"
                f"  2. Copy seluruh teks log dari Serial Monitor Arduino IDE.\n"
                f"  3. Simpan ke dalam file: {log_path.resolve()}\n"
                f"  4. Jalankan skrip ini:\n"
                f"     python {Path(__file__).name} \"{log_path}\"\n\n"
                f"  (Atau jalankan `python {Path(__file__).name} --demo` untuk uji coba plot sintetis.)\n"
            )

        if log_path.suffix.lower() == ".csv":
            summary_df = load_csv_trials(log_path)
            source_desc = f"CSV Table ({log_path.resolve()})"
        else:
            text = log_path.read_text(encoding="utf-8", errors="replace").strip()
            if not text:
                raise SystemExit(f"\n[PERINGATAN] File log '{log_path.resolve()}' masih kosong (0 bytes)!")
            wave_df, summary_df, frames_df = parse_blocks(text)
            source_desc = f"{log_path.resolve()}"

    if wave_df.empty and summary_df.empty and frames_df.empty:
        raise SystemExit(
            "\n[INFO] Belum ada data CSV valid yang ditemukan pada file log.\n"
            "Pastikan log Serial Monitor memuat blok:\n"
            "  TRIAL_WAVEFORM_CSV_BEGIN ... TRIAL_WAVEFORM_CSV_END\n"
            "  TRIAL_SQM_CSV_BEGIN ... TRIAL_SQM_CSV_END\n"
            "  TRIAL_SUMMARY_CSV ... TRIAL_SUMMARY_CSV_END\n"
        )

    out_dir = Path(out_dir).resolve()
    import os
    out_dir_text = os.path.expanduser(os.fspath(out_dir))
    out_dir_text = re.sub(r"\\{2,}", r"\\", out_dir_text)
    out_dir = Path(os.path.normpath(out_dir_text))
    out_dir.mkdir(parents=True, exist_ok=True)
    plot_dir = Path(os.path.normpath(os.path.join(str(out_dir), "plots")))
    plot_dir.mkdir(parents=True, exist_ok=True)

    # 1. Proses Summary, Error, Korelasi, & Cohen's Kappa
    cond_df = pd.DataFrame()
    overall_df = pd.DataFrame()
    kappa_df = pd.DataFrame()
    kappa_objects: Dict[str, Dict] = {}

    if not summary_df.empty:
        summary_df = sort_trials_df(enrich_summary_columns(summary_df))
        summary_df.to_csv(out_dir / "trial_summary.csv", index=False)

        cond_df = make_condition_summary(summary_df)
        cond_df.to_csv(out_dir / "condition_summary.csv", index=False)

        overall_df = make_overall_summary(summary_df, frames_df)
        overall_df.to_csv(out_dir / "overall_performance.csv", index=False)

        kappa_df, kappa_objects = compute_all_kappa_evaluations(summary_df)
        kappa_df.to_csv(out_dir / "kappa_agreement.csv", index=False)

        err_cols = [c for c in summary_df.columns if c.endswith("_abs_error") or c.endswith("_signed_error")]
        if err_cols:
            err_df = summary_df[["subject_id", "condition", "trial"] + err_cols].copy()
            err_df.to_csv(out_dir / "error_summary.csv", index=False)

        # HTML Reports
        summary_df.to_html(out_dir / "table_trial.html", index=False, float_format=lambda x: f"{x:.4f}")
        cond_df.to_html(out_dir / "table_condition.html", index=False, float_format=lambda x: f"{x:.4f}")
        overall_df.to_html(out_dir / "table_overall.html", index=False, float_format=lambda x: f"{x:.4f}")
        kappa_df.to_html(out_dir / "table_kappa.html", index=False, float_format=lambda x: f"{x:.4f}")

        # Generate Publication-Grade Statistical Plots
        for spec in PARAM_SPECS:
            scatter_plot(summary_df, spec, plot_dir / f"{spec['key']}_comparison.png")
            error_plot(summary_df, spec, plot_dir / f"{spec['key']}_error.png")
            bland_altman_plot(summary_df, spec, plot_dir / f"{spec['key']}_bland_altman.png")

        sqi_overview_plot(summary_df, plot_dir)
        sqi_vs_error_correlation_plot(summary_df, plot_dir / "sqi_vs_error_correlation.png")
        kappa_confusion_plot(kappa_objects, plot_dir / "kappa_confusion_matrix.png")

    # 2. Proses Frame SQM Dynamics
    if not frames_df.empty:
        frames_df.to_csv(out_dir / "sqm_frames.csv", index=False)
        frame_dynamics_plots(frames_df, summary_df, plot_dir)

    # 3. Proses Waveform 50 Hz & Quality Control (QC)
    qc_df = pd.DataFrame()
    if not wave_df.empty:
        wave_df.to_csv(out_dir / "waveform_all.csv", index=False)
        qc_df = waveform_qc(wave_df)
        qc_df.to_csv(out_dir / "waveform_qc.csv", index=False)
        qc_df.to_html(out_dir / "table_qc.html", index=False, float_format=lambda x: f"{x:.4f}")
        waveform_plots(wave_df, summary_df, plot_dir)

    # ============================================================
    # TERMINAL REPORT PRINTOUT
    # ============================================================
    print("\n" + "=" * 78)
    print("SQI PROTOTIPE FINAL - VALIDATION & STATISTICAL ANALYSIS COMPLETE")
    print("Metrics: MAE, RMSE, Bland-Altman LoA, Pearson r, Spearman rho, Cohen's Kappa")
    print("=" * 78)
    print(f"Input Log File      : {source_desc}")
    print(f"Output Directory    : {out_dir.resolve()}")
    print(f"Total Summary Rows  : {len(summary_df)}")
    print(f"Total SQM Frames    : {len(frames_df)}")
    print(f"Total 50Hz Samples  : {len(wave_df)}")

    if not summary_df.empty:
        print("\n[1] TRIAL SUMMARY (HR_TD, HR_PSD, REF & SQM METRICS):")
        disp_rows = []
        for _, r in summary_df.iterrows():
            td = safe_float(r.get("system_hr_td_bpm"))
            psd = safe_float(r.get("system_hr_psd_bpm"))
            ref = safe_float(r.get("ref_hr_bpm"))
            e_td = safe_float(r.get("hr_td_abs_error"))
            sc = safe_float(r.get("sc_pct"))
            sw = safe_float(r.get("std_width_bpm"))
            disp_rows.append({
                "Subject": r.get("subject_id"),
                "Condition": r.get("condition"),
                "Trial": r.get("trial"),
                "HR_TD (BPM)": f"{td:.1f}" if math.isfinite(td) else "NA",
                "HR_PSD (BPM)": f"{psd:.1f}" if math.isfinite(psd) else "NA",
                "Ref HR (BPM)": f"{ref:.1f}" if math.isfinite(ref) else "NA",
                "|Err TD|": f"{e_td:.2f}" if math.isfinite(e_td) else "NA",
                "SC (%)": f"{sc:.1f}" if math.isfinite(sc) else "NA",
                "STD-W (BPM)": f"{sw:.2f}" if math.isfinite(sw) else "NA",
                "Sys SQI": r.get("system_quality_3") or "NA",
            })
        print(pd.DataFrame(disp_rows).to_string(index=False))

    if not overall_df.empty:
        print("\n[2] OVERALL ACCURACY & CORRELATION PERFORMANCE (MAE, RMSE, r, rho):")
        perf_cols = [
            "short_name",
            "trials_N",
            "MAE",
            "RMSE",
            "bias_mean_error",
            "sd_of_error",
            "pearson_r",
            "r_squared",
            "spearman_rho",
        ]
        print(overall_df[perf_cols].to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    if not kappa_df.empty:
        print("\n[3] COHEN'S KAPPA AGREEMENT ANALYSIS (UNWEIGHTED & WEIGHTED KAPPA):")
        k_cols = [
            "evaluation_id",
            "n_pairs",
            "observed_agreement_pct",
            "cohen_kappa",
            "weighted_kappa_quadratic",
            "landis_koch_scale",
        ]
        print(kappa_df[k_cols].to_string(index=False, float_format=lambda v: f"{v:.4f}"))

    if not qc_df.empty:
        print("\n[4] WAVEFORM QUALITY CONTROL (60s @ 50 Hz = 3000 Samples):")
        print(qc_df.to_string(index=False))

    print("\nClinical & Statistical Reference Criteria:")
    print("  - Heart Rate (IEC 60601-2-27) : Absolute Error <= 5.0 BPM or <= 10%")
    print("  - Pearson / Spearman (r, rho) : > 0.80 Strong, > 0.90 Very Strong Linear/Monotonic Correlation")
    print("  - Cohen's Kappa (Landis-Koch) : 0.41-0.60 Moderate, 0.61-0.80 Substantial, 0.81-1.00 Almost Perfect")
    print("=" * 78 + "\n")


if __name__ == "__main__":
    main()
