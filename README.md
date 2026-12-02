# SKRIPSI-PPG-SIQNAL-QUALITY-METRIC
An ESP32-S3 and MAX30102-based Photoplethysmography (PPG) monitoring system for heart rate estimation and signal quality evaluation using Self-Consistency and STD-Width metrics.

# PPG Signal Quality Metric

This repository contains the source code and analysis tools developed for an undergraduate thesis project on Photoplethysmography (PPG) signal quality evaluation and Heart Rate (HR) estimation.

## Project Overview

The system uses the MAX30102 optical sensor and ESP32-S3 N16R8 microcontroller to acquire PPG signals and estimate heart rate.

Signal processing and quality evaluation include:

- Baseline Removal
- Bandpass Filtering
- Moving Maximum and Normalization
- Time-Domain HR Estimation
- Frequency-Domain Analysis using Power Spectral Density (PSD)
- Self-Consistency (SC)
- STD-Width

## Hardware

- ESP32-S3 N16R8
- MAX30102 PPG Sensor
- OLED Display

## Experimental Conditions

- Normal
- After Walking
- After Running

## Signal Quality Metrics

- Self-Consistency
- STD-Width

## Repository Structure

- `firmware/`: ESP32-S3 source code
- `analysis/`: Signal processing and data analysis scripts
- `data/`: Experimental datasets
- `results/`: Analysis outputs and visualizations
- `docs/`: System documentation

## Author

Nadya Qanita Nabila

## Project

Undergraduate Thesis – Computer Engineering

**Note:** Experimental data and source code are provided for academic and research purposes.
