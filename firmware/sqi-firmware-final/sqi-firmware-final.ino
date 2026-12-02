#include <Arduino.h>
#include <Wire.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "MAX30105.h"

#include <Adafruit_GFX.h>
#include <Adafruit_SSD1306.h>


// =============================================================
// 1. OLED
// =============================================================

#define SCREEN_WIDTH 128
#define SCREEN_HEIGHT 64
#define OLED_ADDR 0x3C

Adafruit_SSD1306 display(
  SCREEN_WIDTH,
  SCREEN_HEIGHT,
  &Wire,
  -1
);


// =============================================================
// 2. SENSOR OBJECT
// =============================================================

MAX30105 particleSensor;


// =============================================================
// 3. PIN + SAMPLING CONFIGURATION
// =============================================================

#define SDA_PIN 8
#define SCL_PIN 9

const float FS = 50.0f;
const uint32_t SAMPLE_RATE = 50;

// Rekam 62 detik: 2 detik pertama dibuang sebagai startup/warm-up.
// Analisis tetap memakai 60 detik (3000 sampel pada Fs=50 Hz).
const uint32_t DISCARD_SECONDS = 2;
const uint32_t RECORD_SECONDS = 60;
const uint32_t DISCARD_SAMPLES =
  (uint32_t)(FS * DISCARD_SECONDS);
const uint32_t TOTAL_SAMPLES =
  (uint32_t)(FS * RECORD_SECONDS);
const uint32_t ACQUISITION_SAMPLES =
  DISCARD_SAMPLES + TOTAL_SAMPLES;


// =============================================================
// 4. TIME-DOMAIN PREPROCESSING PARAMETERS
// =============================================================

// -------------------------------------------------------------
// Baseline removal
// 0.6 s x 50 Hz = 30 samples
// -------------------------------------------------------------

const float BASELINE_SEC = 0.6f;

const uint32_t BASELINE_WIN =
  (uint32_t)(BASELINE_SEC * FS);


// -------------------------------------------------------------
// Time-domain bandpass
// -------------------------------------------------------------

const float BANDPASS_LOW = 0.5f;
const float BANDPASS_HIGH = 3.5f;


// -------------------------------------------------------------
// Moving maximum
// 0.5 s x 50 Hz = 25 samples
// -------------------------------------------------------------

const float MOVMAX_SEC = 0.5f;

const uint32_t MOVMAX_WIN =
  (uint32_t)(MOVMAX_SEC * FS);


// -------------------------------------------------------------
// Peak threshold after normalization
// -------------------------------------------------------------

const float PEAK_THRESHOLD = 0.5f;


// -------------------------------------------------------------
// Physiological HR search range
// -------------------------------------------------------------

const float HR_MIN_BPM = 40.0f;
const float HR_MAX_BPM = 200.0f;


// =============================================================
// 5. FREQUENCY-DOMAIN PARAMETERS
// =============================================================

// -------------------------------------------------------------
// PSD window
// 30 s x 50 Hz = 1500 samples
// -------------------------------------------------------------

const float PSD_WINDOW_SEC = 30.0f;

const uint32_t PSD_N =
  (uint32_t)(PSD_WINDOW_SEC * FS);


// -------------------------------------------------------------
// Hop
// 7.5 s x 50 Hz = 375 samples
//
// This is used only to obtain several PSD estimates
// over the 60-second recording.
// -------------------------------------------------------------

const float PSD_HOP_SEC = 7.5f;

const uint32_t PSD_HOP =
  (uint32_t)(PSD_HOP_SEC * FS);


// -------------------------------------------------------------
// FFT size
//
// 1500 actual samples
// 2048-point FFT
// remaining points = zero padding
// -------------------------------------------------------------

const uint32_t FFT_N = 2048;


// -------------------------------------------------------------
// Maximum number of PSD frames
//
// For 60 s:
// frame starts = 0, 7.5, 15, 22.5, 30
// total = 5 frames
// -------------------------------------------------------------

const uint32_t MAX_FREQ_FRAMES = 32;


// =============================================================
// 6. SQM PARAMETERS
// =============================================================

// -------------------------------------------------------------
// Self-consistency tolerance
//
// Following McLean-style self-consistency definition:
// agreement if difference <= 10 BPM.
// -------------------------------------------------------------

const float SELF_CONSISTENCY_TOLERANCE_BPM = 10.0f;


// -------------------------------------------------------------
// Maximum number of detected beats
// -------------------------------------------------------------

const uint32_t MAX_BEATS = 1000;


// =============================================================
// 7. LARGE BUFFERS
// =============================================================

// All large buffers are allocated in PSRAM.

int32_t *rawPPG = nullptr;


// -------------------------------------------------------------
// Time-domain signals
// ------------------------------------------------------------

float *v = nullptr;                  // baseline-free signal
float *z = nullptr;                  // bandpass output
float *movingMaximumSignal = nullptr;
float *w = nullptr;                  // normalized signal


// -------------------------------------------------------------
// Time-domain HR
// -------------------------------------------------------------

uint32_t *peakIndices = nullptr;

float *hrRaw = nullptr;
float *hrClean = nullptr;
float *hrMean40 = nullptr;


// -------------------------------------------------------------
// 40-beat robust statistics
// -------------------------------------------------------------

float *hrMedian40 = nullptr;
float *hrMAD40 = nullptr;
float *hrScaledMAD40 = nullptr;
float *hrOutlierLimit40 = nullptr;

bool *hrIsOutlier = nullptr;


// -------------------------------------------------------------
// FFT / PSD
// -------------------------------------------------------------

float *fftReal = nullptr;
float *fftImag = nullptr;

// +1 because Nyquist bin is also part of one-sided PSD.
// We mainly use bins corresponding to 40-200 BPM.
float *powerSpectrum = nullptr;


// -------------------------------------------------------------
// Frequency-domain HR
// -------------------------------------------------------------

float *frequencyHR = nullptr;
float *frequencyPeakHz = nullptr;


// -------------------------------------------------------------
// Time-domain HR aligned with PSD frame
// -------------------------------------------------------------

float *frequencyTimeHR = nullptr;


// -------------------------------------------------------------
// Self-consistency
// -------------------------------------------------------------

float *selfConsistencyDifference = nullptr;
bool *selfConsistencyAgreement = nullptr;


// -------------------------------------------------------------
// PSD peak width
// -------------------------------------------------------------

float *psdPeakWidthHz = nullptr;
float *psdPeakWidthBPM = nullptr;


// =============================================================
// 8. BIQUAD FILTER STRUCTURE
// =============================================================

struct Biquad {

  float b0;
  float b1;
  float b2;

  float a1;
  float a2;

  float x1;
  float x2;

  float y1;
  float y2;

  void reset() {

    x1 = 0.0f;
    x2 = 0.0f;

    y1 = 0.0f;
    y2 = 0.0f;
  }

  float process(float x) {

    float y =
      b0 * x
      + b1 * x1
      + b2 * x2
      - a1 * y1
      - a2 * y2;

    x2 = x1;
    x1 = x;

    y2 = y1;
    y1 = y;

    return y;
  }
};


Biquad highpassFilter;
Biquad lowpassFilter;


// =============================================================
// 9. FUNCTION PROTOTYPES
// =============================================================

void displayAcquisition();
void displayHR(float bpm);

void removeBaseline();
void bandpassFilter();
void calculateMovingMaximum();
void normalizeSignal();

uint32_t detectPeaks();

void calculateRawHR(
  uint32_t beatCount
);

float calculateMedian(
  float *array,
  uint32_t count
);

void removeHROutliers(
  uint32_t beatCount
);

void calculate40BeatMean(
  uint32_t beatCount
);

void performFFT(
  float *real,
  float *imag,
  uint32_t n
);

float hammingWindow(
  uint32_t n,
  uint32_t length
);

bool acquireRawPPG();

void printAcquisitionSummary();
void printCleanedPPG();
void waitBeforeAnalysis();

void printTimeDomainResults(
  uint32_t beatCount
);

void printFinal40BeatSummary(
  uint32_t beatCount
);


// -------------------------------------------------------------
// Frequency domain
// -------------------------------------------------------------

float interpolateTimeDomainHR(
  float timeSec,
  uint32_t beatCount
);

float interpolateCrossingFrequency(
  float f1,
  float p1,
  float f2,
  float p2,
  float targetPower
);

float calculatePSDPeakWidthHz(
  uint32_t minBin,
  uint32_t maxBin,
  uint32_t peakBin
);

float calculateFrequencyHR(
  uint32_t frameStart,
  float *peakFrequencyHz,
  float *peakWidthHz
);

void processFrequencyDomain(
  uint32_t beatCount
);


// -------------------------------------------------------------
// SQM
// -------------------------------------------------------------

float calculateSelfConsistency(
  uint32_t frameCount
);

float calculateSTD(
  float *values,
  uint32_t count
);

void calculateSQM(
  uint32_t beatCount,
  uint32_t frameCount
);

void printSQMResults(
  uint32_t frameCount
);


// =============================================================
// 10. PSRAM MEMORY ALLOCATION
// =============================================================

void *allocatePSRAM(
  size_t bytes,
  const char *name
) {

  void *ptr = ps_malloc(bytes);

  if (ptr == nullptr) {

    Serial.print("FAILED PSRAM allocation: ");
    Serial.println(name);

    return nullptr;
  }

  Serial.print("Allocated ");
  Serial.print(name);
  Serial.print(" = ");
  Serial.print((float)bytes / 1024.0f, 1);
  Serial.println(" KB");

  return ptr;
}


// -------------------------------------------------------------

bool allocateAllBuffers() {

  Serial.println();
  Serial.println("======================================");
  Serial.println("PSRAM MEMORY CHECK");
  Serial.println("======================================");

  if (!psramFound()) {

    Serial.println("ERROR:");
    Serial.println("PSRAM tidak terdeteksi.");
    Serial.println();

    Serial.println("Arduino IDE:");
    Serial.println("Board = ESP32S3 Dev Module");
    Serial.println("PSRAM = OPI PSRAM");

    return false;
  }

  Serial.print("PSRAM total = ");
  Serial.print(
    (float)ESP.getPsramSize() / 1024.0f,
    1
  );
  Serial.println(" KB");

  Serial.print("PSRAM free sebelum allocation = ");
  Serial.print(
    (float)ESP.getFreePsram() / 1024.0f,
    1
  );
  Serial.println(" KB");


  // -----------------------------------------------------------
  // Raw + time-domain
  // -----------------------------------------------------------

  rawPPG =
    (int32_t *)allocatePSRAM(
      (size_t)TOTAL_SAMPLES * sizeof(int32_t),
      "rawPPG"
    );

  v =
    (float *)allocatePSRAM(
      (size_t)TOTAL_SAMPLES * sizeof(float),
      "v"
    );

  z =
    (float *)allocatePSRAM(
      (size_t)TOTAL_SAMPLES * sizeof(float),
      "z"
    );

  movingMaximumSignal =
    (float *)allocatePSRAM(
      (size_t)TOTAL_SAMPLES * sizeof(float),
      "movingMaximumSignal"
    );

  w =
    (float *)allocatePSRAM(
      (size_t)TOTAL_SAMPLES * sizeof(float),
      "w"
    );


  // -----------------------------------------------------------
  // HR
  // -----------------------------------------------------------

  peakIndices =
    (uint32_t *)allocatePSRAM(
      (size_t)MAX_BEATS * sizeof(uint32_t),
      "peakIndices"
    );

  hrRaw =
    (float *)allocatePSRAM(
      (size_t)MAX_BEATS * sizeof(float),
      "hrRaw"
    );

  hrClean =
    (float *)allocatePSRAM(
      (size_t)MAX_BEATS * sizeof(float),
      "hrClean"
    );

  hrMean40 =
    (float *)allocatePSRAM(
      (size_t)MAX_BEATS * sizeof(float),
      "hrMean40"
    );

  hrMedian40 =
    (float *)allocatePSRAM(
      (size_t)MAX_BEATS * sizeof(float),
      "hrMedian40"
    );

  hrMAD40 =
    (float *)allocatePSRAM(
      (size_t)MAX_BEATS * sizeof(float),
      "hrMAD40"
    );

  hrScaledMAD40 =
    (float *)allocatePSRAM(
      (size_t)MAX_BEATS * sizeof(float),
      "hrScaledMAD40"
    );

  hrOutlierLimit40 =
    (float *)allocatePSRAM(
      (size_t)MAX_BEATS * sizeof(float),
      "hrOutlierLimit40"
    );

  hrIsOutlier =
    (bool *)allocatePSRAM(
      (size_t)MAX_BEATS * sizeof(bool),
      "hrIsOutlier"
    );


  // -----------------------------------------------------------
  // FFT / PSD
  // -----------------------------------------------------------

  fftReal =
    (float *)allocatePSRAM(
      (size_t)FFT_N * sizeof(float),
      "fftReal"
    );

  fftImag =
    (float *)allocatePSRAM(
      (size_t)FFT_N * sizeof(float),
      "fftImag"
    );

  powerSpectrum =
    (float *)allocatePSRAM(
      (size_t)(FFT_N / 2 + 1) * sizeof(float),
      "powerSpectrum"
    );


  // -----------------------------------------------------------
  // Frequency-domain + SQM
  // -----------------------------------------------------------

  frequencyHR =
    (float *)allocatePSRAM(
      (size_t)MAX_FREQ_FRAMES * sizeof(float),
      "frequencyHR"
    );

  frequencyPeakHz =
    (float *)allocatePSRAM(
      (size_t)MAX_FREQ_FRAMES * sizeof(float),
      "frequencyPeakHz"
    );

  frequencyTimeHR =
    (float *)allocatePSRAM(
      (size_t)MAX_FREQ_FRAMES * sizeof(float),
      "frequencyTimeHR"
    );

  selfConsistencyDifference =
    (float *)allocatePSRAM(
      (size_t)MAX_FREQ_FRAMES * sizeof(float),
      "selfConsistencyDifference"
    );

  selfConsistencyAgreement =
    (bool *)allocatePSRAM(
      (size_t)MAX_FREQ_FRAMES * sizeof(bool),
      "selfConsistencyAgreement"
    );

  psdPeakWidthHz =
    (float *)allocatePSRAM(
      (size_t)MAX_FREQ_FRAMES * sizeof(float),
      "psdPeakWidthHz"
    );

  psdPeakWidthBPM =
    (float *)allocatePSRAM(
      (size_t)MAX_FREQ_FRAMES * sizeof(float),
      "psdPeakWidthBPM"
    );


  bool success =
    rawPPG != nullptr &&
    v != nullptr &&
    z != nullptr &&
    movingMaximumSignal != nullptr &&
    w != nullptr &&
    peakIndices != nullptr &&
    hrRaw != nullptr &&
    hrClean != nullptr &&
    hrMean40 != nullptr &&
    hrMedian40 != nullptr &&
    hrMAD40 != nullptr &&
    hrScaledMAD40 != nullptr &&
    hrOutlierLimit40 != nullptr &&
    hrIsOutlier != nullptr &&
    fftReal != nullptr &&
    fftImag != nullptr &&
    powerSpectrum != nullptr &&
    frequencyHR != nullptr &&
    frequencyPeakHz != nullptr &&
    frequencyTimeHR != nullptr &&
    selfConsistencyDifference != nullptr &&
    selfConsistencyAgreement != nullptr &&
    psdPeakWidthHz != nullptr &&
    psdPeakWidthBPM != nullptr;


  Serial.print("PSRAM free setelah allocation = ");
  Serial.print(
    (float)ESP.getFreePsram() / 1024.0f,
    1
  );
  Serial.println(" KB");


  if (!success) {

    Serial.println(
      "ERROR: tidak semua buffer berhasil dialokasikan."
    );

  } else {

    Serial.println(
      "Semua buffer berhasil dialokasikan ke PSRAM."
    );
  }

  return success;
}


// =============================================================
// 11. BIQUAD COEFFICIENTS
// =============================================================

Biquad makeLowpass(
  float fc,
  float fs
) {

  Biquad q;

  const float Q = 0.70710678f;

  float w0 =
    2.0f * PI * fc / fs;

  float c = cosf(w0);
  float s = sinf(w0);

  float alpha =
    s / (2.0f * Q);

  float b0 =
    (1.0f - c) / 2.0f;

  float b1 =
    1.0f - c;

  float b2 =
    (1.0f - c) / 2.0f;

  float a0 =
    1.0f + alpha;

  float a1 =
    -2.0f * c;

  float a2 =
    1.0f - alpha;

  q.b0 = b0 / a0;
  q.b1 = b1 / a0;
  q.b2 = b2 / a0;

  q.a1 = a1 / a0;
  q.a2 = a2 / a0;

  q.reset();

  return q;
}


// -------------------------------------------------------------

Biquad makeHighpass(
  float fc,
  float fs
) {

  Biquad q;

  const float Q = 0.70710678f;

  float w0 =
    2.0f * PI * fc / fs;

  float c = cosf(w0);
  float s = sinf(w0);

  float alpha =
    s / (2.0f * Q);

  float b0 =
    (1.0f + c) / 2.0f;

  float b1 =
    -(1.0f + c);

  float b2 =
    (1.0f + c) / 2.0f;

  float a0 =
    1.0f + alpha;

  float a1 =
    -2.0f * c;

  float a2 =
    1.0f - alpha;

  q.b0 = b0 / a0;
  q.b1 = b1 / a0;
  q.b2 = b2 / a0;

  q.a1 = a1 / a0;
  q.a2 = a2 / a0;

  q.reset();

  return q;
}


// =============================================================
// 12. RAW PPG ACQUISITION
// =============================================================

bool acquireRawPPG() {

  Serial.println();
  Serial.println("RAW PPG ACQUISITION");
  Serial.println("MAX30102 IR | Fs = 50 Hz");
  Serial.println("One channel only.");
  Serial.println("Place finger on sensor.");
  Serial.println("Acquisition starts in 3 seconds.");

  displayAcquisition();

  delay(3000);

  particleSensor.clearFIFO();

  Serial.print("Warm-up samples discarded: ");
  Serial.println(DISCARD_SAMPLES);
  Serial.print("Samples retained for analysis: ");
  Serial.println(TOTAL_SAMPLES);
  Serial.print("Total samples to acquire: ");
  Serial.println(ACQUISITION_SAMPLES);

  uint32_t acquiredCount = 0;
  uint32_t storedCount = 0;

  // Ambil 100 sampel pertama (2 detik) tetapi jangan masukkan ke buffer analisis.
  // Setelah itu simpan 3000 sampel berikutnya agar durasi analisis tetap 60 detik.
  while (acquiredCount < ACQUISITION_SAMPLES) {
    particleSensor.check();

    while (particleSensor.available() && acquiredCount < ACQUISITION_SAMPLES) {
      long irValue = particleSensor.getFIFOIR();

      if (acquiredCount >= DISCARD_SAMPLES && storedCount < TOTAL_SAMPLES) {
        rawPPG[storedCount] = (int32_t)irValue;
        // Serial output berisi hanya sampel yang dipakai untuk analisis.
        Serial.println(irValue);
        storedCount++;
      }

      acquiredCount++;
      particleSensor.nextSample();
    }
  }

  Serial.flush();
  return (acquiredCount == ACQUISITION_SAMPLES && storedCount == TOTAL_SAMPLES);
}


// =============================================================
// 13. ACQUISITION SUMMARY
// =============================================================

void printAcquisitionSummary() {

  Serial.println();
  Serial.println(
    "=============================================================="
  );

  Serial.println(
    "ACQUISITION + SYSTEM CONFIGURATION"
  );

  Serial.println(
    "=============================================================="
  );


  Serial.print("Sensor                      : MAX30102");
  Serial.println();

  Serial.print("MCU                         : ESP32-S3 N16R8");
  Serial.println();

  Serial.print("I2C SDA                     : GPIO ");
  Serial.println(SDA_PIN);

  Serial.print("I2C SCL                     : GPIO ");
  Serial.println(SCL_PIN);

  Serial.print("I2C clock                   : 400 kHz");
  Serial.println();

  Serial.print("PPG channel                 : IR");
  Serial.println();

  Serial.print("Sampling rate (Fs)          : ");
  Serial.print(FS, 1);
  Serial.println(" Hz");

  Serial.print("Sample interval             : ");
  Serial.print(1.0f / FS, 6);
  Serial.println(" s");

  Serial.print("Total samples               : ");
  Serial.println(TOTAL_SAMPLES);

  Serial.print("Recording duration          : ");
  Serial.print(
    (float)TOTAL_SAMPLES / FS,
    3
  );
  Serial.println(" s");


  Serial.println();
  Serial.println("MAX30102 CONFIGURATION");

  Serial.println(
    "Mode                        : Red + IR"
  );

  Serial.println(
    "Sample average              : 1"
  );

  Serial.print(
    "Sensor sample rate          : "
  );
  Serial.print(SAMPLE_RATE);
  Serial.println(" Hz");

  Serial.println(
    "Pulse width                 : 411 us"
  );

  Serial.println(
    "ADC range setting           : 4096"
  );

  Serial.println(
    "ADC conversion              : internal MAX30102"
  );

  Serial.println(
    "ESP32 analogRead()          : NOT USED"
  );


  Serial.println();
  Serial.println("TIME-DOMAIN CONFIGURATION");

  Serial.print(
    "Baseline moving mean        : "
  );
  Serial.print(BASELINE_SEC, 2);
  Serial.print(" s = ");
  Serial.print(BASELINE_WIN);
  Serial.println(" samples");

  Serial.print(
    "Time-domain bandpass        : "
  );
  Serial.print(BANDPASS_LOW, 2);
  Serial.print(" - ");
  Serial.print(BANDPASS_HIGH, 2);
  Serial.println(" Hz");

  Serial.print(
    "Moving maximum              : "
  );
  Serial.print(MOVMAX_SEC, 2);
  Serial.print(" s = ");
  Serial.print(MOVMAX_WIN);
  Serial.println(" samples");

  Serial.print(
    "Peak threshold              : > "
  );
  Serial.println(PEAK_THRESHOLD, 2);

  Serial.print(
    "HR valid range              : "
  );
  Serial.print(HR_MIN_BPM, 1);
  Serial.print(" - ");
  Serial.print(HR_MAX_BPM, 1);
  Serial.println(" BPM");

  Serial.println(
    "HR outlier window           : 40 beats"
  );

  Serial.println(
    "Outlier rule                : 3 x scaled MAD"
  );


  Serial.println();
  Serial.println("FREQUENCY-DOMAIN CONFIGURATION");

  Serial.print(
    "PSD window                  : "
  );
  Serial.print(PSD_WINDOW_SEC, 1);
  Serial.print(" s = ");
  Serial.print(PSD_N);
  Serial.println(" samples");

  Serial.print(
    "PSD hop                    : "
  );
  Serial.print(PSD_HOP_SEC, 1);
  Serial.print(" s = ");
  Serial.print(PSD_HOP);
  Serial.println(" samples");

  Serial.print(
    "FFT size                    : "
  );
  Serial.println(FFT_N);

  Serial.println(
    "Window function             : Hamming"
  );

  Serial.println(
    "PSD method                  : Modified periodogram"
  );

  Serial.println(
    "PSD normalization           : 1 / (Fs x sum(w^2))"
  );

  Serial.println(
    "Peak search                 : 40 - 200 BPM"
  );

  Serial.println(
    "Frequency -> HR             : Hz x 60"
  );

  Serial.println(
    "Peak width                  : Half-power bandwidth / FWHM"
  );

  Serial.println(
    "STD-Width unit              : Hz and BPM-equivalent"
  );


  Serial.println();
  Serial.println(
    "SQM CONFIGURATION"
  );

  Serial.println(
    "Self-consistency tolerance  : <= 10 BPM"
  );

  Serial.println(
    "Self-consistency output     : percentage of agreeing frames"
  );

  Serial.println(
    "STD-Width                   : sample standard deviation of PSD peak width"
  );


  Serial.println();
  Serial.println(
    "Time relation: t[n] = n / Fs"
  );

  Serial.println(
    "At Fs = 50 Hz, 1 sample = 0.02 s."
  );

  Serial.println(
    "Raw PPG is digital data read from the MAX30102 internal ADC."
  );
}


// =============================================================
// 14. CLEANED / BASELINE-FREE PPG
// =============================================================

void printCleanedPPG() {

  Serial.println();
  Serial.println(
    "CLEANED PPG / BASELINE-FREE PPG"
  );

  Serial.println(
    "v[n] = rawPPG[n] - local baseline[n]"
  );

  Serial.println(
    "Starting cleaned PPG plot in 2 seconds."
  );

  delay(2000);


  for (
    uint32_t i = 0;
    i < TOTAL_SAMPLES;
    i++
  ) {

    Serial.println(
      v[i],
      4
    );
  }

  Serial.flush();

  Serial.println();
  Serial.println(
    "CLEANED PPG PLOT FINISHED."
  );
}


// =============================================================
// 15. WAIT BEFORE ANALYSIS
// =============================================================

void waitBeforeAnalysis() {

  Serial.println();
  Serial.println(
    "======================================"
  );

  Serial.println(
    "PLOTTER STAGE FINISHED"
  );

  Serial.println(
    "======================================"
  );

  Serial.println(
    "Now stop Serial Plotter."
  );

  Serial.println(
    "Open Serial Monitor at 115200 baud."
  );

  Serial.println(
    "Processing will start in 10 seconds."
  );

  Serial.println(
    "======================================"
  );

  delay(10000);
}


// =============================================================
// 16. BASELINE REMOVAL
// =============================================================
//
// Baseline is estimated using local moving mean.
//
// B[n] = local moving mean
//
// v[n] = rawPPG[n] - B[n]
//
// At Fs = 50 Hz:
// 0.6 s = 30 samples
// =============================================================

void removeBaseline() {
  // Gunakan tepat BASELINE_WIN sampel untuk bagian interior.
  // Untuk 30 sampel: 15 sampel di kiri dan 14 di kanan.
  const uint32_t left = BASELINE_WIN / 2;
  const uint32_t right = BASELINE_WIN - left - 1;

  for (uint32_t i = 0; i < TOTAL_SAMPLES; i++) {
    const uint32_t start = (i >= left) ? i - left : 0;
    const uint32_t end = min(TOTAL_SAMPLES - 1, i + right);

    double sum = 0.0;
    uint32_t count = 0;
    for (uint32_t j = start; j <= end; j++) {
      sum += rawPPG[j];
      count++;
    }

    const float baseline = (count > 0) ? (float)(sum / count) : (float)rawPPG[i];
    v[i] = (float)rawPPG[i] - baseline;
  }
}


// =============================================================
// 17. TIME DOMAIN - BANDPASS
// =============================================================
//
// v[n]
//   -> HPF 0.5 Hz
//   -> LPF 3.5 Hz
//   -> z[n]
//
// This part is intentionally kept as in the existing
// time-domain pipeline.
// =============================================================

void bandpassFilter() {

  Serial.println();
  Serial.println("TIME DOMAIN");
  Serial.println(
    "STEP 2: BANDPASS 0.5-3.5 Hz"
  );


  highpassFilter =
    makeHighpass(
      BANDPASS_LOW,
      FS
    );


  lowpassFilter =
    makeLowpass(
      BANDPASS_HIGH,
      FS
    );


  highpassFilter.reset();
  lowpassFilter.reset();


  for (
    uint32_t i = 0;
    i < TOTAL_SAMPLES;
    i++
  ) {

    float hp =
      highpassFilter.process(
        v[i]
      );

    float bp =
      lowpassFilter.process(
        hp
      );

    z[i] = bp;
  }
}


// =============================================================
// 18. MOVING MAXIMUM 0.5 s
// =============================================================

void calculateMovingMaximum() {

  Serial.println(
    "STEP 3: MOVING MAXIMUM 0.5 s"
  );


  const uint32_t half =
    MOVMAX_WIN / 2;


  for (
    uint32_t i = 0;
    i < TOTAL_SAMPLES;
    i++
  ) {

    uint32_t start =
      (i > half)
      ? i - half
      : 0;


    uint32_t end =
      min(
        TOTAL_SAMPLES - 1,
        i + half
      );


    // Gunakan skala amplitudo positif (maksimum nilai absolut).
    // Ini mencegah pembagian dengan envelope negatif yang membalik tanda sinyal.
    float maximumAbs = fabsf(z[start]);

    for (uint32_t j = start + 1; j <= end; j++) {
      const float amplitude = fabsf(z[j]);
      if (amplitude > maximumAbs) {
        maximumAbs = amplitude;
      }
    }

    movingMaximumSignal[i] = maximumAbs;
  }
}


// =============================================================
// 19. NORMALIZATION
// =============================================================

void normalizeSignal() {

  Serial.println(
    "STEP 4: NORMALIZATION"
  );


  for (
    uint32_t i = 0;
    i < TOTAL_SAMPLES;
    i++
  ) {

    const float denominator = movingMaximumSignal[i];

    // Skala harus positif dan cukup besar; jika tidak, hasil dibuat nol.
    if (!isfinite(denominator) || denominator < 1e-6f) {
      w[i] = 0.0f;
    } else {
      w[i] = z[i] / denominator;
    }


    if (!isfinite(w[i])) {

      w[i] = 0.0f;
    }
  }
}


// =============================================================
// 20. PEAK DETECTION > 0.5
// =============================================================

uint32_t detectPeaks() {
  Serial.println("STEP 5: LOCAL PEAK DETECTION > 0.5");

  uint32_t beatCount = 0;
  const uint32_t minDistance = (uint32_t)(0.3f * FS + 0.5f);

  // Cari puncak lokal pada seluruh sinyal, bukan satu maksimum per blok 0,5 s.
  // Kondisi w[i] > w[i-1] dan w[i] >= w[i+1] menangani plateau tanpa
  // menghitung beberapa sampel datar sebagai peak terpisah.
  for (uint32_t i = 1; i + 1 < TOTAL_SAMPLES; i++) {
    if (!isfinite(w[i]) || !isfinite(w[i - 1]) || !isfinite(w[i + 1])) {
      continue;
    }

    const bool isLocalPeak = (w[i] > w[i - 1]) && (w[i] >= w[i + 1]);
    if (!isLocalPeak || w[i] <= PEAK_THRESHOLD) {
      continue;
    }

    if (beatCount == 0) {
      if (beatCount < MAX_BEATS) {
        peakIndices[beatCount++] = i;
      }
      continue;
    }

    const uint32_t previousIndex = peakIndices[beatCount - 1];
    if (i - previousIndex >= minDistance) {
      if (beatCount < MAX_BEATS) {
        peakIndices[beatCount++] = i;
      }
    } else {
      // Jika dua kandidat terlalu berdekatan, simpan kandidat yang lebih tinggi.
      // Ini mengurangi double-detection tanpa membuang peak yang lebih kuat.
      if (w[i] > w[previousIndex]) {
        peakIndices[beatCount - 1] = i;
      }
    }
  }

  Serial.print("Detected local peaks = ");
  Serial.println(beatCount);
  return beatCount;
}


// =============================================================
// 21. IBI -> HEART RATE
// =============================================================
//
// IBI = difference between consecutive systolic peaks
//
// IBI = sample difference / Fs
//
// HR = 60 / IBI
// =============================================================

void calculateRawHR(
  uint32_t beatCount
) {

  Serial.println(
    "STEP 6: IBI -> HR"
  );


  for (
    uint32_t k = 0;
    k < beatCount;
    k++
  ) {

    hrRaw[k] = NAN;
  }


  for (
    uint32_t k = 1;
    k < beatCount;
    k++
  ) {

    uint32_t difference =
      peakIndices[k]
      - peakIndices[k - 1];


    if (difference == 0) {
      continue;
    }


    float ibi =
      (float)difference
      / FS;


    float bpm =
      60.0f / ibi;


    if (
      bpm >= HR_MIN_BPM &&
      bpm <= HR_MAX_BPM
    ) {

      hrRaw[k] =
        bpm;
    }
  }
}


// =============================================================
// 22. MEDIAN
// =============================================================

float calculateMedian(
  float *array,
  uint32_t count
) {

  if (count == 0) {
    return NAN;
  }


  // Insertion sort.
  for (
    uint32_t i = 1;
    i < count;
    i++
  ) {

    float key =
      array[i];

    int32_t j =
      (int32_t)i - 1;


    while (
      j >= 0 &&
      array[j] > key
    ) {

      array[j + 1] =
        array[j];

      j--;
    }


    array[j + 1] =
      key;
  }


  if (count % 2 == 1) {

    return array[count / 2];

  } else {

    return 0.5f *
      (
        array[count / 2 - 1]
        +
        array[count / 2]
      );
  }
}


// =============================================================
// 23. 40-BEAT MEDIAN/MAD
// =============================================================

void removeHROutliers(
  uint32_t beatCount
) {

  Serial.println(
    "STEP 7: 40-BEAT MEDIAN/MAD"
  );


  float *temporary =
    (float *)malloc(
      MAX_BEATS * sizeof(float)
    );

  float *deviation =
    (float *)malloc(
      MAX_BEATS * sizeof(float)
    );


  if (
    temporary == nullptr ||
    deviation == nullptr
  ) {

    Serial.println(
      "ERROR: temporary HR memory failed."
    );

    free(temporary);
    free(deviation);

    return;
  }


  for (
    uint32_t k = 0;
    k < beatCount;
    k++
  ) {

    hrClean[k] =
      hrRaw[k];

    hrMean40[k] =
      NAN;

    hrMedian40[k] =
      NAN;

    hrMAD40[k] =
      NAN;

    hrScaledMAD40[k] =
      NAN;

    hrOutlierLimit40[k] =
      NAN;

    hrIsOutlier[k] =
      false;
  }


  /*
    40-beat robust outlier handling:

      moving median
      -> MAD
      -> scaled MAD
      -> outlier if:

         |HR - median| > 3 x scaled MAD
  */


  for (
    uint32_t k = 1;
    k < beatCount;
    k++
  ) {

    const uint32_t WINDOW = 40;


    uint32_t start =
      (k >= WINDOW / 2)
      ? k - WINDOW / 2
      : 0;


    uint32_t end =
      min(
        beatCount - 1,
        k + WINDOW / 2
      );


    uint32_t count = 0;


    for (
      uint32_t i = start;
      i <= end;
      i++
    ) {

      if (
        isfinite(hrRaw[i])
      ) {

        temporary[count] =
          hrRaw[i];

        count++;
      }
    }


    if (
      count == 0 ||
      !isfinite(hrRaw[k])
    ) {

      hrClean[k] = NAN;

      hrMedian40[k] = NAN;
      hrMAD40[k] = NAN;
      hrScaledMAD40[k] = NAN;
      hrOutlierLimit40[k] = NAN;

      hrIsOutlier[k] = false;

      continue;
    }


    float median =
      calculateMedian(
        temporary,
        count
      );


    for (
      uint32_t i = 0;
      i < count;
      i++
    ) {

      deviation[i] =
        fabsf(
          temporary[i]
          - median
        );
    }


    float MAD =
      calculateMedian(
        deviation,
        count
      );


    float scaledMAD =
      1.4826f * MAD;


    float outlierLimit =
      3.0f * scaledMAD;


    bool isOutlier =
      (
        scaledMAD > 1e-6f &&
        fabsf(
          hrRaw[k] - median
        ) > outlierLimit
      );


    hrMedian40[k] =
      median;

    hrMAD40[k] =
      MAD;

    hrScaledMAD40[k] =
      scaledMAD;

    hrOutlierLimit40[k] =
      outlierLimit;

    hrIsOutlier[k] =
      isOutlier;


    if (isOutlier) {

      hrClean[k] =
        NAN;

    } else {

      hrClean[k] =
        hrRaw[k];
    }
  }


  free(temporary);
  free(deviation);
}


// =============================================================
// 24. 40-BEAT MOVING MEAN
// =============================================================

void calculate40BeatMean(
  uint32_t beatCount
) {

  Serial.println(
    "STEP 8: 40-BEAT MOVING MEAN"
  );


  for (
    uint32_t k = 0;
    k < beatCount;
    k++
  ) {

    uint32_t start =
      (k >= 19)
      ? k - 19
      : 0;


    uint32_t end =
      min(
        beatCount - 1,
        k + 20
      );


    double sum = 0.0;
    uint32_t count = 0;


    for (
      uint32_t i = start;
      i <= end;
      i++
    ) {

      if (
        isfinite(hrClean[i])
      ) {

        sum +=
          hrClean[i];

        count++;
      }
    }


    if (count > 0) {

      hrMean40[k] =
        (float)(
          sum / count
        );

    } else {

      hrMean40[k] =
        NAN;
    }
  }
}


// =============================================================
// 25. HAMMING WINDOW
// =============================================================

float hammingWindow(
  uint32_t n,
  uint32_t length
) {

  if (length <= 1) {
    return 1.0f;
  }


  return
    0.54f
    -
    0.46f *
    cosf(
      2.0f * PI *
      n /
      (float)(length - 1)
    );
}


// =============================================================
// 26. FFT
// =============================================================
//
// In-place radix-2 FFT.
//
// Input:
//   real
//   imag
//
// 1500 real samples are inserted into
// a 2048-point FFT.
// Remaining samples = zero padding.
// =============================================================

void performFFT(
  float *real,
  float *imag,
  uint32_t n
) {

  // -----------------------------------------------------------
  // Bit reversal
  // -----------------------------------------------------------

  uint32_t j = 0;


  for (
    uint32_t i = 1;
    i < n;
    i++
  ) {

    uint32_t bit =
      n >> 1;


    while (j & bit) {

      j ^= bit;
      bit >>= 1;
    }


    j ^= bit;


    if (i < j) {

      float temp =
        real[i];

      real[i] =
        real[j];

      real[j] =
        temp;


      temp =
        imag[i];

      imag[i] =
        imag[j];

      imag[j] =
        temp;
    }
  }


  // -----------------------------------------------------------
  // FFT butterfly stages
  // -----------------------------------------------------------

  for (
    uint32_t length = 2;
    length <= n;
    length <<= 1
  ) {

    float angle =
      -2.0f *
      PI /
      (float)length;


    float wRealStep =
      cosf(angle);

    float wImagStep =
      sinf(angle);


    for (
      uint32_t start = 0;
      start < n;
      start += length
    ) {

      float wReal =
        1.0f;

      float wImag =
        0.0f;


      for (
        uint32_t k = 0;
        k < length / 2;
        k++
      ) {

        uint32_t even =
          start + k;

        uint32_t odd =
          start +
          k +
          length / 2;


        float oddReal =
          real[odd] *
          wReal
          -
          imag[odd] *
          wImag;


        float oddImag =
          real[odd] *
          wImag
          +
          imag[odd] *
          wReal;


        float evenReal =
          real[even];

        float evenImag =
          imag[even];


        real[even] =
          evenReal +
          oddReal;

        imag[even] =
          evenImag +
          oddImag;


        real[odd] =
          evenReal -
          oddReal;

        imag[odd] =
          evenImag -
          oddImag;


        float nextWReal =
          wReal *
          wRealStep
          -
          wImag *
          wImagStep;


        float nextWImag =
          wReal *
          wImagStep
          +
          wImag *
          wRealStep;


        wReal =
          nextWReal;

        wImag =
          nextWImag;
      }
    }
  }
}


// =============================================================
// 27. INTERPOLATION HR TIME DOMAIN
// =============================================================
//
// The PSD HR is associated with the center of each
// 30-second PSD window.
//
// The time-domain HR is defined at systolic peak timestamps.
//
// Therefore, to compare both domains, the time-domain
// HR is linearly interpolated at the PSD frame center.
//
// This implements the "align timestamps" step.
// =============================================================

float interpolateTimeDomainHR(
  float timeSec,
  uint32_t beatCount
) {

  if (beatCount < 2) {
    return NAN;
  }


  bool foundPrevious = false;
  bool foundNext = false;


  float tPrev = 0.0f;
  float hrPrev = NAN;

  float tNext = 0.0f;
  float hrNext = NAN;


  // -----------------------------------------------------------
  // Find valid HR point immediately before timeSec.
  // -----------------------------------------------------------

  for (
    uint32_t k = 1;
    k < beatCount;
    k++
  ) {

    if (
      !isfinite(hrMean40[k])
    ) {
      continue;
    }


    float t =
      (float)peakIndices[k] /
      FS;


    if (t <= timeSec) {

      tPrev = t;
      hrPrev = hrMean40[k];

      foundPrevious = true;

    } else {

      tNext = t;
      hrNext = hrMean40[k];

      foundNext = true;

      break;
    }
  }


  // -----------------------------------------------------------
  // Exact / interpolation case
  // -----------------------------------------------------------

  if (
    foundPrevious &&
    foundNext
  ) {

    if (
      fabsf(tNext - tPrev) < 1e-9f
    ) {

      return hrPrev;
    }


    float ratio =
      (timeSec - tPrev) /
      (tNext - tPrev);


    return
      hrPrev +
      ratio *
      (hrNext - hrPrev);
  }


  // -----------------------------------------------------------
  // If only previous point exists,
  // use previous value.
  // -----------------------------------------------------------

  if (foundPrevious) {
    return hrPrev;
  }


  // -----------------------------------------------------------
  // If only next point exists,
  // use next value.
  // -----------------------------------------------------------

  if (foundNext) {
    return hrNext;
  }


  return NAN;
}


// =============================================================
// 28. LINEAR INTERPOLATION OF PSD HALF-POWER CROSSING
// =============================================================

float interpolateCrossingFrequency(
  float f1,
  float p1,
  float f2,
  float p2,
  float targetPower
) {

  if (
    fabsf(p2 - p1) < 1e-12f
  ) {

    return 0.5f *
      (f1 + f2);
  }


  float ratio =
    (targetPower - p1) /
    (p2 - p1);


  return
    f1 +
    ratio *
    (f2 - f1);
}


// =============================================================
// 29. PSD PEAK WIDTH - HALF POWER / FWHM
// =============================================================
//
// Operational definition for the PSD adaptation:
//
//   1. Find PSD peak.
//   2. Take 50% of peak power.
//   3. Search left crossing.
//   4. Search right crossing.
//   5. Width = f_right - f_left.
//
// This is used to operationalize the spectral-line-width
// concept after replacing spectrogram with PSD.
// =============================================================

float calculatePSDPeakWidthHz(
  uint32_t minBin,
  uint32_t maxBin,
  uint32_t peakBin
) {

  if (
    peakBin <= minBin ||
    peakBin >= maxBin
  ) {

    return NAN;
  }


  float peakPower =
    powerSpectrum[peakBin];


  if (
    !isfinite(peakPower) ||
    peakPower <= 0.0f
  ) {

    return NAN;
  }


  float halfPower =
    0.5f * peakPower;


  // -----------------------------------------------------------
  // LEFT crossing
  // -----------------------------------------------------------

  bool leftFound = false;
  float leftFrequency = NAN;


  for (
    int32_t k =
      (int32_t)peakBin - 1;
    k >= (int32_t)minBin;
    k--
  ) {

    float p1 =
      powerSpectrum[k];

    float p2 =
      powerSpectrum[k + 1];


    if (
      p1 <= halfPower &&
      p2 >= halfPower
    ) {

      float f1 =
        (float)k *
        FS /
        (float)FFT_N;

      float f2 =
        (float)(k + 1) *
        FS /
        (float)FFT_N;


      leftFrequency =
        interpolateCrossingFrequency(
          f1,
          p1,
          f2,
          p2,
          halfPower
        );


      leftFound = true;

      break;
    }
  }


  // -----------------------------------------------------------
  // RIGHT crossing
  // -----------------------------------------------------------

  bool rightFound = false;
  float rightFrequency = NAN;


  for (
    uint32_t k =
      peakBin + 1;
    k <= maxBin;
    k++
  ) {

    float p1 =
      powerSpectrum[k - 1];

    float p2 =
      powerSpectrum[k];


    if (
      p1 >= halfPower &&
      p2 <= halfPower
    ) {

      float f1 =
        (float)(k - 1) *
        FS /
        (float)FFT_N;

      float f2 =
        (float)k *
        FS /
        (float)FFT_N;


      rightFrequency =
        interpolateCrossingFrequency(
          f1,
          p1,
          f2,
          p2,
          halfPower
        );


      rightFound = true;

      break;
    }
  }


  if (
    !leftFound ||
    !rightFound
  ) {

    return NAN;
  }


  float width =
    rightFrequency -
    leftFrequency;


  if (
    width <= 0.0f ||
    !isfinite(width)
  ) {

    return NAN;
  }


  return width;
}


// =============================================================
// 30. FREQUENCY DOMAIN HR + PSD
// =============================================================
//
// Input:
//   v[n] = baseline-free PPG
//
// IMPORTANT:
// The frequency branch uses v[n] directly.
//
// It does NOT use z[n].
//
// Pipeline:
//
//   v[n]
//     ↓
//   30 s window
//     ↓
//   Hamming
//     ↓
//   FFT
//     ↓
//   Modified periodogram PSD
//     ↓
//   Peak PSD frequency
//     ↓
//   Hz x 60
//     ↓
//   HR frequency
//
// Additionally:
//
//   PSD peak
//     ↓
//   half-power bandwidth
//     ↓
//   peak width
// =============================================================

float calculateFrequencyHR(
  uint32_t frameStart,
  float *peakFrequencyHz,
  float *peakWidthHz
) {

  *peakFrequencyHz = NAN;
  *peakWidthHz = NAN;


  // -----------------------------------------------------------
  // Clear FFT arrays
  // -----------------------------------------------------------

  memset(
    fftReal,
    0,
    FFT_N * sizeof(float)
  );

  memset(
    fftImag,
    0,
    FFT_N * sizeof(float)
  );

  memset(
    powerSpectrum,
    0,
    (FFT_N / 2 + 1) *
    sizeof(float)
  );


  // -----------------------------------------------------------
  // Hamming window
  // -----------------------------------------------------------
  //
  // Frequency-domain branch uses baseline-free v[n].
  //
  // The time-domain bandpass z[n] is NOT used here.
  // -----------------------------------------------------------

  double windowEnergy = 0.0;


  for (
    uint32_t i = 0;
    i < PSD_N;
    i++
  ) {

    float windowValue =
      hammingWindow(
        i,
        PSD_N
      );


    fftReal[i] =
      v[
        frameStart + i
      ]
      *
      windowValue;


    windowEnergy +=
      (double)windowValue *
      (double)windowValue;
  }


  // Remaining FFT samples are already zero
  // because the array was memset above.


  // -----------------------------------------------------------
  // FFT
  // -----------------------------------------------------------

  performFFT(
    fftReal,
    fftImag,
    FFT_N
  );


  // -----------------------------------------------------------
  // Frequency search range
  //
  // 40 BPM = 0.6667 Hz
  // 200 BPM = 3.3333 Hz
  // -----------------------------------------------------------

  uint32_t minBin =
    (uint32_t)ceilf(
      (HR_MIN_BPM / 60.0f)
      *
      FFT_N
      /
      FS
    );


  uint32_t maxBin =
    (uint32_t)floorf(
      (HR_MAX_BPM / 60.0f)
      *
      FFT_N
      /
      FS
    );


  if (
    maxBin >=
    FFT_N / 2
  ) {

    maxBin =
      FFT_N / 2 - 1;
  }


  if (
    minBin >= maxBin
  ) {

    return NAN;
  }


  // -----------------------------------------------------------
  // Modified periodogram PSD
  //
  // PSD(fk) =
  //
  // |X[k]|^2
  // ---------------------------
  // Fs * sum(w[n]^2)
  //
  // One-sided PSD:
  // non-DC/non-Nyquist bins are multiplied by 2.
  // -----------------------------------------------------------

  float maximumPSD =
    0.0f;


  for (
    uint32_t k = 0;
    k <= FFT_N / 2;
    k++
  ) {

    float re =
      fftReal[k];

    float im =
      fftImag[k];


    double power =
      (double)re * (double)re
      +
      (double)im * (double)im;


    double psd =
      power /
      (
        (double)FS *
        windowEnergy
      );


    // One-sided PSD correction.
    if (
      k > 0 &&
      k < FFT_N / 2
    ) {

      psd *= 2.0;
    }


    powerSpectrum[k] =
      (float)psd;
  }


  // -----------------------------------------------------------
  // Find peak PSD in HR range
  // -----------------------------------------------------------

  uint32_t peakBin =
    minBin;


  maximumPSD =
    powerSpectrum[minBin];


  for (
    uint32_t k = minBin + 1;
    k <= maxBin;
    k++
  ) {

    if (
      powerSpectrum[k]
      >
      maximumPSD
    ) {

      maximumPSD =
        powerSpectrum[k];

      peakBin =
        k;
    }
  }


  if (
    maximumPSD <= 0.0f ||
    !isfinite(maximumPSD)
  ) {

    return NAN;
  }


  // -----------------------------------------------------------
  // Normalize PSD by maximum PSD
  //
  // This does NOT change peak frequency.
  //
  // It makes peak power = 1.
  // -----------------------------------------------------------

  for (
    uint32_t k = minBin;
    k <= maxBin;
    k++
  ) {

    powerSpectrum[k] /=
      maximumPSD;
  }


  // -----------------------------------------------------------
  // Peak frequency
  // -----------------------------------------------------------

  float frequencyHz =
    (float)peakBin *
    FS /
    (float)FFT_N;


  float bpm =
    frequencyHz *
    60.0f;


  // -----------------------------------------------------------
  // Peak width
  // -----------------------------------------------------------

  float widthHz =
    calculatePSDPeakWidthHz(
      minBin,
      maxBin,
      peakBin
    );


  *peakFrequencyHz =
    frequencyHz;

  *peakWidthHz =
    widthHz;


  return bpm;
}


// =============================================================
// 31. FREQUENCY-DOMAIN PROCESSING
// =============================================================

void processFrequencyDomain(
  uint32_t beatCount
) {

  Serial.println();
  Serial.println(
    "======================================"
  );

  Serial.println(
    "FREQUENCY DOMAIN - PSD"
  );

  Serial.println(
    "======================================"
  );


  Serial.print(
    "PSD window = "
  );

  Serial.print(
    PSD_WINDOW_SEC,
    1
  );

  Serial.println(
    " s"
  );


  Serial.print(
    "PSD hop = "
  );

  Serial.print(
    PSD_HOP_SEC,
    1
  );

  Serial.println(
    " s"
  );


  Serial.print(
    "PSD samples/window = "
  );

  Serial.println(
    PSD_N
  );


  Serial.print(
    "FFT size = "
  );

  Serial.println(
    FFT_N
  );


  Serial.print(
    "FFT bin spacing = "
  );

  Serial.print(
    FS / (float)FFT_N,
    6
  );

  Serial.println(
    " Hz"
  );


  Serial.println(
    "PSD method = Modified Periodogram"
  );

  Serial.println(
    "Window = Hamming"
  );

  Serial.println(
    "Peak search = 40-200 BPM"
  );


  uint32_t frameCount =
    0;


  double sumHR =
    0.0;


  uint32_t validCount =
    0;


  if (
    TOTAL_SAMPLES < PSD_N
  ) {

    Serial.println(
      "Data kurang dari 30 detik."
    );

    return;
  }


  // -----------------------------------------------------------
  // Process each PSD frame
  // -----------------------------------------------------------

  for (
    uint32_t start = 0;
    start + PSD_N <= TOTAL_SAMPLES;
    start += PSD_HOP
  ) {

    if (
      frameCount >=
      MAX_FREQ_FRAMES
    ) {

      break;
    }


    float peakHz =
      NAN;

    float widthHz =
      NAN;


    float bpm =
      calculateFrequencyHR(
        start,
        &peakHz,
        &widthHz
      );


    // ---------------------------------------------------------
    // Store results
    // ---------------------------------------------------------

    frequencyHR[frameCount] =
      bpm;

    frequencyPeakHz[frameCount] =
      peakHz;

    psdPeakWidthHz[frameCount] =
      widthHz;


    if (
      isfinite(widthHz)
    ) {

      psdPeakWidthBPM[frameCount] =
        widthHz * 60.0f;

    } else {

      psdPeakWidthBPM[frameCount] =
        NAN;
    }


    // ---------------------------------------------------------
    // PSD window CENTER time
    //
    // 30 s window:
    // center = start + 15 s
    // ---------------------------------------------------------

    float centerTime =
      (
        (float)start
        +
        (float)(PSD_N - 1) / 2.0f
      )
      / FS;


    // ---------------------------------------------------------
    // Align time-domain HR with PSD frame
    // ---------------------------------------------------------

    float tdHR =
      interpolateTimeDomainHR(
        centerTime,
        beatCount
      );


    frequencyTimeHR[frameCount] =
      tdHR;


    // ---------------------------------------------------------
    // Self-consistency difference
    // ---------------------------------------------------------

    if (
      isfinite(bpm) &&
      isfinite(tdHR)
    ) {

      float difference =
        fabsf(
          tdHR - bpm
        );


      selfConsistencyDifference[
        frameCount
      ] =
        difference;


      selfConsistencyAgreement[
        frameCount
      ] =
        (
          difference
          <=
          SELF_CONSISTENCY_TOLERANCE_BPM
        );

    } else {

      selfConsistencyDifference[
        frameCount
      ] =
        NAN;

      selfConsistencyAgreement[
        frameCount
      ] =
        false;
    }


    // ---------------------------------------------------------
    // Print frame result
    // ---------------------------------------------------------

    Serial.println();

    Serial.print(
      "Frame "
    );

    Serial.print(
      frameCount + 1
    );


    Serial.print(
      " | Start = "
    );

    Serial.print(
      (float)start / FS,
      2
    );

    Serial.print(
      " s | Center = "
    );

    Serial.print(
      centerTime,
      2
    );

    Serial.println(
      " s"
    );


    Serial.print(
      "  PSD Peak Frequency = "
    );

    if (
      isfinite(peakHz)
    ) {

      Serial.print(
        peakHz,
        6
      );

      Serial.println(
        " Hz"
      );

    } else {

      Serial.println(
        "NaN"
      );
    }


    Serial.print(
      "  HR PSD             = "
    );

    if (
      isfinite(bpm)
    ) {

      Serial.print(
        bpm,
        3
      );

      Serial.println(
        " BPM"
      );

      sumHR +=
        bpm;

      validCount++;

    } else {

      Serial.println(
        "NaN"
      );
    }


    Serial.print(
      "  HR Time aligned    = "
    );

    if (
      isfinite(tdHR)
    ) {

      Serial.print(
        tdHR,
        3
      );

      Serial.println(
        " BPM"
      );

    } else {

      Serial.println(
        "NaN"
      );
    }


    Serial.print(
      "  Difference         = "
    );

    if (
      isfinite(
        selfConsistencyDifference[
          frameCount
        ]
      )
    ) {

      Serial.print(
        selfConsistencyDifference[
          frameCount
        ],
        3
      );

      Serial.println(
        " BPM"
      );

    } else {

      Serial.println(
        "NaN"
      );
    }


    Serial.print(
      "  Self-consistency   = "
    );

    if (
      isfinite(
        selfConsistencyDifference[
          frameCount
        ]
      )
    ) {

      if (
        selfConsistencyAgreement[
          frameCount
        ]
      ) {

        Serial.println(
          "AGREE (<= 10 BPM)"
        );

      } else {

        Serial.println(
          "NOT AGREE (> 10 BPM)"
        );
      }

    } else {

      Serial.println(
        "NOT AVAILABLE"
      );
    }


    Serial.print(
      "  PSD Peak Width     = "
    );

    if (
      isfinite(widthHz)
    ) {

      Serial.print(
        widthHz,
        6
      );

      Serial.print(
        " Hz ("
      );

      Serial.print(
        widthHz * 60.0f,
        3
      );

      Serial.println(
        " BPM)"
      );

    } else {

      Serial.println(
        "NaN"
      );
    }


    frameCount++;
  }


  // -----------------------------------------------------------
  // Mean frequency-domain HR
  // -----------------------------------------------------------

  Serial.println();

  Serial.println(
    "---------------- PSD HR SUMMARY ----------------"
  );


  if (
    validCount > 0
  ) {

    Serial.print(
      "Mean HR Frequency Domain = "
    );

    Serial.print(
      (float)(
        sumHR /
        validCount
      ),
      3
    );

    Serial.println(
      " BPM"
    );

  } else {

    Serial.println(
      "Mean HR Frequency Domain = NaN"
    );
  }


  // -----------------------------------------------------------
  // SQM
  // -----------------------------------------------------------

  calculateSQM(
    beatCount,
    frameCount
  );

  printSQMResults(
    frameCount
  );
}


// =============================================================
// 32. SELF-CONSISTENCY
// =============================================================
//
// Self-consistency:
//
//   |HR_time - HR_PSD| <= 10 BPM
//
// SQM:
//
//   number of agreeing valid frames
//   -------------------------------- x 100%
//   number of valid comparable frames
// =============================================================

float calculateSelfConsistency(
  uint32_t frameCount
) {

  uint32_t validPairs =
    0;

  uint32_t agreeingPairs =
    0;


  for (
    uint32_t i = 0;
    i < frameCount;
    i++
  ) {

    if (
      isfinite(
        frequencyHR[i]
      ) &&
      isfinite(
        frequencyTimeHR[i]
      )
    ) {

      validPairs++;


      if (
        selfConsistencyDifference[i]
        <=
        SELF_CONSISTENCY_TOLERANCE_BPM
      ) {

        agreeingPairs++;
      }
    }
  }


  if (
    validPairs == 0
  ) {

    return NAN;
  }


  return
    100.0f *
    (
      (float)agreeingPairs /
      (float)validPairs
    );
}


// =============================================================
// 33. STANDARD DEVIATION
// =============================================================
//
// Sample standard deviation:
//
//        sum((x - mean)^2)
// SD = sqrt( ---------------- )
//              N - 1
//
// This is used for STD-Width.
// =============================================================

float calculateSTD(
  float *values,
  uint32_t count
) {

  if (
    count < 2
  ) {

    return NAN;
  }


  double sum =
    0.0;

  uint32_t valid =
    0;


  for (
    uint32_t i = 0;
    i < count;
    i++
  ) {

    if (
      isfinite(values[i])
    ) {

      sum +=
        values[i];

      valid++;
    }
  }


  if (
    valid < 2
  ) {

    return NAN;
  }


  double mean =
    sum /
    (double)valid;


  double squaredDifference =
    0.0;


  for (
    uint32_t i = 0;
    i < count;
    i++
  ) {

    if (
      isfinite(values[i])
    ) {

      double difference =
        (double)values[i]
        -
        mean;


      squaredDifference +=
        difference *
        difference;
    }
  }


  return
    sqrtf(
      (float)(
        squaredDifference /
        (double)(valid - 1)
      )
    );
}


// =============================================================
// 34. CALCULATE SQM
// =============================================================
//
// Two SQM outputs:
//
// 1. Self-consistency
//    Agreement between time-domain HR and PSD HR.
//
// 2. STD-Width
//    Standard deviation of PSD peak width.
//
// For PSD adaptation:
//
//    PSD peak width = half-power bandwidth / FWHM.
//
// =============================================================

void calculateSQM(
  uint32_t beatCount,
  uint32_t frameCount
) {

  Serial.println();
  Serial.println(
    "======================================"
  );

  Serial.println(
    "SIGNAL QUALITY METRICS"
  );

  Serial.println(
    "======================================"
  );


  // -----------------------------------------------------------
  // Self-consistency
  // -----------------------------------------------------------

  float selfConsistency =
    calculateSelfConsistency(
      frameCount
    );


  // -----------------------------------------------------------
  // STD-Width in Hz
  // -----------------------------------------------------------

  float stdWidthHz =
    calculateSTD(
      psdPeakWidthHz,
      frameCount
    );


  // -----------------------------------------------------------
  // STD-Width in BPM-equivalent
  // -----------------------------------------------------------

  float stdWidthBPM =
    calculateSTD(
      psdPeakWidthBPM,
      frameCount
    );


  Serial.println();

  Serial.println(
    "SQM calculation finished."
  );


  Serial.print(
    "Self-consistency = "
  );

  if (
    isfinite(
      selfConsistency
    )
  ) {

    Serial.print(
      selfConsistency,
      3
    );

    Serial.println(
      " %"
    );

  } else {

    Serial.println(
      "NaN"
    );
  }


  Serial.print(
    "STD-Width = "
  );

  if (
    isfinite(
      stdWidthHz
    )
  ) {

    Serial.print(
      stdWidthHz,
      6
    );

    Serial.println(
      " Hz"
    );

  } else {

    Serial.println(
      "NaN"
    );
  }


  Serial.print(
    "STD-Width BPM-equivalent = "
  );

  if (
    isfinite(
      stdWidthBPM
    )
  ) {

    Serial.print(
      stdWidthBPM,
      3
    );

    Serial.println(
      " BPM"
    );

  } else {

    Serial.println(
      "NaN"
    );
  }
}


// =============================================================
// 35. PRINT SQM RESULTS
// =============================================================

void printSQMResults(
  uint32_t frameCount
) {

  Serial.println();

  Serial.println(
    "=============================================================="
  );

  Serial.println(
    "SQM RESULT"
  );

  Serial.println(
    "=============================================================="
  );


  Serial.println();

  Serial.println(
    "FRAME-BY-FRAME SQM"
  );

  Serial.println(
    "Frame | HR_PSD | HR_Time | Diff | Agreement | Width_Hz | Width_BPM"
  );

  Serial.println(
    "---------------------------------------------------------------------"
  );


  uint32_t validSC =
    0;

  uint32_t agreeSC =
    0;


  for (
    uint32_t i = 0;
    i < frameCount;
    i++
  ) {

    Serial.print(
      i + 1
    );

    Serial.print(
      " | "
    );


    // ---------------------------------------------------------
    // HR PSD
    // ---------------------------------------------------------

    if (
      isfinite(
        frequencyHR[i]
      )
    ) {

      Serial.print(
        frequencyHR[i],
        3
      );

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(
      " | "
    );


    // ---------------------------------------------------------
    // HR time aligned
    // ---------------------------------------------------------

    if (
      isfinite(
        frequencyTimeHR[i]
      )
    ) {

      Serial.print(
        frequencyTimeHR[i],
        3
      );

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(
      " | "
    );


    // ---------------------------------------------------------
    // Difference
    // ---------------------------------------------------------

    if (
      isfinite(
        selfConsistencyDifference[i]
      )
    ) {

      Serial.print(
        selfConsistencyDifference[i],
        3
      );

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(
      " | "
    );


    // ---------------------------------------------------------
    // Agreement
    // ---------------------------------------------------------

    if (
      isfinite(
        selfConsistencyDifference[i]
      )
    ) {

      validSC++;


      if (
        selfConsistencyAgreement[i]
      ) {

        Serial.print(
          "YES"
        );

        agreeSC++;

      } else {

        Serial.print(
          "NO"
        );
      }

    } else {

      Serial.print(
        "-"
      );
    }


    Serial.print(
      " | "
    );


    // ---------------------------------------------------------
    // Width Hz
    // ---------------------------------------------------------

    if (
      isfinite(
        psdPeakWidthHz[i]
      )
    ) {

      Serial.print(
        psdPeakWidthHz[i],
        6
      );

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(
      " | "
    );


    // ---------------------------------------------------------
    // Width BPM
    // ---------------------------------------------------------

    if (
      isfinite(
        psdPeakWidthBPM[i]
      )
    ) {

      Serial.println(
        psdPeakWidthBPM[i],
        3
      );

    } else {

      Serial.println(
        "NaN"
      );
    }
  }


  Serial.println();

  Serial.println(
    "--------------------------------------------------------------"
  );


  // -----------------------------------------------------------
  // Final Self-consistency
  // -----------------------------------------------------------

  Serial.println(
    "SELF-CONSISTENCY"
  );


  Serial.print(
    "Valid comparable frames = "
  );

  Serial.println(
    validSC
  );


  Serial.print(
    "Agreeing frames (<= 10 BPM) = "
  );

  Serial.println(
    agreeSC
  );


  if (
    validSC > 0
  ) {

    float SC =
      100.0f *
      (
        (float)agreeSC /
        (float)validSC
      );


    Serial.print(
      "Self-consistency = "
    );

    Serial.print(
      SC,
      3
    );

    Serial.println(
      " %"
    );

  } else {

    Serial.println(
      "Self-consistency = NaN"
    );
  }


  // -----------------------------------------------------------
  // STD-Width
  // -----------------------------------------------------------

  float stdWidthHz =
    calculateSTD(
      psdPeakWidthHz,
      frameCount
    );


  float stdWidthBPM =
    calculateSTD(
      psdPeakWidthBPM,
      frameCount
    );


  Serial.println();

  Serial.println(
    "STD-WIDTH"
  );


  Serial.println(
    "Peak width definition = half-power bandwidth / FWHM"
  );


  Serial.print(
    "STD-Width = "
  );

  if (
    isfinite(
      stdWidthHz
    )
  ) {

    Serial.print(
      stdWidthHz,
      6
    );

    Serial.println(
      " Hz"
    );

  } else {

    Serial.println(
      "NaN"
    );
  }


  Serial.print(
    "STD-Width equivalent = "
  );

  if (
    isfinite(
      stdWidthBPM
    )
  ) {

    Serial.print(
      stdWidthBPM,
      3
    );

    Serial.println(
      " BPM"
    );

  } else {

    Serial.println(
      "NaN"
    );
  }


  // -----------------------------------------------------------
  // Interpretation note
  // -----------------------------------------------------------

  Serial.println();

  Serial.println(
    "CATATAN SQM:"
  );

  Serial.println(
    "Self-consistency mengukur kesesuaian HR time-domain"
  );

  Serial.println(
    "dengan HR yang diperoleh dari peak PSD."
  );

  Serial.println(
    "Agreement ditentukan jika selisih <= 10 BPM."
  );

  Serial.println();

  Serial.println(
    "STD-Width mengukur variasi lebar peak PSD antar frame."
  );

  Serial.println(
    "Lebar peak didefinisikan secara operasional sebagai"
  );

  Serial.println(
    "half-power bandwidth / FWHM."
  );

  Serial.println();

  Serial.println(
    "Nilai cutoff SQM dari paper tidak otomatis dipakai"
  );

  Serial.println(
    "sebagai cutoff final sistem MAX30102 ini."
  );

  Serial.println(
    "Cutoff final perlu divalidasi dengan data penelitian."
  );
}


// =============================================================
// 36. TIME-DOMAIN RESULTS
// =============================================================

void printTimeDomainResults(
  uint32_t beatCount
) {

  Serial.println();

  Serial.println(
    "=============================================================="
  );

  Serial.println(
    "TIME DOMAIN RESULT - DETAILED HR CALCULATION"
  );

  Serial.println(
    "=============================================================="
  );


  Serial.println(
    "Beat | PeakIndex | Time_s | IBI_s | HR_raw | Median40 | MAD40 | ScaledMAD | 3xScaledMAD | Status | HR_clean | HR_40mean"
  );

  Serial.println(
    "----------------------------------------------------------------------------------------------------------------------"
  );


  double sumRaw = 0.0;
  double sumClean = 0.0;

  uint32_t validRaw = 0;
  uint32_t validClean = 0;

  uint32_t outlierCount = 0;


  for (
    uint32_t k = 1;
    k < beatCount;
    k++
  ) {

    uint32_t difference =
      peakIndices[k]
      -
      peakIndices[k - 1];


    float ibi =
      (float)difference /
      FS;


    Serial.print(k);
    Serial.print(" | ");


    Serial.print(
      peakIndices[k]
    );

    Serial.print(" | ");


    Serial.print(
      (float)peakIndices[k] /
      FS,
      4
    );

    Serial.print(" | ");


    Serial.print(
      ibi,
      4
    );

    Serial.print(" | ");


    if (
      isfinite(
        hrRaw[k]
      )
    ) {

      Serial.print(
        hrRaw[k],
        3
      );

      sumRaw +=
        hrRaw[k];

      validRaw++;

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(" | ");


    if (
      isfinite(
        hrMedian40[k]
      )
    ) {

      Serial.print(
        hrMedian40[k],
        3
      );

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(" | ");


    if (
      isfinite(
        hrMAD40[k]
      )
    ) {

      Serial.print(
        hrMAD40[k],
        3
      );

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(" | ");


    if (
      isfinite(
        hrScaledMAD40[k]
      )
    ) {

      Serial.print(
        hrScaledMAD40[k],
        3
      );

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(" | ");


    if (
      isfinite(
        hrOutlierLimit40[k]
      )
    ) {

      Serial.print(
        hrOutlierLimit40[k],
        3
      );

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(" | ");


    if (
      !isfinite(
        hrRaw[k]
      )
    ) {

      Serial.print(
        "INVALID"
      );

    } else if (
      hrIsOutlier[k]
    ) {

      Serial.print(
        "OUTLIER"
      );

      outlierCount++;

    } else {

      Serial.print(
        "KEEP"
      );
    }


    Serial.print(" | ");


    if (
      isfinite(
        hrClean[k]
      )
    ) {

      Serial.print(
        hrClean[k],
        3
      );

      sumClean +=
        hrClean[k];

      validClean++;

    } else {

      Serial.print(
        "NaN"
      );
    }


    Serial.print(" | ");


    if (
      isfinite(
        hrMean40[k]
      )
    ) {

      Serial.println(
        hrMean40[k],
        3
      );

    } else {

      Serial.println(
        "NaN"
      );
    }
  }


  Serial.println();

  Serial.println(
    "---------------- HR SUMMARY ----------------"
  );


  Serial.print(
    "Detected beats              : "
  );

  Serial.println(
    beatCount
  );


  Serial.print(
    "Valid raw HR                : "
  );

  Serial.println(
    validRaw
  );


  Serial.print(
    "Outlier HR                  : "
  );

  Serial.println(
    outlierCount
  );


  Serial.print(
    "Valid clean HR              : "
  );

  Serial.println(
    validClean
  );


  if (
    validRaw > 0
  ) {

    Serial.print(
      "Mean HR raw                 : "
    );

    Serial.print(
      (float)(
        sumRaw /
        validRaw
      ),
      3
    );

    Serial.println(
      " BPM"
    );
  }


  if (
    validClean > 0
  ) {

    Serial.print(
      "Mean HR clean               : "
    );

    Serial.print(
      (float)(
        sumClean /
        validClean
      ),
      3
    );

    Serial.println(
      " BPM"
    );
  }


  Serial.println();

  Serial.println(
    "Catatan:"
  );

  Serial.println(
    "HR_raw  = 60 / IBI"
  );

  Serial.println(
    "IBI     = (PeakIndex[k] - PeakIndex[k-1]) / Fs"
  );

  Serial.println(
    "MAD     = median(|HR - Median40|)"
  );

  Serial.println(
    "Scaled MAD = 1.4826 x MAD"
  );

  Serial.println(
    "Outlier = |HR_raw - Median40| > 3 x Scaled MAD"
  );

  Serial.println(
    "HR_clean = HR_raw yang tidak terdeteksi sebagai outlier"
  );

  Serial.println(
    "HR_40mean = rata-rata HR_clean pada window 40 beat"
  );
}


// =============================================================
// 37. FINAL 40-BEAT SUMMARY
// =============================================================

void printFinal40BeatSummary(
  uint32_t beatCount
) {

  Serial.println();

  Serial.println(
    "================================================"
  );

  Serial.println(
    "40-BEAT MOVING MEAN SUMMARY"
  );

  Serial.println(
    "================================================"
  );


  if (
    beatCount < 2
  ) {

    Serial.println(
      "Tidak cukup beat untuk menghitung 40-beat mean."
    );

    return;
  }


  uint32_t last =
    beatCount - 1;


  Serial.print(
    "Last HR 40-beat moving mean : "
  );


  if (
    isfinite(
      hrMean40[last]
    )
  ) {

    Serial.print(
      hrMean40[last],
      3
    );

    Serial.println(
      " BPM"
    );

  } else {

    Serial.println(
      "NaN"
    );
  }


  Serial.println(
    "Window yang digunakan bersifat moving/robust,"
  );

  Serial.println(
    "bukan berarti hanya 40 beat total yang diambil."
  );
}


// =============================================================
// 38. OLED - ACQUISITION
// =============================================================

void displayAcquisition() {

  display.clearDisplay();

  display.setTextColor(
    SSD1306_WHITE
  );


  display.setTextSize(2);

  display.setCursor(
    5,
    10
  );

  display.println(
    "AKUISISI"
  );


  display.setCursor(
    25,
    35
  );

  display.println(
    "PPG"
  );


  display.display();
}


// =============================================================
// 39. OLED - FINAL HR
// =============================================================

void displayHR(
  float bpm
) {

  display.clearDisplay();

  display.setTextColor(
    SSD1306_WHITE
  );


  display.setTextSize(1);

  display.setCursor(
    28,
    0
  );

  display.println(
    "PPG HEART RATE"
  );


  display.setTextSize(2);

  display.setCursor(
    25,
    22
  );


  if (
    isfinite(bpm)
  ) {

    display.print(
      bpm,
      1
    );

  } else {

    display.print(
      "--"
    );
  }


  display.setTextSize(2);

  display.setCursor(
    52,
    52
  );

  display.println(
    "BPM"
  );


  display.display();
}


// =============================================================
// 40. SETUP
// =============================================================

void setup() {

  Serial.begin(
    115200
  );


  delay(1500);


  Serial.println();

  Serial.println(
    "================================================"
  );

  Serial.println(
    "PPG MAX30102 + ESP32-S3"
  );

  Serial.println(
    "TIME DOMAIN + PSD + SQM"
  );

  Serial.println(
    "================================================"
  );


  Serial.print(
    "Fs = "
  );

  Serial.print(
    FS
  );

  Serial.println(
    " Hz"
  );


  Serial.print(
    "Recording = "
  );

  Serial.print(
    RECORD_SECONDS
  );

  Serial.println(
    " s"
  );


  Serial.print(
    "Total samples = "
  );

  Serial.println(
    TOTAL_SAMPLES
  );


  // -----------------------------------------------------------
  // I2C
  // -----------------------------------------------------------

  Wire.begin(
    SDA_PIN,
    SCL_PIN
  );


  if (
    !display.begin(
      SSD1306_SWITCHCAPVCC,
      OLED_ADDR
    )
  ) {

    Serial.println(
      "OLED tidak ditemukan!"
    );

    while (1);
  }


  display.clearDisplay();

  display.setTextColor(
    SSD1306_WHITE
  );

  display.display();


  Wire.setClock(
    400000
  );


  // -----------------------------------------------------------
  // MAX30102
  // -----------------------------------------------------------

  if (
    !particleSensor.begin(
      Wire,
      I2C_SPEED_FAST
    )
  ) {

    Serial.println();

    Serial.println(
      "ERROR: MAX30102 tidak ditemukan."
    );

    Serial.println(
      "Check:"
    );

    Serial.println(
      "1. VCC/VIN"
    );

    Serial.println(
      "2. GND"
    );

    Serial.println(
      "3. SDA -> GPIO 8"
    );

    Serial.println(
      "4. SCL -> GPIO 9"
    );


    while (1) {
      delay(1000);
    }
  }


  // -----------------------------------------------------------
  // MAX30102 CONFIGURATION
  // -----------------------------------------------------------

  particleSensor.setup(
    60,              // LED brightness
    1,               // sample average
    2,               // Red + IR
    SAMPLE_RATE,     // 50 Hz
    411,             // pulse width
    4096             // ADC range
  );


  particleSensor.setPulseAmplitudeRed(
    0x24
  );

  particleSensor.setPulseAmplitudeIR(
    0x24
  );

  particleSensor.setPulseAmplitudeGreen(
    0
  );


  // -----------------------------------------------------------
  // PSRAM
  // -----------------------------------------------------------

  if (
    !allocateAllBuffers()
  ) {

    Serial.println();

    Serial.println(
      "PROGRAM STOPPED:"
    );

    Serial.println(
      "Buffer allocation failed."
    );


    while (1) {
      delay(1000);
    }
  }


  // ===========================================================
  // REAL-TIME RAW ACQUISITION
  // ===========================================================

  bool acquisitionOK =
    acquireRawPPG();


  if (!acquisitionOK) {

    Serial.println(
      "Acquisition failed."
    );

    while (1) {
      delay(1000);
    }
  }


  // ===========================================================
  // PROCESSING STARTS AFTER RAW ACQUISITION
  // ===========================================================

  Serial.println();

  Serial.println(
    "=============================================================="
  );

  Serial.println(
    "NADYA PPG ANALYSIS PIPELINE"
  );

  Serial.println(
    "=============================================================="
  );


  Serial.println(
    "RAW PPG"
  );

  Serial.println(
    "  -> Baseline removal 0.6 s"
  );

  Serial.println(
    "  -> baseline-free PPG v[n]"
  );


  // -----------------------------------------------------------
  // TIME DOMAIN
  // -----------------------------------------------------------

  Serial.println(
    "  -> TIME DOMAIN"
  );

  Serial.println(
    "     -> Bandpass 0.5-3.5 Hz"
  );

  Serial.println(
    "     -> Moving maximum 0.5 s"
  );

  Serial.println(
    "     -> Normalization"
  );

  Serial.println(
    "     -> Peak > 0.5"
  );

  Serial.println(
    "     -> IBI -> HR"
  );

  Serial.println(
    "     -> 40-beat median/MAD"
  );

  Serial.println(
    "     -> 40-beat moving mean"
  );


  // -----------------------------------------------------------
  // FREQUENCY DOMAIN
  // -----------------------------------------------------------

  Serial.println(
    "  -> FREQUENCY DOMAIN"
  );

  Serial.println(
    "     -> 30 s window"
  );

  Serial.println(
    "     -> Hamming window"
  );

  Serial.println(
    "     -> FFT"
  );

  Serial.println(
    "     -> Modified Periodogram PSD"
  );

  Serial.println(
    "     -> Peak PSD frequency"
  );

  Serial.println(
    "     -> Frequency x 60 -> HR"
  );

  Serial.println(
    "     -> Half-power peak width"
  );


  // -----------------------------------------------------------
  // SQM
  // -----------------------------------------------------------

  Serial.println(
    "  -> SQM"
  );

  Serial.println(
    "     -> Self-consistency"
  );

  Serial.println(
    "     -> STD-Width"
  );


  Serial.println(
    "=============================================================="
  );


  // ===========================================================
  // BASELINE
  // ===========================================================

  removeBaseline();


  // ===========================================================
  // CLEANED / BASELINE-FREE PPG OUTPUT
  // ===========================================================

  printCleanedPPG();


  // Give user time to stop Serial Plotter.

  waitBeforeAnalysis();


  // From here onward:
  // Serial Monitor.


  printAcquisitionSummary();


  // ===========================================================
  // TIME DOMAIN
  // ===========================================================

  bandpassFilter();

  calculateMovingMaximum();

  normalizeSignal();


  uint32_t beatCount =
    detectPeaks();


  calculateRawHR(
    beatCount
  );


  removeHROutliers(
    beatCount
  );


  calculate40BeatMean(
    beatCount
  );


  printTimeDomainResults(
    beatCount
  );


  printFinal40BeatSummary(
    beatCount
  );


  // ===========================================================
  // FREQUENCY DOMAIN + SQM
  // ===========================================================

  processFrequencyDomain(
    beatCount
  );


  // ===========================================================
  // FINAL HEART RATE TO OLED
  //
  // OLED tetap menampilkan HR time-domain,
  // karena time-domain HR adalah output HR utama.
  //
  // Frequency-domain HR digunakan untuk pembanding
  // dan SQM, bukan menggantikan output HR utama.
  // ===========================================================

  if (
    beatCount > 1 &&
    isfinite(
      hrMean40[
        beatCount - 1
      ]
    )
  ) {

    displayHR(
      hrMean40[
        beatCount - 1
      ]
    );

  } else {

    displayHR(
      NAN
    );
  }


  Serial.println();

  Serial.println(
    "================================================"
  );

  Serial.println(
    "SEMUA PROCESSING SELESAI"
  );

  Serial.println(
    "================================================"
  );
}


// =============================================================
// 41. LOOP
// =============================================================

void loop() {

  /*
    One 60-second experiment is performed in setup().

    loop() is intentionally empty so the program
    does not automatically start another recording.
  */

  delay(1000);
}