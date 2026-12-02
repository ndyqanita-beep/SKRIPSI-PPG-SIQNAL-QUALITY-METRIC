#ifndef SQI_DSP_H
#define SQI_DSP_H

#include <Arduino.h>
#include <math.h>

// =============================================================================
// STRUKTUR FILTER BIQUAD (UNTUK BANDPASS TIME-DOMAIN 0.5 - 3.5 Hz)
// =============================================================================
struct Biquad {
  float b0, b1, b2;
  float a1, a2;
  float x1, x2;
  float y1, y2;

  void reset() {
    x1 = x2 = 0.0f;
    y1 = y2 = 0.0f;
  }

  float process(float x) {
    float y = b0 * x + b1 * x1 + b2 * x2 - a1 * y1 - a2 * y2;
    x2 = x1;
    x1 = x;
    y2 = y1;
    y1 = y;
    return y;
  }
};

inline Biquad makeLowpass(float fc, float fs) {
  Biquad q;
  const float Q = 0.70710678f;
  float w0 = 2.0f * PI * fc / fs;
  float c = cosf(w0);
  float s = sinf(w0);
  float alpha = s / (2.0f * Q);
  float b0 = (1.0f - c) / 2.0f;
  float b1 = 1.0f - c;
  float b2 = (1.0f - c) / 2.0f;
  float a0 = 1.0f + alpha;
  float a1 = -2.0f * c;
  float a2 = 1.0f - alpha;

  q.b0 = b0 / a0;
  q.b1 = b1 / a0;
  q.b2 = b2 / a0;
  q.a1 = a1 / a0;
  q.a2 = a2 / a0;
  q.reset();
  return q;
}

inline Biquad makeHighpass(float fc, float fs) {
  Biquad q;
  const float Q = 0.70710678f;
  float w0 = 2.0f * PI * fc / fs;
  float c = cosf(w0);
  float s = sinf(w0);
  float alpha = s / (2.0f * Q);
  float b0 = (1.0f + c) / 2.0f;
  float b1 = -(1.0f + c);
  float b2 = (1.0f + c) / 2.0f;
  float a0 = 1.0f + alpha;
  float a1 = -2.0f * c;
  float a2 = 1.0f - alpha;

  q.b0 = b0 / a0;
  q.b1 = b1 / a0;
  q.b2 = b2 / a0;
  q.a1 = a1 / a0;
  q.a2 = a2 / a0;
  q.reset();
  return q;
}

// =============================================================================
// BIQUAD LOWPASS ORDE 2 UNTUK AKUISISI 400 Hz -> 50 Hz
// =============================================================================
const float COEF_B0 = 0.0055427172f;
const float COEF_B1 = 0.0110854344f;
const float COEF_B2 = 0.0055427172f;
const float COEF_A1 = -1.7786317778f;
const float COEF_A2 = 0.8008026467f;

class BiquadLowPass {
public:
  float x1 = 0.0f, x2 = 0.0f;
  float y1 = 0.0f, y2 = 0.0f;
  bool initialized = false;

  void reset() {
    x1 = x2 = y1 = y2 = 0.0f;
    initialized = false;
  }

  void prime(float x) {
    x1 = x2 = x;
    y1 = y2 = x;
    initialized = true;
  }

  float process(float x) {
    if (!initialized) {
      prime(x);
      return x;
    }
    float y = COEF_B0 * x + COEF_B1 * x1 + COEF_B2 * x2 - COEF_A1 * y1 - COEF_A2 * y2;
    x2 = x1;
    x1 = x;
    y2 = y1;
    y1 = y;
    return y;
  }
};

// =============================================================================
// STRUKTUR DATA SAMPEL PPG & STATUS SESI
// =============================================================================
struct PPGSample {
  int64_t timestamp_us;
  uint32_t red;
  uint32_t ir;
  uint32_t sampleIndex;
};

enum SessionState {
  SESSION_WAIT_FINGER,
  SESSION_ACQUIRING,
  SESSION_ANALYZING,
  SESSION_RESULT_LOCKED
};

// =============================================================================
// STRUKTUR METADATA TRIAL & REFERENSI VALIDASI (ALUR SEPERTI RM4)
// =============================================================================
struct SQITrialMeta {
  char condition[20]; // Normal, After walking, After Running
  uint8_t trialNumber;
  bool active;
};

struct SQISystemSnapshot {
  bool valid;
  float hrTD;
  float hrPSD;
  float scPct;
  uint32_t agreeFrames;
  uint32_t validFrames;
  float stdWidthHz;
  float stdWidthBPM;
  uint32_t beatCount;
  uint32_t psdFrameCount;
  uint32_t samples50Hz;
  char qualityLabel[20];
};

struct SQIReferenceInput {
  bool entered;
  float refHR;
  char refQuality[20]; // Opsional: SANGAT BAIK / CUKUP BAIK / KURANG OPTIMAL / NA
};

#endif // SQI_DSP_H
