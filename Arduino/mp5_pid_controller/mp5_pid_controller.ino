/*
 * MP5 Balancing/Pendulum Linear-Stage Discrete PID Controller (Chapter 5.1 / 5.3.2)
 * Target: Arduino Mega 2560 (ATmega2560 @ 16 MHz)
 *
 * Hardware Interface (verified against DATASHEETS/):
 *   - Motor Driver : Cytron MD13S (6-30 V, 13 A cont, 16 kHz sign-magnitude PWM)
 *       PWM = Pin 11 (PB5 / Timer1 OC1A, 16 kHz Fast PWM Mode 14, ICR1=999)
 *       DIR = Pin 8  (HIGH = -x toward motor, LOW = +x away from motor)
 *   - Limit Switch :
 *       Single-pin mode (DUAL_LIMIT_SWITCH_PINS = 0):
 *         Both switches wired to Pin 2 (INT4) with external 10 kOhm pull-down
 *         (active HIGH = hit). Latches MODE_ESTOP until user sends `clear`.
 *       Dual-pin mode (DUAL_LIMIT_SWITCH_PINS = 1):
 *         Pin 2 (INT4) = +x limit, Pin 3 (INT5) = -x limit
 *         (matches Arduino/limit_switch_breadboard.html).
 *         Blocks only motion into the triggered end-stop.
 *       Fail-safe NC + INPUT_PULLUP upgrade:
 *         Set LIMIT_ACTIVE_HIGH = 0 and LIMIT_USE_PULLUP = 1.
 *   - Encoder      : Broadcom AEAT-9012-S06 (12-bit, 5 V native, 3-wire SSI, MSB-first)
 *       CSn = Pin 53, DO = Pin 50, CLK = Pin 52
 *       Software multi-turn unwrapping -> linear position x_mm (pitch 2.5 mm/rev).
 *   - Potentiometer: Bourns 6537 / 6538 (340 deg electrical, 10-bit ADC on A1)
 *       8-sample averaged ADC read per 100 Hz control tick.
 *
 * Control Law (100 Hz, Ts = 0.01 s, SI units: r, theta in rad; u in V):
 *   Standard 1-DOF Discrete PID matching Chapter 5.1 (eq:PID_discrete_control),
 *   Chapter 5.3.2 (eq:PID_derivative_filter), and pendulumPID.m conditional anti-windup:
 *     e[n]   = r[n] - theta[n]
 *     u_P[n] = Kp * e[n]
 *     u_D[n] = alpha * u_D[n-1] + (Kd / (Tf + Ts)) * (e[n] - e[n-1]), alpha = Tf / (Tf + Ts)
 *              (set Tf = 0 for exact unfiltered pendulumPID.m backward difference)
 *     u_I[n] = u_I[n-1] + Ki * Ts * e[n]  (conditionally clamped on +/-24 V saturation)
 *   Defaults: Kp = 32.0 V/rad, Ki = 1.00 V/(rad*s), Kd = 0.0 V*s/rad, Tf = 0.10 s
 *             (live-tunable via `p <kp> <ki> <kd> [tf]`; optional stiction `ff <V>`).
 *
 * USB Serial Protocol (115200 baud, newline-terminated, no String heap alloc):
 *   Telemetry: DATA,t_ms,ref_deg,theta_deg,x_mm,u_V,mode,lim
 *   Responses: INFO,... or ERR,...
 */

#include <Arduino.h>
#include <EEPROM.h>
#include <math.h>
#include <stddef.h>
#include <stdlib.h>
#include <string.h>

// ============================================================================
// 1. COMPILE-TIME HARDWARE CONFIGURATION
// ============================================================================

// Limit switch wiring mode:
//   0 = Single shared pin (Pin 2, both switches OR'd; latches E-STOP on hit)
//   1 = Dual pins (Pin 2 = +x limit, Pin 3 = -x limit; directional blocking)
#define DUAL_LIMIT_SWITCH_PINS 0

// Limit switch electrical polarity & pull-up:
//   Current NO + external 10 kOhm pull-down: LIMIT_ACTIVE_HIGH = 1, LIMIT_USE_PULLUP = 0
//   Fail-safe NC + internal pull-up       : LIMIT_ACTIVE_HIGH = 0, LIMIT_USE_PULLUP = 1
#define LIMIT_ACTIVE_HIGH 1
#define LIMIT_USE_PULLUP  0

// Broadcom AEAT-9012-S06 resolution (12-bit = 4096 counts/rev; supports 10..18 bits):
//   Verify on bench with `enc` command (1 full turn should wrap once cleanly 0..4095).
#define ENC_BITS 12

static_assert(ENC_BITS >= 10 && ENC_BITS <= 18, "ENC_BITS must be between 10 and 18");

// Pin assignments (Arduino Mega 2560)
constexpr uint8_t PWM_PIN       = 11;  // Timer1 OC1A (PB5)
constexpr uint8_t DIR_PIN       = 8;   // Cytron MD13S DIR
constexpr uint8_t LIMIT_POS_PIN = 2;   // INT4: shared limit (single-pin) or +x limit (dual-pin)
constexpr uint8_t LIMIT_NEG_PIN = 3;   // INT5: -x limit (dual-pin mode only)
constexpr uint8_t ENC_CS_PIN    = 53;  // AEAT-901x CSn (active LOW)
constexpr uint8_t ENC_DO_PIN    = 50;  // AEAT-901x DO
constexpr uint8_t ENC_CLK_PIN   = 52;  // AEAT-901x CLK (idle HIGH)
constexpr uint8_t POT_PIN       = A1;  // Bourns 6537/6538 wiper

// Mechanical & direction polarity constants
constexpr bool  DIR_HIGH_IS_NEG_X    = true;   // DIR=HIGH -> toward motor (-x); DIR=LOW -> away (+x)
constexpr bool  ENC_DIR_INVERT       = false;  // Flip to true if encoder decreases for +x motion
constexpr float LEAD_SCREW_PITCH_MM  = 2.5f;   // mm per motor shaft revolution

// Encoder count constants (uint32_t / int32_t safe up to 18-bit = 262144 CPR)
constexpr uint32_t ENC_CPR      = (1UL << ENC_BITS);
constexpr int32_t  ENC_HALF_CPR = (int32_t)(1UL << (ENC_BITS - 1));

// Timer1 16 kHz Fast PWM (Mode 14: TOP = ICR1 = 999, prescaler = 1)
// f_PWM = 16,000,000 / (1 * (999 + 1)) = 16,000 Hz
constexpr uint16_t PWM_TOP = 999;

// Control timing (100 Hz fixed period)
constexpr uint32_t CONTROL_PERIOD_US = 10000UL;
constexpr float    TS_SEC            = 0.01f;

// Electrical & safety limits
constexpr float V_SUPPLY_MAX       = 24.0f;   // Motor supply voltage (V)
constexpr float JOG_MAX_V          = 12.0f;   // Normal open-loop jog clamp (V)
constexpr float JOG_RECOVERY_MAX_V = 6.0f;    // Cautious jog clamp when backing off active limit (V)
constexpr float REF_MAX_ABS_DEG    = 170.0f;  // Max allowed setpoint magnitude (deg)
constexpr float DEG_TO_RAD_F       = 0.017453292519943295f;

// Stiction feedforward deadband thresholds (prevents limit-cycle chatter)
constexpr float FF_MIN_UPID_V   = 0.05f;
constexpr float FF_MIN_ERR_DEG  = 0.15f;

// Factory default controller & sensor calibration parameters (Chapter 5.1 / 5.3.2)
constexpr float DEFAULT_POT_ZERO_ADC = 512.0f;
constexpr float DEFAULT_DEG_PER_ADC  = 340.0f / 1023.0f;  // ~0.332356 deg/LSB (Bourns 6537/6538)
constexpr float DEFAULT_KP           = 32.0f;             // V/rad  (Chapter 5.1 / pendulumPID.m)
constexpr float DEFAULT_KI           = 1.0f;              // V/(rad*s)
constexpr float DEFAULT_KD           = 0.0f;              // V*s/rad (true PI; use `p 32 0.15 -1` for exact pendulumPID.m)
constexpr float DEFAULT_TF           = 0.10f;             // s (Chapter 5.3.2 derivative filter; 0 = unfiltered)
constexpr float DEFAULT_U_FF         = 0.0f;              // V

// ============================================================================
// 2. DATA STRUCTURES & GLOBAL STATE
// ============================================================================

enum ControllerMode : uint8_t {
  MODE_IDLE        = 0,
  MODE_CLOSED_LOOP = 1,
  MODE_JOG         = 2,
  MODE_ESTOP       = 3
};

constexpr uint32_t EEPROM_MAGIC   = 0x4D503550UL;  // "MP5P"
constexpr uint16_t EEPROM_VERSION = 2;

struct ConfigData {
  uint32_t magic;
  uint16_t version;
  uint16_t reserved;
  float    pot_zero_adc;
  float    deg_per_adc;
  float    kp;
  float    ki;
  float    kd;
  float    tf;
  float    u_ff;
  uint32_t crc32;
};

static ConfigData     g_cfg;
static ControllerMode g_mode             = MODE_IDLE;
static bool           g_telemetryEnabled = true;

// ISR-shared limit flags (always accessed carefully with interrupts)
static volatile bool g_limitFaultLatched = false;
static volatile bool g_limitPosHit       = false;
static volatile bool g_limitNegHit       = false;

// Single-pin mode: allows cautious manual jog off an already-pressed switch after `clear`
static bool g_limitOverrideJogOnly = false;

// Controller state (SI units: rad, V)
static float g_refDeg       = 0.0f;
static float g_jogVolts     = 0.0f;
static float g_lastCmdV     = 0.0f;
static float g_ctrlI        = 0.0f;
static float g_ctrlD        = 0.0f;
static float g_ctrlPrevERad = 0.0f;
static float g_alphaD       = 0.0f;
static float g_betaD        = 0.0f;

// Latest sensor readings
static float    g_potAdcAvg          = DEFAULT_POT_ZERO_ADC;
static float    g_thetaDeg           = 0.0f;
static uint32_t g_encPrevRaw         = 0;
static int32_t  g_encUnwrappedCounts = 0;
static float    g_xMm                = 0.0f;

// Loop timing & diagnostics
static uint32_t g_nextTickUs   = 0;
static uint32_t g_overrunCount = 0;

// Serial RX line buffer (zero heap allocation)
constexpr uint8_t RX_BUF_SIZE = 96;
static char    g_rxBuf[RX_BUF_SIZE];
static uint8_t g_rxLen      = 0;
static bool    g_rxOverflow = false;

// ============================================================================
// 3. UTILITY HELPERS & EEPROM CRC-32
// ============================================================================

static inline float clampFloat(float val, float lo, float hi) {
  if (val < lo) return lo;
  if (val > hi) return hi;
  return val;
}

static uint32_t computeConfigCrc32(const ConfigData& cfg) {
  const uint8_t* data = reinterpret_cast<const uint8_t*>(&cfg);
  const size_t   len  = offsetof(ConfigData, crc32);
  uint32_t       crc  = 0xFFFFFFFFUL;
  for (size_t i = 0; i < len; ++i) {
    crc ^= data[i];
    for (uint8_t bit = 0; bit < 8; ++bit) {
      if (crc & 1UL) {
        crc = (crc >> 1) ^ 0xEDB88320UL;
      } else {
        crc >>= 1;
      }
    }
  }
  return ~crc;
}

static void updateDerivativeFilterCoeffs() {
  const float denom = g_cfg.tf + TS_SEC;
  if (denom > 1e-6f) {
    g_alphaD = g_cfg.tf / denom;
    g_betaD  = g_cfg.kd / denom;
  } else {
    g_alphaD = 0.0f;
    g_betaD  = 0.0f;
  }
}

static void loadDefaultConfig() {
  g_cfg.magic        = EEPROM_MAGIC;
  g_cfg.version      = EEPROM_VERSION;
  g_cfg.reserved     = 0;
  g_cfg.pot_zero_adc = DEFAULT_POT_ZERO_ADC;
  g_cfg.deg_per_adc  = DEFAULT_DEG_PER_ADC;
  g_cfg.kp           = DEFAULT_KP;
  g_cfg.ki           = DEFAULT_KI;
  g_cfg.kd           = DEFAULT_KD;
  g_cfg.tf           = DEFAULT_TF;
  g_cfg.u_ff         = DEFAULT_U_FF;
  g_cfg.crc32        = computeConfigCrc32(g_cfg);
  updateDerivativeFilterCoeffs();
}

static bool isConfigSane(const ConfigData& cfg) {
  if (cfg.magic != EEPROM_MAGIC || cfg.version != EEPROM_VERSION) return false;
  if (cfg.crc32 != computeConfigCrc32(cfg)) return false;
  if (!isfinite(cfg.pot_zero_adc) || !isfinite(cfg.deg_per_adc)) return false;
  if (!isfinite(cfg.kp) || !isfinite(cfg.ki) || !isfinite(cfg.kd)) return false;
  if (!isfinite(cfg.tf) || !isfinite(cfg.u_ff)) return false;
  if (cfg.kp < 0.0f || cfg.ki < 0.0f || fabsf(cfg.kd) > 100.0f) return false;
  if (cfg.tf < 0.0f || cfg.tf > 10.0f) return false;
  if (cfg.u_ff < 0.0f || cfg.u_ff > 10.0f) return false;
  if (fabsf(cfg.deg_per_adc) < 1e-4f || fabsf(cfg.deg_per_adc) > 10.0f) return false;
  return true;
}

static bool loadConfigFromEeprom() {
  ConfigData loaded;
  EEPROM.get(0, loaded);
  if (isConfigSane(loaded)) {
    g_cfg = loaded;
    updateDerivativeFilterCoeffs();
    return true;
  }
  loadDefaultConfig();
  return false;
}

static bool saveConfigToEeprom() {
  g_cfg.magic    = EEPROM_MAGIC;
  g_cfg.version  = EEPROM_VERSION;
  g_cfg.reserved = 0;
  g_cfg.crc32    = computeConfigCrc32(g_cfg);
  EEPROM.put(0, g_cfg);

  ConfigData verify;
  EEPROM.get(0, verify);
  return isConfigSane(verify) && (verify.crc32 == g_cfg.crc32);
}

// ============================================================================
// 4. MOTOR DRIVER (TIMER1 16 kHz FAST PWM ON PIN 11 + DIR ON PIN 8)
// ============================================================================

// Hardware-immediate PWM cut (safe to call from ISR or main context)
static inline void emergencyCutMotorPWM() {
  TCCR1A &= ~(1 << COM1A1);
  digitalWrite(PWM_PIN, LOW);
  OCR1A = 0;
}

static void setupTimer1Pwm16kHz() {
  pinMode(PWM_PIN, OUTPUT);
  digitalWrite(PWM_PIN, LOW);
  pinMode(DIR_PIN, OUTPUT);
  digitalWrite(DIR_PIN, LOW);

  noInterrupts();
  TCCR1A = 0;
  TCCR1B = 0;
  TCNT1  = 0;
  ICR1   = PWM_TOP;  // 999 -> 16 kHz
  OCR1A  = 0;
  // Fast PWM Mode 14 (WGM13=1, WGM12=1, WGM11=1, WGM10=0), prescaler = 1 (CS10=1)
  // Keep COM1A1=0 for glitch-free 0% duty (active low-side brake on MD13S)
  TCCR1A = (1 << WGM11);
  TCCR1B = (1 << WGM13) | (1 << WGM12) | (1 << CS10);
  interrupts();
}

static void motorStop() {
  noInterrupts();
  emergencyCutMotorPWM();
  interrupts();
  g_lastCmdV = 0.0f;
}

// Apply signed motor voltage u_V in [-24.0, +24.0] V (+V = +x away from motor)
static void applyMotorVoltage(float u_V) {
  u_V = clampFloat(u_V, -V_SUPPLY_MAX, V_SUPPLY_MAX);

  const float magV = fabsf(u_V);
  if (magV < 1e-3f) {
    motorStop();
    return;
  }

  const bool dirHigh = (u_V < 0.0f) ? DIR_HIGH_IS_NEG_X : !DIR_HIGH_IS_NEG_X;
  uint16_t   counts  = (uint16_t)((magV / V_SUPPLY_MAX) * (float)PWM_TOP + 0.5f);
  if (counts > PWM_TOP) counts = PWM_TOP;

  if (counts == 0) {
    motorStop();
    return;
  }

  noInterrupts();
  // Atomic check inside critical section so an ISR cut cannot be overwritten
  if (g_limitFaultLatched) {
    emergencyCutMotorPWM();
    interrupts();
    g_lastCmdV = 0.0f;
    return;
  }
  digitalWrite(DIR_PIN, dirHigh ? HIGH : LOW);
  OCR1A = counts;
  TCCR1A |= (1 << COM1A1);
  interrupts();

  g_lastCmdV = u_V;
}

// ============================================================================
// 5. LIMIT SWITCHES & HARDWARE ISRs
// ============================================================================

static inline bool isLimitPinActive(uint8_t pin) {
#if LIMIT_ACTIVE_HIGH
  return digitalRead(pin) == HIGH;
#else
  return digitalRead(pin) == LOW;
#endif
}

static inline bool isLimitPosActive() {
  return isLimitPinActive(LIMIT_POS_PIN);
}

#if DUAL_LIMIT_SWITCH_PINS
static inline bool isLimitNegActive() {
  return isLimitPinActive(LIMIT_NEG_PIN);
}
#endif

static void onLimitPosOrSharedISR() {
  emergencyCutMotorPWM();
#if DUAL_LIMIT_SWITCH_PINS
  g_limitPosHit = true;
#else
  g_limitFaultLatched = true;
#endif
}

#if DUAL_LIMIT_SWITCH_PINS
static void onLimitNegISR() {
  emergencyCutMotorPWM();
  g_limitNegHit = true;
}
#endif

static void setupLimitSwitches() {
#if LIMIT_USE_PULLUP
  constexpr uint8_t pinModeCfg = INPUT_PULLUP;
#else
  constexpr uint8_t pinModeCfg = INPUT;
#endif

#if LIMIT_ACTIVE_HIGH
  constexpr int isrEdge = RISING;
#else
  constexpr int isrEdge = FALLING;
#endif

  pinMode(LIMIT_POS_PIN, pinModeCfg);
  attachInterrupt(digitalPinToInterrupt(LIMIT_POS_PIN), onLimitPosOrSharedISR, isrEdge);

#if DUAL_LIMIT_SWITCH_PINS
  pinMode(LIMIT_NEG_PIN, pinModeCfg);
  attachInterrupt(digitalPinToInterrupt(LIMIT_NEG_PIN), onLimitNegISR, isrEdge);
#else
  // If shared switch is already pressed at boot, latch E-stop immediately
  if (isLimitPosActive()) {
    g_limitFaultLatched = true;
    g_mode              = MODE_ESTOP;
  }
#endif
}

// Telemetry limit bitmask:
//   bit 0 (1): +x limit active (or shared limit active in single-pin mode)
//   bit 1 (2): -x limit active (dual-pin mode only)
//   bit 2 (4): E-stop latched
static uint8_t getLimitBitmask() {
  uint8_t mask = 0;
  if (isLimitPosActive()) mask |= 0x01;
#if DUAL_LIMIT_SWITCH_PINS
  if (isLimitNegActive()) mask |= 0x02;
#endif
  if (g_limitFaultLatched || g_mode == MODE_ESTOP) mask |= 0x04;
  return mask;
}

// ============================================================================
// 6. SENSORS: AEAT-901x-S06 3-WIRE SSI ENCODER & BOURNS 6537/6538 POT
// ============================================================================

static uint32_t readEncoderRaw() {
  uint32_t raw = 0;
  digitalWrite(ENC_CS_PIN, LOW);
  delayMicroseconds(1);  // t_CLKFE >= 300 ns

  for (uint8_t i = 0; i < ENC_BITS; ++i) {
    digitalWrite(ENC_CLK_PIN, LOW);
    delayMicroseconds(1);
    digitalWrite(ENC_CLK_PIN, HIGH);
    delayMicroseconds(1);  // t_DO valid <= 375 ns
    raw = (raw << 1) | (uint32_t)(digitalRead(ENC_DO_PIN) ? 1U : 0U);
  }

  digitalWrite(ENC_CS_PIN, HIGH);
  delayMicroseconds(1);  // t_CS >= 200 ns
  return raw;
}

static void setupEncoder() {
  pinMode(ENC_CS_PIN, OUTPUT);
  pinMode(ENC_CLK_PIN, OUTPUT);
  pinMode(ENC_DO_PIN, INPUT);
  digitalWrite(ENC_CS_PIN, HIGH);
  digitalWrite(ENC_CLK_PIN, HIGH);

  delay(15);  // AEAT-901x power-up settling t_CF <= 10 ms
  g_encPrevRaw         = readEncoderRaw();
  g_encUnwrappedCounts = 0;
  g_xMm                = 0.0f;
}

static void updateEncoderPosition() {
  const uint32_t raw = readEncoderRaw();
  int32_t delta = (int32_t)raw - (int32_t)g_encPrevRaw;
  if (delta > ENC_HALF_CPR) {
    delta -= (int32_t)ENC_CPR;
  } else if (delta < -ENC_HALF_CPR) {
    delta += (int32_t)ENC_CPR;
  }
  if (ENC_DIR_INVERT) {
    delta = -delta;
  }
  g_encPrevRaw = raw;
  g_encUnwrappedCounts += delta;
  g_xMm = ((float)g_encUnwrappedCounts / (float)ENC_CPR) * LEAD_SCREW_PITCH_MM;
}

static float readPotAveraged(uint8_t numSamples) {
  uint32_t sum = 0;
  for (uint8_t i = 0; i < numSamples; ++i) {
    sum += (uint16_t)analogRead(POT_PIN);
  }
  return (float)sum / (float)numSamples;
}

static void updatePotAngle() {
  g_potAdcAvg = readPotAveraged(8);
  g_thetaDeg  = (g_potAdcAvg - g_cfg.pot_zero_adc) * g_cfg.deg_per_adc;
}

// ============================================================================
// 7. CONTROLLER CORE (100 Hz FIXED-PERIOD TICK)
// ============================================================================

static void resetControllerStatesBumpless(float currentThetaDeg) {
  g_ctrlI        = 0.0f;
  g_ctrlD        = 0.0f;
  g_ctrlPrevERad = (g_refDeg - currentThetaDeg) * DEG_TO_RAD_F;
}

static const char* modeToString(ControllerMode m) {
  switch (m) {
    case MODE_IDLE:        return "IDLE";
    case MODE_CLOSED_LOOP: return "CL";
    case MODE_JOG:         return "JOG";
    case MODE_ESTOP:       return "ESTOP";
    default:               return "UNK";
  }
}

static void emitTelemetry(uint32_t nowMs, uint8_t limMask) {
  Serial.print(F("DATA,"));
  Serial.print(nowMs);
  Serial.print(',');
  Serial.print(g_refDeg, 2);
  Serial.print(',');
  Serial.print(g_thetaDeg, 2);
  Serial.print(',');
  Serial.print(g_xMm, 2);
  Serial.print(',');
  Serial.print(g_lastCmdV, 2);
  Serial.print(',');
  Serial.print(modeToString(g_mode));
  Serial.print(',');
  Serial.println(limMask);
}

static void runControlTick() {
  // 1. Sample sensors
  updatePotAngle();
  updateEncoderPosition();

  // 2. Enforce limit switch safety
#if !DUAL_LIMIT_SWITCH_PINS
  const bool limActive = isLimitPosActive();
  if (!limActive && g_limitOverrideJogOnly) {
    g_limitOverrideJogOnly = false;
  }
  if (g_limitFaultLatched || (limActive && !g_limitOverrideJogOnly)) {
    if (g_mode != MODE_ESTOP) {
      g_mode = MODE_ESTOP;
      g_limitFaultLatched = true;
      motorStop();
      resetControllerStatesBumpless(g_thetaDeg);
      Serial.println(F("ERR,LIMIT_ESTOP_TRIGGERED"));
    } else {
      motorStop();
    }
  }
#else
  const bool limPosActive = isLimitPosActive();
  const bool limNegActive = isLimitNegActive();
  if (g_limitPosHit && !limPosActive) {
    noInterrupts();
    g_limitPosHit = false;
    interrupts();
  }
  if (g_limitNegHit && !limNegActive) {
    noInterrupts();
    g_limitNegHit = false;
    interrupts();
  }
#endif

  // 3. Execute active mode
  switch (g_mode) {
    case MODE_CLOSED_LOOP: {
      const float r_rad = g_refDeg * DEG_TO_RAD_F;
      const float y_rad = g_thetaDeg * DEG_TO_RAD_F;
      const float e_rad = r_rad - y_rad;
      const float e_deg = g_refDeg - g_thetaDeg;

      // Exact Chapter 5.1 / 5.3.2 / pendulumPID.m discrete 1-DOF PID equations
      const float P    = g_cfg.kp * e_rad;
      const float D    = g_alphaD * g_ctrlD + g_betaD * (e_rad - g_ctrlPrevERad);
      const float base = P + D;
      const float dI   = g_cfg.ki * TS_SEC * e_rad;
      const float proposed = base + (g_ctrlI + dI);

      bool blockedByLimit = false;
#if DUAL_LIMIT_SWITCH_PINS
      if ((limPosActive && proposed > 0.0f) || (limNegActive && proposed < 0.0f)) {
        blockedByLimit = true;
      }
#endif

      // Conditional integration anti-windup (matching pendulumPID.m)
      const bool satPos = (proposed >  V_SUPPLY_MAX) && (dI > 0.0f);
      const bool satNeg = (proposed < -V_SUPPLY_MAX) && (dI < 0.0f);
      if (!satPos && !satNeg && !blockedByLimit) {
        g_ctrlI = clampFloat(g_ctrlI + dI, -V_SUPPLY_MAX, V_SUPPLY_MAX);
      }

      const float v     = base + g_ctrlI;
      const float u_pid = clampFloat(v, -V_SUPPLY_MAX, V_SUPPLY_MAX);

      // Optional stiction/deadband feedforward (gated to avoid limit-cycle chatter)
      float u_cmd = u_pid;
      if (g_cfg.u_ff > 0.0f && fabsf(u_pid) > FF_MIN_UPID_V && fabsf(e_deg) > FF_MIN_ERR_DEG) {
        u_cmd += (u_pid > 0.0f) ? g_cfg.u_ff : -g_cfg.u_ff;
        u_cmd = clampFloat(u_cmd, -V_SUPPLY_MAX, V_SUPPLY_MAX);
      }

#if DUAL_LIMIT_SWITCH_PINS
      if ((limPosActive && u_cmd > 0.0f) || (limNegActive && u_cmd < 0.0f)) {
        u_cmd = 0.0f;
      }
#endif

      g_ctrlD        = D;
      g_ctrlPrevERad = e_rad;
      applyMotorVoltage(u_cmd);
      break;
    }

    case MODE_JOG: {
      float u_cmd = g_jogVolts;
#if DUAL_LIMIT_SWITCH_PINS
      if ((limPosActive && u_cmd > 0.0f) || (limNegActive && u_cmd < 0.0f)) {
        u_cmd = 0.0f;
      }
#endif
      applyMotorVoltage(u_cmd);
      break;
    }

    case MODE_IDLE:
    case MODE_ESTOP:
    default:
      motorStop();
      break;
  }

  // 4. Emit telemetry if enabled
  if (g_telemetryEnabled) {
    emitTelemetry(millis(), getLimitBitmask());
  }
}

// ============================================================================
// 8. SERIAL COMMAND PARSER (115200 BAUD, ZERO HEAP ALLOCATION)
// ============================================================================

static const char* skipSpaces(const char* p) {
  while (*p == ' ' || *p == '\t') ++p;
  return p;
}

static bool parseFloatToken(const char*& p, float& outVal) {
  p = skipSpaces(p);
  if (*p == '\0') return false;
  char* endPtr = nullptr;
  double v = strtod(p, &endPtr);
  if (endPtr == p) return false;
  if (*endPtr != '\0' && *endPtr != ' ' && *endPtr != '\t') return false;
  if (!isfinite(v)) return false;
  outVal = (float)v;
  p = endPtr;
  return true;
}

static void printHelp() {
  Serial.println(F("INFO,HELP,r <deg> | <deg>       : Set closed-loop angle reference (deg)"));
  Serial.println(F("INFO,HELP,s                     : Stop motor (clears E-stop if limit released)"));
  Serial.println(F("INFO,HELP,clear                 : Clear E-stop latch (jog-only if limit still active)"));
  Serial.println(F("INFO,HELP,z                     : Zero theta_deg and x_mm at current position"));
  Serial.println(F("INFO,HELP,c0                    : Capture 64-sample pot_zero_adc at 0 deg"));
  Serial.println(F("INFO,HELP,c1 <known_deg>        : Capture 64-sample scale (deg/ADC & deg/V)"));
  Serial.println(F("INFO,HELP,save                  : Save calibration, PID, u_ff to EEPROM"));
  Serial.println(F("INFO,HELP,defaults              : Restore factory defaults in RAM"));
  Serial.println(F("INFO,HELP,j <volts>             : Safe open-loop jog (-12..+12 V; 0 stops)"));
  Serial.println(F("INFO,HELP,p <kp> <ki> <kd> [tf] : Set 1-DOF PID gains (SI: V/rad; tf=0 unfiltered)"));
  Serial.println(F("INFO,HELP,ff <volts>            : Set stiction feedforward (0..5 V)"));
  Serial.println(F("INFO,HELP,t 0|1                 : Disable/enable 100 Hz DATA telemetry"));
  Serial.println(F("INFO,HELP,enc                   : Raw AEAT-901x encoder diagnostics"));
  Serial.println(F("INFO,HELP,status                : Print full controller status & config"));
}

static void printStatus() {
  Serial.print(F("INFO,STATUS,mode="));
  Serial.print(modeToString(g_mode));
  Serial.print(F(",lim="));
  Serial.print(getLimitBitmask());
  Serial.print(F(",dual_lim="));
  Serial.print(DUAL_LIMIT_SWITCH_PINS);
  Serial.print(F(",ref_deg="));
  Serial.print(g_refDeg, 2);
  Serial.print(F(",theta_deg="));
  Serial.print(g_thetaDeg, 2);
  Serial.print(F(",adc="));
  Serial.print(g_potAdcAvg, 2);
  Serial.print(F(",x_mm="));
  Serial.print(g_xMm, 2);
  Serial.print(F(",u_V="));
  Serial.print(g_lastCmdV, 2);
  Serial.print(F(",overruns="));
  Serial.print(g_overrunCount);
  Serial.print(F(",telem="));
  Serial.println(g_telemetryEnabled ? 1 : 0);

  Serial.print(F("INFO,CFG,kp="));
  Serial.print(g_cfg.kp, 4);
  Serial.print(F(",ki="));
  Serial.print(g_cfg.ki, 4);
  Serial.print(F(",kd="));
  Serial.print(g_cfg.kd, 4);
  Serial.print(F(",tf="));
  Serial.print(g_cfg.tf, 4);
  Serial.print(F(",u_ff="));
  Serial.print(g_cfg.u_ff, 3);
  Serial.print(F(",pot_zero_adc="));
  Serial.print(g_cfg.pot_zero_adc, 2);
  Serial.print(F(",deg_per_adc="));
  Serial.println(g_cfg.deg_per_adc, 6);
}

static void handleSetpointCommand(float deg) {
  if (g_mode == MODE_ESTOP || g_limitFaultLatched) {
    Serial.println(F("ERR,ESTOP_LATCHED"));
    return;
  }
#if !DUAL_LIMIT_SWITCH_PINS
  if (isLimitPosActive()) {
    Serial.println(F("ERR,LIMIT_ACTIVE_JOG_OFF_FIRST"));
    return;
  }
#endif
  if (fabsf(deg) > REF_MAX_ABS_DEG) {
    Serial.println(F("ERR,REF_OUT_OF_RANGE"));
    return;
  }

  g_refDeg = deg;
  if (g_mode != MODE_CLOSED_LOOP) {
    resetControllerStatesBumpless(g_thetaDeg);
    g_mode = MODE_CLOSED_LOOP;
  }
  Serial.print(F("INFO,REF,"));
  Serial.println(g_refDeg, 2);
}

static void processCommandLine(char* line) {
  const char* p = skipSpaces(line);
  if (*p == '\0') return;

  // Bare float shortcut -> setpoint command
  {
    const char* testPtr = p;
    float bareDeg = 0.0f;
    if (parseFloatToken(testPtr, bareDeg) && *skipSpaces(testPtr) == '\0') {
      handleSetpointCommand(bareDeg);
      return;
    }
  }

  // Extract command verb (first whitespace-delimited token)
  char cmd[16];
  uint8_t ci = 0;
  while (*p != '\0' && *p != ' ' && *p != '\t' && ci < sizeof(cmd) - 1) {
    char c = *p++;
    if (c >= 'A' && c <= 'Z') c = (char)(c - 'A' + 'a');  // case-insensitive
    cmd[ci++] = c;
  }
  cmd[ci] = '\0';

  if (strcmp(cmd, "r") == 0) {
    float deg = 0.0f;
    if (!parseFloatToken(p, deg)) {
      Serial.println(F("ERR,USAGE_r_<deg>"));
      return;
    }
    handleSetpointCommand(deg);
  } else if (strcmp(cmd, "s") == 0) {
    motorStop();
    resetControllerStatesBumpless(g_thetaDeg);
    g_jogVolts = 0.0f;
    if (g_mode == MODE_ESTOP || g_limitFaultLatched) {
#if !DUAL_LIMIT_SWITCH_PINS
      if (isLimitPosActive()) {
        Serial.println(F("ERR,ESTOP_LIMIT_STILL_ACTIVE_USE_CLEAR"));
        return;
      }
#endif
      noInterrupts();
      g_limitFaultLatched = false;
      g_limitPosHit       = false;
      g_limitNegHit       = false;
      interrupts();
      g_limitOverrideJogOnly = false;
      g_mode = MODE_IDLE;
      Serial.println(F("INFO,STOPPED_ESTOP_CLEARED"));
    } else {
      g_mode = MODE_IDLE;
      Serial.println(F("INFO,STOPPED"));
    }
  } else if (strcmp(cmd, "clear") == 0) {
    motorStop();
    resetControllerStatesBumpless(g_thetaDeg);
    g_jogVolts = 0.0f;
    noInterrupts();
    g_limitFaultLatched = false;
    g_limitPosHit       = false;
    g_limitNegHit       = false;
    interrupts();
    g_mode = MODE_IDLE;
#if !DUAL_LIMIT_SWITCH_PINS
    if (isLimitPosActive()) {
      g_limitOverrideJogOnly = true;
      Serial.println(F("INFO,ESTOP_CLEARED_SWITCH_ACTIVE_JOG_ONLY"));
    } else {
      g_limitOverrideJogOnly = false;
      Serial.println(F("INFO,ESTOP_CLEARED"));
    }
#else
    Serial.println(F("INFO,ESTOP_CLEARED"));
#endif
  } else if (strcmp(cmd, "z") == 0) {
    const float adcNow = readPotAveraged(16);
    g_cfg.pot_zero_adc   = adcNow;
    g_potAdcAvg          = adcNow;
    g_thetaDeg           = 0.0f;
    g_encPrevRaw         = readEncoderRaw();
    g_encUnwrappedCounts = 0;
    g_xMm                = 0.0f;
    if (g_mode == MODE_CLOSED_LOOP) {
      g_refDeg = 0.0f;
      resetControllerStatesBumpless(0.0f);
    }
    Serial.print(F("INFO,ZEROED,pot_zero_adc="));
    Serial.print(g_cfg.pot_zero_adc, 2);
    Serial.print(F(",enc_raw="));
    Serial.println(g_encPrevRaw);
  } else if (strcmp(cmd, "c0") == 0) {
    const float adc0 = readPotAveraged(64);
    g_cfg.pot_zero_adc = adc0;
    g_potAdcAvg        = adc0;
    g_thetaDeg         = 0.0f;
    const float adcV   = adc0 * (5.0f / 1023.0f);
    Serial.print(F("INFO,C0,pot_zero_adc="));
    Serial.print(adc0, 2);
    Serial.print(F(",adc_V="));
    Serial.println(adcV, 4);
  } else if (strcmp(cmd, "c1") == 0) {
    float knownDeg = 0.0f;
    if (!parseFloatToken(p, knownDeg) || fabsf(knownDeg) < 1.0f) {
      Serial.println(F("ERR,USAGE_c1_<known_deg>"));
      return;
    }
    const float adc1  = readPotAveraged(64);
    const float dAdc  = adc1 - g_cfg.pot_zero_adc;
    if (fabsf(dAdc) < 5.0f) {
      Serial.println(F("ERR,CAL_SPAN_TOO_SMALL"));
      return;
    }
    g_cfg.deg_per_adc  = knownDeg / dAdc;
    const float degPerV = g_cfg.deg_per_adc * (1023.0f / 5.0f);
    Serial.print(F("INFO,C1,deg_per_adc="));
    Serial.print(g_cfg.deg_per_adc, 6);
    Serial.print(F(",deg_per_V="));
    Serial.println(degPerV, 3);
  } else if (strcmp(cmd, "save") == 0) {
    if (saveConfigToEeprom()) {
      Serial.print(F("INFO,SAVED,crc=0x"));
      Serial.println(g_cfg.crc32, HEX);
    } else {
      Serial.println(F("ERR,EEPROM_VERIFY_FAILED"));
    }
  } else if (strcmp(cmd, "defaults") == 0) {
    loadDefaultConfig();
    Serial.println(F("INFO,DEFAULTS_RESTORED"));
  } else if (strcmp(cmd, "j") == 0) {
    if (g_mode == MODE_ESTOP || g_limitFaultLatched) {
      Serial.println(F("ERR,ESTOP_LATCHED"));
      return;
    }
    float volts = 0.0f;
    if (!parseFloatToken(p, volts)) {
      Serial.println(F("ERR,USAGE_j_<volts>"));
      return;
    }
    const float maxJog = g_limitOverrideJogOnly ? JOG_RECOVERY_MAX_V : JOG_MAX_V;
    volts = clampFloat(volts, -maxJog, maxJog);
    if (fabsf(volts) < 1e-3f) {
      motorStop();
      g_jogVolts = 0.0f;
      g_mode     = MODE_IDLE;
      Serial.println(F("INFO,JOG,0.00"));
    } else {
      g_jogVolts = volts;
      g_mode     = MODE_JOG;
      Serial.print(F("INFO,JOG,"));
      Serial.println(g_jogVolts, 2);
    }
  } else if (strcmp(cmd, "p") == 0) {
    float kp = 0.0f, ki = 0.0f, kd = 0.0f;
    float tf = g_cfg.tf;
    if (!parseFloatToken(p, kp) || !parseFloatToken(p, ki) || !parseFloatToken(p, kd)) {
      Serial.println(F("ERR,USAGE_p_<kp>_<ki>_<kd>_[tf]"));
      return;
    }
    const char* pOpt = skipSpaces(p);
    if (*pOpt != '\0' && !parseFloatToken(p, tf)) {
      Serial.println(F("ERR,USAGE_p_<kp>_<ki>_<kd>_[tf]"));
      return;
    }
    if (kp < 0.0f || ki < 0.0f || fabsf(kd) > 100.0f || tf < 0.0f || tf > 10.0f) {
      Serial.println(F("ERR,PID_PARAM_OUT_OF_RANGE"));
      return;
    }
    g_cfg.kp = kp;
    g_cfg.ki = ki;
    g_cfg.kd = kd;
    g_cfg.tf = tf;
    updateDerivativeFilterCoeffs();
    Serial.print(F("INFO,PID,kp="));
    Serial.print(g_cfg.kp, 4);
    Serial.print(F(",ki="));
    Serial.print(g_cfg.ki, 4);
    Serial.print(F(",kd="));
    Serial.print(g_cfg.kd, 4);
    Serial.print(F(",tf="));
    Serial.println(g_cfg.tf, 4);
  } else if (strcmp(cmd, "ff") == 0) {
    float uff = 0.0f;
    if (!parseFloatToken(p, uff) || uff < 0.0f || uff > 5.0f) {
      Serial.println(F("ERR,USAGE_ff_<0..5V>"));
      return;
    }
    g_cfg.u_ff = uff;
    Serial.print(F("INFO,FF,"));
    Serial.println(g_cfg.u_ff, 3);
  } else if (strcmp(cmd, "t") == 0) {
    float flag = 0.0f;
    if (!parseFloatToken(p, flag)) {
      Serial.println(F("ERR,USAGE_t_0_or_1"));
      return;
    }
    g_telemetryEnabled = (flag >= 0.5f);
    Serial.print(F("INFO,TELEMETRY,"));
    Serial.println(g_telemetryEnabled ? 1 : 0);
  } else if (strcmp(cmd, "enc") == 0) {
    const uint32_t raw      = readEncoderRaw();
    const float    angleDeg = ((float)raw / (float)ENC_CPR) * 360.0f;
    Serial.print(F("INFO,ENC,bits="));
    Serial.print(ENC_BITS);
    Serial.print(F(",raw="));
    Serial.print(raw);
    Serial.print(F(",angle_deg="));
    Serial.print(angleDeg, 3);
    Serial.print(F(",unwrapped="));
    Serial.print(g_encUnwrappedCounts);
    Serial.print(F(",x_mm="));
    Serial.println(g_xMm, 3);
  } else if (strcmp(cmd, "status") == 0) {
    printStatus();
  } else if (strcmp(cmd, "h") == 0 || strcmp(cmd, "?") == 0) {
    printHelp();
  } else {
    Serial.print(F("ERR,UNKNOWN_CMD,"));
    Serial.println(cmd);
  }
}

static void pollSerialInput() {
  while (Serial.available() > 0) {
    const char c = (char)Serial.read();
    if (c == '\r') continue;
    if (c == '\n') {
      if (g_rxOverflow) {
        g_rxOverflow = false;
        g_rxLen      = 0;
        Serial.println(F("ERR,LINE_TOO_LONG"));
      } else {
        g_rxBuf[g_rxLen] = '\0';
        g_rxLen          = 0;
        processCommandLine(g_rxBuf);
      }
    } else {
      if (g_rxLen < RX_BUF_SIZE - 1) {
        g_rxBuf[g_rxLen++] = c;
      } else {
        g_rxOverflow = true;
      }
    }
  }
}

// ============================================================================
// 9. ARDUINO SETUP & MAIN LOOP
// ============================================================================

void setup() {
  // Drive motor PWM LOW immediately before anything else (MD13S active brake)
  setupTimer1Pwm16kHz();

  Serial.begin(115200);
  setupLimitSwitches();
  setupEncoder();

  const bool loadedEeprom = loadConfigFromEeprom();

  // Prime initial sensor readings & bumpless controller state
  updatePotAngle();
  resetControllerStatesBumpless(g_thetaDeg);

  Serial.println(F("INFO,BOOT,MP5_PID_CONTROLLER_V1"));
  if (loadedEeprom) {
    Serial.println(F("INFO,CONFIG_LOADED_EEPROM"));
  } else {
    Serial.println(F("INFO,CONFIG_DEFAULTS"));
  }
  if (g_mode == MODE_ESTOP) {
    Serial.println(F("ERR,BOOT_LIMIT_ACTIVE_ESTOP"));
  }
  printStatus();

  g_nextTickUs = micros() + CONTROL_PERIOD_US;
}

void loop() {
  pollSerialInput();

  const uint32_t nowUs = micros();
  if ((int32_t)(nowUs - g_nextTickUs) >= 0) {
    g_nextTickUs += CONTROL_PERIOD_US;
    if ((int32_t)(nowUs - g_nextTickUs) >= 0) {
      ++g_overrunCount;
      g_nextTickUs = nowUs + CONTROL_PERIOD_US;
    }
    runControlTick();
  }
}
