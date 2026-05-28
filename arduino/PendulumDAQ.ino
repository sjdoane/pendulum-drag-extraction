const uint8_t PIN_A = 3;
const uint8_t PIN_B = 2;

const int   PPR            = 360;
const float COUNTS_PER_REV = 4.0 * PPR;
const float DEG_PER_COUNT  = 360.0 / COUNTS_PER_REV;

const unsigned long TRIAL_MS  = 30000;   // max 30 s
const unsigned long SAMPLE_US = 2000;    // 500 Hz

// Trial wire format is "t_ms,rel_count\n" (two ints). MATLAB reconstructs
// angle_deg = rel_count * DEG_PER_COUNT + releaseAngle and writes the full
// CSV. The integer-only format keeps 500 Hz well within the 115200 baud
// budget (~12 chars/sample * 500/sec = 6 KB/s vs 11.5 KB/s capacity = 52%
// UART util) with a healthy 2x safety factor before the wire saturates.

volatile long count = 0;

void isrA() {
  if (digitalRead(PIN_A) == digitalRead(PIN_B)) count--;
  else                                          count++;
}
void isrB() {
  if (digitalRead(PIN_A) == digitalRead(PIN_B)) count++;
  else                                          count--;
}

float wrapDeg(float d) {
  d = fmodf(d + 180.0f, 360.0f);
  if (d < 0) d += 360.0f;
  return d - 180.0f;
}

void setup() {
  pinMode(PIN_A, INPUT_PULLUP);
  pinMode(PIN_B, INPUT_PULLUP);
  attachInterrupt(digitalPinToInterrupt(PIN_A), isrA, CHANGE);
  attachInterrupt(digitalPinToInterrupt(PIN_B), isrB, CHANGE);
  Serial.begin(115200);
  Serial.println("READY");
}

void loop() {
  if (Serial.available()) {
    String cmd = Serial.readStringUntil('\n'); cmd.trim();
    if (cmd.startsWith("GO")) {
      float rel = 0.0f;
      int sp = cmd.indexOf(' ');
      if (sp > 0) rel = cmd.substring(sp + 1).toFloat();
      runTrial(rel);
    }
    else if (cmd == "READ") {
      // Returns the current encoder count, used by run_trial.m to
      // calibrate the zero offset and to measure release angle before
      // each trial. Does not start a trial.
      noInterrupts(); long c = count; interrupts();
      Serial.println(c);
    }
  }
}

void runTrial(float releaseAngle) {
  (void)releaseAngle;  // angle reconstruction is done MATLAB-side

  noInterrupts(); long c0 = count; interrupts();

  Serial.println("START");
  Serial.println("t_ms,rel_count");

  unsigned long t0 = millis();
  unsigned long nextSample = micros();
  bool stopReq = false;

  while (millis() - t0 < TRIAL_MS && !stopReq) {
    if (Serial.available()) {
      String cmd = Serial.readStringUntil('\n'); cmd.trim();
      if (cmd == "STOP") stopReq = true;
    }

    if ((long)(micros() - nextSample) >= 0) {
      nextSample += SAMPLE_US;
      noInterrupts(); long c = count; interrupts();
      Serial.print(millis() - t0); Serial.print(',');
      Serial.println(c - c0);
    }
  }
  Serial.println("END");
}