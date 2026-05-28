// Encoder debug — continuous live readout
// A = D3, B = D2

const uint8_t PIN_A = 3;
const uint8_t PIN_B = 2;

const int   PPR            = 360;
const float COUNTS_PER_REV = 4.0 * PPR;
const float DEG_PER_COUNT  = 360.0 / COUNTS_PER_REV;

volatile long count    = 0;
volatile unsigned long isrA_calls = 0;
volatile unsigned long isrB_calls = 0;

void isrA() {
  isrA_calls++;
  if (digitalRead(PIN_A) == digitalRead(PIN_B)) count--;
  else                                          count++;
}
void isrB() {
  isrB_calls++;
  if (digitalRead(PIN_A) == digitalRead(PIN_B)) count++;
  else                                          count--;
}

void setup() {
  pinMode(PIN_A, INPUT_PULLUP);
  pinMode(PIN_B, INPUT_PULLUP);
  attachInterrupt(digitalPinToInterrupt(PIN_A), isrA, CHANGE);
  attachInterrupt(digitalPinToInterrupt(PIN_B), isrB, CHANGE);
  Serial.begin(115200);
  while (!Serial) {;}
  Serial.println("=== Encoder Debug ===");
  Serial.println("Turn the shaft and watch values change.");
  Serial.println("If A or B never toggles, that pin is bad.");
  Serial.println();
  Serial.println("A_pin\tB_pin\tcount\tdeg\tisrA\tisrB");
}

void loop() {
  noInterrupts();
  long c    = count;
  unsigned long ia = isrA_calls;
  unsigned long ib = isrB_calls;
  interrupts();

  int a = digitalRead(PIN_A);
  int b = digitalRead(PIN_B);

  Serial.print(a);              Serial.print('\t');
  Serial.print(b);              Serial.print('\t');
  Serial.print(c);              Serial.print('\t');
  Serial.print(c * DEG_PER_COUNT, 2); Serial.print('\t');
  Serial.print(ia);             Serial.print('\t');
  Serial.println(ib);

  delay(100);   // 10 Hz refresh
}