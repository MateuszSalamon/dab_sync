# DAB+ synchronisation with SDR, explained simply

## The 30-second version

A transmitter and your SDR never agree on three things: **when** things start, **what frequency** they are on, and **how fast** their clocks tick. Synchronisation means **measure the difference, then undo it**. Only then can you decode anything.

Think of a musician joining a band in the middle of a song:

| The musician must find... | In DAB+ this is called |
|---|---|
| where a new bar begins | frame sync |
| the exact beat | symbol timing |
| the same pitch | frequency offset |
| the same tempo | sampling clock offset |

(Phase, the fourth classic offset, turns out to be almost free in DAB. See step 5.)

DAB+ uses the same radio signal as classic DAB. The difference is in the audio coding and its error protection. So **radio sync is identical**, and only the last step (step 8) is special to DAB+.

Read the text first and skip the code on the first pass. It still makes sense.

### Words used here

| Word | Plain meaning |
|---|---|
| IQ sample | one measurement from the SDR: a pair of numbers. Picture an arrow with a length and an angle |
| Phase | the angle of that arrow |
| FFT | splits a slice of signal into its separate carriers |
| Correlate | slide one signal over another and find where they match best |
| `conj` (conjugate) | flips the sign of an angle; `a * conj(b)` gives "angle of a minus angle of b" |
| FIC / MSC | the parts of a frame carrying the service list / the audio |

---

## 1. What the signal looks like

DAB is **OFDM**: 1536 narrow carriers sent side by side, 1 kHz apart. Each short time slice is one **symbol**. Symbols are grouped into **frames** of 96 ms:

```text
|<------------------------- one frame, 96 ms ------------------------->|
| NULL    | PRS  | FIC  FIC  FIC | MSC  MSC  MSC  ...  MSC | NULL ...
| silence | known| service info   | audio (72 symbols)      |
```

Each symbol (except NULL) has a **guard interval**, also called the cyclic prefix: a copy of its own tail, glued on the front.

```text
| guard (copy of tail) |         useful part          |
|    504 samples       |        2048 samples          |
          ^                                  |
          +------------- copied from --------+ (the last 504)
```

Numbers for DAB Mode I (the mode used on VHF Band III), at 2.048 million samples per second:

| Item | Samples | Time |
|---|---|---|
| NULL symbol | 2656 | 1.297 ms |
| Useful part (= FFT size) | 2048 | 1 ms |
| Guard interval | 504 | 246 µs |
| Full symbol | 2552 | 1.246 ms |
| Symbols after NULL | 76 | |
| Whole frame | 196608 | 96 ms |

Two words you need:

- **PRS** (phase reference symbol): the first symbol after the silence. Its content is fixed and published, so the receiver knows exactly what *should* have arrived. It is your ruler.
- **DQPSK**: the data is not in a carrier's phase itself, but in **how much the phase changes** from one symbol to the next.

---

## 2. What can be wrong

| Offset | Why it happens | If you ignore it | How you measure it |
|---|---|---|---|
| Frame start | you start recording at a random moment | you don't know what is what | the silent NULL symbol |
| Symbol timing | same, on a finer scale | symbols leak into each other | correlate with the PRS |
| Frequency (CFO) | your SDR crystal is slightly wrong | carriers leak into each other or land in the wrong place | guard interval + PRS |
| Phase | unknown path and tuner phase | nothing, thanks to DQPSK | not needed |
| Sampling clock (SFO) | same crystal drives the sampler | timing slowly slides | phase tilt across carriers |

How big is it in practice? At 200 MHz, **1 ppm** (one part per million) of crystal error is **200 Hz**. A cheap dongle that is 36 ppm off is wrong by 7.3 kHz, which is more than **7 whole carriers**.

---

## 3. The order of work

The order matters: each step needs the previous one to be roughly right.

```text
 IQ samples
   |
 [1] find the silent gap          -> rough frame start
 [2] compare guard with tail      -> frequency error, the part within +-500 Hz
 [3] slide the PRS over carriers  -> frequency error, whole kilohertz steps
 [4] correlate with the PRS       -> exact start sample
 [5] compare neighbour symbols    -> unknown phase cancels out
 [6] watch the leftover rotation  -> tiny frequency error + clock error
   |
 bits -> deinterleave, Viterbi -> [8] DAB+ superframe -> Reed-Solomon -> AAC audio
```

(Step 7 is how to stay locked afterwards.)

---

## Shared code (skim this)

All C++ blocks in this file, joined in order, form one complete program with no external libraries. See "Run it" at the end.

```cpp
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <random>
#include <stdexcept>
#include <vector>

using cf     = std::complex<float>;          // one IQ sample
using Signal = std::vector<cf>;

constexpr double PI_D    = 3.14159265358979323846;
constexpr float  PI      = static_cast<float>(PI_D);
constexpr int    FS      = 2048000;          // samples per second
constexpr int    TU      = 2048;             // useful symbol = FFT size
constexpr int    TG      = 504;              // guard interval
constexpr int    TS      = TU + TG;          // full symbol
constexpr int    TNULL   = 2656;             // null symbol
constexpr int    SYMBOLS = 76;               // PRS + 75 others
constexpr int    TF      = TNULL + SYMBOLS * TS;   // 196608
constexpr int    K       = 1536;             // used carriers: -768..768, not 0
constexpr float  SPACING = 1000.0f;          // Hz between carriers

// carrier number (-768..768) -> FFT output index
inline int bin(int k) { return (k + TU) % TU; }

// plain radix-2 FFT (size must be a power of two, inverse is not scaled)
void fft(Signal& x, bool inverse = false) {
    const size_t n = x.size();
    for (size_t i = 1, j = 0; i < n; ++i) {
        size_t bit = n >> 1;
        for (; j & bit; bit >>= 1) j ^= bit;
        j |= bit;
        if (i < j) std::swap(x[i], x[j]);
    }
    for (size_t len = 2; len <= n; len <<= 1) {
        const double ang = (inverse ? 2.0 : -2.0) * PI_D / len;
        for (size_t k = 0; k < len / 2; ++k) {
            const cf w(std::polar(1.0, ang * k));
            for (size_t i = k; i < n; i += len) {
                const cf u = x[i], v = x[i + len / 2] * w;
                x[i] = u + v;
                x[i + len / 2] = u - v;
            }
        }
    }
}

// FFT of the TU samples that begin at 'start'
Signal fft_at(const Signal& x, long start) {
    if (start < 0 || start + TU > static_cast<long>(x.size()))
        throw std::out_of_range("not enough samples");
    Signal s(x.begin() + start, x.begin() + start + TU);
    fft(s);
    return s;
}
```

### The ruler: the phase reference symbol

This builds the PRS of Mode I from the tables in the DAB standard, ETSI EN 300 401. Every carrier has a fixed phase that is a multiple of 90°. You don't need to understand the tables.

```cpp
// The known PRS, as 2048 FFT bins (unused bins stay zero)
Signal make_prs() {
    static const int h[4][16] = {
        {0,2,0,0,0,0,1,1,2,0,0,0,2,2,1,1}, {0,3,2,3,0,1,3,0,2,1,2,3,2,3,3,0},
        {0,0,0,2,0,2,1,3,2,2,0,2,2,0,1,3}, {0,1,2,1,0,3,3,2,2,3,2,1,2,1,3,2}};
    static const int n_neg[24] = {1,2,0,1,3,2,2,3,2,1,2,3,1,2,3,3,2,2,2,1,1,3,1,2};
    static const int n_pos[24] = {3,1,1,1,2,2,1,0,2,2,3,3,0,2,1,3,3,3,3,0,3,0,1,1};

    Signal ref(TU, cf(0, 0));
    for (int block = 0; block < 48; ++block) {      // 48 blocks of 32 carriers
        const bool neg   = block < 24;
        const int  b     = neg ? block : block - 24;
        const int  first = neg ? -768 + 32 * b : 1 + 32 * b;
        const int  i     = neg ? b % 4 : (4 - b % 4) % 4;
        const int  n     = neg ? n_neg[b] : n_pos[b];
        for (int j = 0; j < 32; ++j)
            ref[bin(first + j)] = std::polar(1.0f, PI / 2 * (h[i][j % 16] + n));
    }
    return ref;
}
```

---

## Step 1: Frame sync, "find the silence"

**Idea.** Once per frame the transmitter goes (nearly) quiet for 1.3 ms. Slide a window of that length over the samples and look for the lowest energy.

```cpp
// Returns where the NULL symbol starts (roughly), or -1 if there is no clear gap.
// Needs at least TF + TNULL samples.
long find_null(const Signal& x) {
    double window = 0;
    for (int n = 0; n < TNULL; ++n) window += std::norm(x[n]);   // norm = power
    double best = window, total = window;
    long best_pos = 0;
    for (long pos = 1; pos < TF; ++pos) {                        // one frame is enough
        window += std::norm(x[pos + TNULL - 1]) - std::norm(x[pos - 1]);
        total  += window;
        if (window < best) { best = window; best_pos = pos; }
    }
    return best < 0.5 * (total / TF) ? best_pos : -1;            // at least 3 dB dip
}
```

**Watch out.**

- Turn the SDR's automatic gain (AGC) **off**. It may turn the volume up during the silence and hide the gap.
- The NULL symbol is not always empty. It can carry a weak transmitter ID signal (TII). That is why we look for a *dip*, not for zero.

---

## Step 2: Fine frequency, "compare the guard with the tail"

**Idea.** The guard is a copy of the tail, sent exactly 2048 samples (1 ms) earlier. Without a frequency error both copies are identical. With an error, the second copy is rotated, and **the rotation angle tells you the error**:

```text
error in Hz = angle / 360° x 1000 Hz
```

So 36° of rotation means 100 Hz. An angle can only be read between -180° and +180°, so this method sees **only ±500 Hz**. Step 3 finds the rest.

```cpp
// prs = rough start of the PRS symbol (its guard), from step 1
float estimate_fine_cfo(const Signal& x, long prs) {
    constexpr int SKIP = 50;                  // timing is rough: stay off the edges
    cf acc(0, 0);
    for (int l = 0; l < SYMBOLS; ++l)         // average over the whole frame
        for (int n = SKIP; n < TG - SKIP; ++n) {
            const long i = prs + static_cast<long>(l) * TS + n;
            acc += x[i + TU] * std::conj(x[i]);
        }
    return std::arg(acc) / (2 * PI) * SPACING;
}

// Remove a frequency offset of 'hz' from the whole signal
void remove_cfo(Signal& x, double hz) {
    const double step = -2.0 * PI_D * hz / FS;
    for (size_t n = 0; n < x.size(); ++n)
        x[n] *= cf(std::polar(1.0, step * static_cast<double>(n)));
}
```

---

## Step 3: Coarse frequency, "slide the ruler"

**Idea.** After step 2, what is left is a whole number of kilohertz: the spectrum is shifted by `m` carriers. Take the FFT of the received PRS and try every `m`. The right one matches the known PRS.

We compare **neighbouring carriers** instead of single carriers. A timing error rotates every neighbour pair by the same angle, so it does not spoil the match, and we don't need exact timing yet.

```cpp
// Returns the shift in whole carriers
int estimate_integer_cfo(const Signal& rx, const Signal& ref, int max_shift = 40) {
    int best = 0;
    float best_value = -1;
    for (int m = -max_shift; m <= max_shift; ++m) {
        cf acc(0, 0);
        for (int k = -K / 2; k < K / 2; ++k) {
            if (k == 0 || k == -1) continue;          // carrier 0 is not used
            const cf got  = rx[bin(k + m)] * std::conj(rx[bin(k + m + 1)]);
            const cf want = ref[bin(k)]    * std::conj(ref[bin(k + 1)]);
            acc += got * std::conj(want);
        }
        if (std::abs(acc) > best_value) { best_value = std::abs(acc); best = m; }
    }
    return best;
}
```

**Watch out.** Correct this shift on the **time samples** (with `remove_cfo`). If you only move the FFT bins, every symbol keeps an extra rotation and DQPSK decoding breaks.

---

## Step 4: Fine timing, "where exactly does it start?"

**Idea.** Correlate the received PRS with the known PRS. The result has a sharp spike at the true start. The FFT makes this cheap: multiply in the frequency domain, then transform back.

The result shows **every path** the signal took. You see echoes, and often several transmitters, because DAB networks use one frequency for many sites. Lock onto the **first strong spike, not the biggest**. Later arrivals then fall inside the guard interval, where they do no harm. The guard covers about 74 km of extra path.

```cpp
// Returns the first useful sample of the PRS (first arriving path)
long find_prs_start(const Signal& x, long prs, const Signal& ref) {
    const long window = prs + TG / 2;          // safely inside guard + symbol
    Signal h = fft_at(x, window);
    for (int i = 0; i < TU; ++i) h[i] *= std::conj(ref[i]);
    fft(h, true);                              // h = echo picture of the channel

    int peak = 0;
    for (int i = 1; i < TU; ++i)
        if (std::abs(h[i]) > std::abs(h[peak])) peak = i;

    // look up to one guard length BEFORE the biggest spike for an earlier one
    const float threshold = 0.4f * std::abs(h[peak]);      // tuning knob, see below
    int first = peak;
    for (int back = TG; back > 0; --back) {
        const int i = (peak - back + TU) % TU;
        if (std::abs(h[i]) > threshold) { first = i; break; }
    }
    while (std::abs(h[(first + 1) % TU]) > std::abs(h[first]))   // climb to its top
        first = (first + 1) % TU;

    const int delay = first < TU / 2 ? first : first - TU;       // wrap to +/-
    return window + delay;
}
```

**The threshold.** An earlier path counts only if it is at least 0.4 times as strong as the biggest one. Lower it to catch weaker early paths; raise it if noise causes false early hits.

---

## Step 5: Phase, "only the change matters"

**Idea.** Multiply each carrier by the conjugate of the same carrier one symbol earlier. The unknown phase of the path and tuner is in both, so **it cancels**. What remains should be one of four points: ±45° or ±135°.

We also start each FFT a few samples early (`backoff`). That keeps us inside the guard if timing moves a little, and the effect cancels the same way.

```cpp
// z[l][i] = change of carrier i between symbol l and symbol l+1
std::vector<Signal> demodulate(const Signal& x, long start, int backoff = 16) {
    std::vector<Signal> z;
    Signal previous = fft_at(x, start - backoff);
    for (int l = 1; l < SYMBOLS; ++l) {
        Signal current = fft_at(x, start - backoff + static_cast<long>(l) * TS);
        Signal d(TU);
        for (int i = 0; i < TU; ++i) d[i] = current[i] * std::conj(previous[i]);
        z.push_back(std::move(d));
        previous = std::move(current);
    }
    return z;
}
```

---

## Step 6: Leftovers, "tiny frequency error and clock error"

**Idea.** Look at how far the received points sit from the ideal ones, carrier by carrier.

```text
rotation
   ^                      .  '          average height = leftover frequency error
   |              .  '                  tilt           = sampling clock error
   |      .  '
   +------------------------------> carrier number (-768 ... +768)
```

- A leftover **frequency** error rotates **all carriers equally**.
- A **clock** error rotates carriers **in proportion to their number**: the lower and upper halves of the spectrum turn differently.

To see the error we must first remove the data. The trick: **quadruple every angle** (raise to the 4th power). All four ideal points (±45°, ±135°) land on 180°, so whatever differs from 180° is four times the error. Unlike guessing each point first, this is not pulled toward zero when the signal is noisy.

```cpp
struct Residual {
    float common;   // rotation per symbol (radians), same for all carriers
    float slope;    // extra rotation per symbol, per carrier number
};

// same length, four times the angle
cf times_four_angle(cf v) {
    const float a = std::abs(v);
    if (a == 0) return cf(0, 0);
    const cf u = v / a, u2 = u * u;
    return u2 * u2 * a;
}

Residual estimate_residual(const std::vector<Signal>& z) {
    cf low(0, 0), high(0, 0);
    double low_k = 0, high_k = 0, low_w = 0, high_w = 0;  // where each half is centred
    for (const Signal& d : z)
        for (int k = 1; k <= K / 2; ++k) {
            const cf p = d[bin(k)], n = d[bin(-k)];
            high -= times_four_angle(p);                  // minus: 180 deg -> 0 deg
            low  -= times_four_angle(n);
            high_k += std::abs(p) * k;  high_w += std::abs(p);
            low_k  -= std::abs(n) * k;  low_w  += std::abs(n);
        }
    const double distance = high_k / high_w - low_k / low_w;  // about 769 carriers
    Residual r;
    r.common = std::arg(low + high) / 4;
    r.slope  = static_cast<float>(std::arg(high * std::conj(low)) / 4 / distance);
    return r;
}

// the nearest of the four ideal points
cf nearest_point(cf v) {
    return cf(v.real() >= 0 ? 1.f : -1.f, v.imag() >= 0 ? 1.f : -1.f) * 0.70710678f;
}

void correct_residual(std::vector<Signal>& z, Residual r) {
    for (Signal& d : z)
        for (int k = -K / 2; k <= K / 2; ++k)
            d[bin(k)] *= std::polar(1.0f, -(r.common + r.slope * k));
}

// Quality meter that works on real signals: typical angle away from the ideal points.
// Below 15 degrees = good. 15-22 = weak. Near 26 = pure noise or not synchronised.
float phase_error_deg(const std::vector<Signal>& z) {
    double sum = 0;
    long count = 0;
    for (const Signal& d : z)
        for (int k = -K / 2; k <= K / 2; ++k) {
            if (k == 0) continue;
            const float e = std::arg(d[bin(k)] * std::conj(nearest_point(d[bin(k)])));
            sum += e * e;
            ++count;
        }
    return static_cast<float>(std::sqrt(sum / count) * 180.0 / PI_D);
}
```

**Quality meter.** `phase_error_deg` below tells you how tidy the result is, even for real signals where you don't know the sent data. A very weak signal reads near 26° even when timing and frequency are right.

**Limit.** This only works if the leftover rotation is well under 45°. That is why steps 2 and 3 come first.

**Handy check.** In most SDRs one crystal drives both the tuner and the sampler. So the clock error in ppm should be about the same size as `frequency error / carrier frequency`. Here: 7300 Hz / 200 MHz = 36.5 ppm. (The sign depends on your convention.)

---

## Putting steps 1 to 6 together

```cpp
struct SyncResult {
    long   start;                 // first useful sample of the PRS
    double cfo_hz;                // total frequency error
    double sfo_ppm;               // sampling clock error
    float  error_before_deg, error_after_deg;
    std::vector<Signal> symbols;  // synchronised symbols, ready for bit decisions
};

// x is copied on purpose: we modify it
bool synchronise(Signal x, const Signal& prs_ref, SyncResult& out) {
    if (x.size() < 2u * TF + 2u * TNULL) return false;

    const long null_pos = find_null(x);                        // step 1
    if (null_pos < 0) return false;
    const long rough = null_pos + TNULL;

    const float fine = estimate_fine_cfo(x, rough);            // step 2
    remove_cfo(x, fine);
    const int m = estimate_integer_cfo(fft_at(x, rough + TG / 2), prs_ref);  // step 3
    remove_cfo(x, m * SPACING);

    out.start   = find_prs_start(x, rough, prs_ref);           // step 4
    out.symbols = demodulate(x, out.start);                    // step 5

    const Residual r = estimate_residual(out.symbols);         // step 6
    out.error_before_deg = phase_error_deg(out.symbols);
    correct_residual(out.symbols, r);
    out.error_after_deg = phase_error_deg(out.symbols);

    out.cfo_hz  = fine + m * SPACING + r.common / (2 * PI_D) * FS / TS;
    out.sfo_ppm = -r.slope * TU / (2 * PI_D * TS) * 1e6;
    return true;
}
```

---

## Step 7: Stay locked

Do the big search once, then only make small corrections:

```text
SEARCH : steps 1-4. Success -> TRACK
TRACK  : for every new frame
           expect the PRS 196608 samples after the last one
           nudge timing to where the PRS spike really is
           frequency += 0.1 x (leftover error just measured)
           several bad frames in a row -> SEARCH
```

The small factor (0.1) stops one noisy frame from throwing you off. In a full receiver the best "am I locked?" test is whether the FIC data passes its checksum (CRC).

---

## Step 8: DAB+ only, the superframe

DAB+ audio comes in **superframes** of 5 logical frames (5 x 24 ms = 120 ms). After decoding bytes you don't yet know which of the 5 comes first. The first frame of a superframe starts with a 16-bit check value called the **Fire code**, computed over the next 9 bytes.

```cpp
uint16_t fire_code(const uint8_t* data, int length) {
    uint16_t crc = 0;
    for (int i = 0; i < length; ++i) {
        crc ^= static_cast<uint16_t>(data[i] << 8);
        for (int b = 0; b < 8; ++b)
            crc = static_cast<uint16_t>((crc & 0x8000) ? (crc << 1) ^ 0x782F : crc << 1);
    }
    return crc;
}

// f points to the first 11 bytes of a candidate superframe
bool is_superframe_start(const uint8_t* f) {
    if (f[3] == 0 && f[4] == 0) return false;          // all-zero junk would "pass"
    const uint16_t stored = static_cast<uint16_t>((f[0] << 8) | f[1]);
    return stored == fire_code(f + 2, 9);
}
```

How to use it: collect 5 logical frames, run Reed-Solomon error correction over them, then call `is_superframe_start`. If it fails, drop the oldest frame, add the next one, and try again.

---

# Part 2: Several SDR channels (direction finding, passive radar)

Now the question is different: not "where is the transmitter's frame?" but **"how do my receive channels differ from each other?"**

| Difference between channels | Typical cause |
|---|---|
| whole-sample delay | the streams started at different moments (can be thousands of samples) |
| fraction of a sample | sampler and cable differences |
| phase | every tuner locks at a random phase |
| gain | tuner tolerances |
| continuous drift | channels do **not** share a clock |

| Your hardware | Good enough for direction finding / radar? |
|---|---|
| separate dongles, each with its own crystal | practically no: phase drifts all the time |
| tuners sharing one clock | yes, after calibration at every start or retune |
| coherent units such as KrakenSDR | yes, a built-in noise source does the calibration |

### Four golden rules

1. **Calibrate with one common signal fed into all inputs** (noise source + splitter + equal cables). Do not use the antenna signals: the phase differences between antennas are exactly what you want to measure.
2. **Run DAB sync on one channel only, and apply the identical corrections to all.** Correcting each channel on its own destroys the phase differences.
3. **Calibrate again** after a restart, retune, sample rate change or gain change.
4. **Fixed gain, no AGC.**

### Measuring the difference

Cross-correlation gives the whole-sample delay. The tilt of the remaining phase across frequency gives the fraction. What is left is the phase and gain.

```cpp
struct ChannelOffset {      // ch(t) = gain * e^(j*phase) * ref(t - delay)
    double delay;           // samples
    float  gain, phase;     // phase in radians
};

inline int signed_index(int i, int n) { return i < n / 2 ? i : i - n; }

// ref and ch: recorded at the same time from the common source.
// Same power-of-two length, several times longer than the expected delay.
ChannelOffset measure_offset(const Signal& ref, const Signal& ch) {
    const int n = static_cast<int>(ref.size());
    Signal R = ref, C = ch;
    fft(R);
    fft(C);
    double ref_power = 0;
    for (int i = 0; i < n; ++i) {
        C[i] *= std::conj(R[i]);                    // cross spectrum
        ref_power += std::norm(R[i]);
    }
    Signal corr = C;
    fft(corr, true);
    int lag = 0;
    for (int i = 1; i < n; ++i)
        if (std::abs(corr[i]) > std::abs(corr[lag])) lag = i;
    lag = signed_index(lag, n);

    auto shift = [&](double d) {                    // take a delay of d out of C
        for (int i = 0; i < n; ++i)
            C[i] *= cf(std::polar(1.0, 2 * PI_D * signed_index(i, n) * d / n));
    };
    auto total = [&] {
        std::complex<double> s(0, 0);
        for (cf c : C) s += std::complex<double>(c);
        return s;
    };

    shift(lag);
    const cf unrotate = std::polar(1.0f, static_cast<float>(-std::arg(total())));
    double num = 0, den = 0;                        // weighted straight-line fit
    for (int i = 0; i < n; ++i) {
        const double f = signed_index(i, n), w = std::abs(C[i]);
        num += w * f * std::arg(C[i] * unrotate);
        den += w * f * f;
    }
    const double frac = -num / den * n / (2 * PI_D);
    shift(frac);

    const std::complex<double> s = total();
    return {lag + frac, static_cast<float>(std::abs(s) / ref_power),
            static_cast<float>(std::arg(s))};
}

// Undo delay, gain and phase so the channel lines up with the reference.
// Works on one block; for a continuous stream use overlap-save.
Signal align_channel(Signal ch, ChannelOffset c) {
    const int n = static_cast<int>(ch.size());
    fft(ch);
    const cf g = std::polar(1.0f / (c.gain * n), -c.phase);   // 1/n scales the IFFT
    for (int i = 0; i < n; ++i)
        ch[i] *= g * cf(std::polar(1.0, 2 * PI_D * signed_index(i, n) * c.delay / n));
    fft(ch, true);
    return ch;
}
```

**Check for drift.** Run `measure_offset` on several blocks in a row. Delay, gain and phase should stay put. A phase that keeps creeping means your channels are not coherent.

### After calibration

**Direction finding.** With two antennas a distance `d` apart, the phase difference is `360° x d x sin(angle) / wavelength`, where the angle is measured from straight ahead (at right angles to the line joining the antennas). At 200 MHz the wavelength is 1.5 m. Keep `d` at half a wavelength or less (0.75 m), or two directions can give the same reading. Two antennas also cannot tell front from back. Antenna cables must be equally long, or measured, because calibration does not see them. Remember that several transmitters share the DAB frequency, so you may be seeing several directions mixed. Separating them needs more antennas and methods such as MUSIC.

**Passive radar.** DAB+ makes a good "free transmitter":

1. Align the channels (above).
2. Sync on the reference antenna (the one pointed at the transmitter).
3. Rebuild a clean reference: decide the bits, then modulate them again. Digital signals allow this.
4. Remove the strong direct signal from the surveillance antenna.
5. Correlate over delay and Doppler to find echoes.

One sample equals about 146 m of extra path. With 1.536 MHz of bandwidth, two echoes must differ by about 195 m of path to be told apart.

---

## When it does not work

| What you see | Likely reason | What to try |
|---|---|---|
| no NULL dip found | wrong frequency, weak signal, AGC on | check the channel, fix the gain, move the antenna |
| dip found, phase error near 26° | I and Q swapped, wrong sample rate, frequency error beyond the search range, very weak signal | check the file format, raise `max_shift`, improve the antenna |
| frequency estimate jumps by 1000 Hz | error is close to halfway between carriers | always run step 3 **after** step 2; use only the sum |
| timing jumps between places | echoes, or the TII signal in NULL fooling the correlation | prefer the earliest peak, only search near the last position |
| fine at first, then fails | no tracking | step 7 |
| direction jumps after restart | old calibration | calibrate again |

---

## Run it

This test bench creates a fake DAB signal, damages it (echo, frequency error, clock error, noise, random start), then lets the code above repair it. It can also read your own RTL-SDR recording.

```cpp
// ---------------- test bench: fake transmitter and damaged channel ----------------
struct FakeTx {
    Signal samples;              // 3 identical frames
    std::vector<Signal> sent;    // the data points that were transmitted
};

void add_symbol(Signal& out, const Signal& carriers) {
    Signal t = carriers;
    fft(t, true);
    for (cf& v : t) v /= std::sqrt(static_cast<float>(K));
    out.insert(out.end(), t.end() - TG, t.end());       // guard = copy of the tail
    out.insert(out.end(), t.begin(), t.end());
}

FakeTx make_transmission(const Signal& prs, std::mt19937& rng) {
    FakeTx tx;
    Signal frame(TNULL, cf(0, 0)), carriers = prs;
    add_symbol(frame, carriers);
    for (int l = 1; l < SYMBOLS; ++l) {
        Signal q(TU, cf(0, 0));
        for (int k = -K / 2; k <= K / 2; ++k) {
            if (k == 0) continue;
            q[bin(k)] = std::polar(1.0f, PI / 4 + PI / 2 * static_cast<float>(rng() % 4));
            carriers[bin(k)] *= q[bin(k)];              // DQPSK: add a phase step
        }
        tx.sent.push_back(q);
        add_symbol(frame, carriers);
    }
    for (int f = 0; f < 3; ++f)
        tx.samples.insert(tx.samples.end(), frame.begin(), frame.end());
    return tx;
}

// Receiver sampler with a clock error (windowed-sinc interpolation)
Signal resample(const Signal& x, double ppm) {
    const double step = 1.0 / (1.0 + ppm * 1e-6);
    Signal y;
    for (size_t n = 0;; ++n) {
        const double t = n * step;
        const long i = static_cast<long>(t);
        if (i + 8 >= static_cast<long>(x.size())) break;
        cf acc(0, 0);
        for (long j = std::max(0L, i - 7); j <= i + 8; ++j) {
            const double d = t - j;
            const double sinc = d == 0 ? 1.0 : std::sin(PI_D * d) / (PI_D * d);
            acc += x[j] * static_cast<float>(sinc * (0.5 + 0.5 * std::cos(PI_D * d / 8)));
        }
        y.push_back(acc);
    }
    return y;
}

void add_noise(Signal& x, float snr_db, std::mt19937& rng) {
    double power = 0;
    for (cf v : x) power += std::norm(v);
    power /= x.size();
    std::normal_distribution<float> noise(
        0.f, static_cast<float>(std::sqrt(power / std::pow(10.0, snr_db / 10.0) / 2)));
    for (cf& v : x) {
        const float i = noise(rng), q = noise(rng);
        v += cf(i, q);
    }
}

long bit_errors(const std::vector<Signal>& z, const std::vector<Signal>& sent) {
    long errors = 0;
    for (size_t l = 0; l < z.size(); ++l)
        for (int k = -K / 2; k <= K / 2; ++k) {
            if (k == 0) continue;
            errors += (z[l][bin(k)].real() >= 0) != (sent[l][bin(k)].real() >= 0);
            errors += (z[l][bin(k)].imag() >= 0) != (sent[l][bin(k)].imag() >= 0);
        }
    return errors;
}

void demo_receiver() {
    std::mt19937 rng(1);
    const Signal prs = make_prs();
    const FakeTx tx = make_transmission(prs, rng);

    const double ppm = -36.5, carrier_hz = 200e6;
    const double cfo = -ppm * 1e-6 * carrier_hz;            // +7300 Hz
    const long cut = 50000;                                 // random start of recording

    // weak direct path plus a STRONGER echo, 150 samples later
    Signal air(tx.samples.size());
    const cf echo = std::polar(1.0f, 2.0f);
    for (size_t n = 0; n < air.size(); ++n)
        air[n] = 0.7f * tx.samples[n] + (n >= 150 ? echo * tx.samples[n - 150] : cf(0, 0));
    remove_cfo(air, -cfo);                                  // negative remove = add
    Signal rx = resample(air, ppm);
    rx.erase(rx.begin(), rx.begin() + cut);
    add_noise(rx, 20.0f, rng);

    SyncResult s;
    if (!synchronise(rx, prs, s)) { std::puts("no DAB signal found"); return; }

    const double true_start = (TF + TNULL + TG) * (1 + ppm * 1e-6) - cut;
    std::printf("                     true      estimated\n");
    std::printf("frame start     %9.0f %12ld\n", true_start, s.start);
    std::printf("frequency (Hz)  %9.1f %12.1f\n", cfo, s.cfo_hz);
    std::printf("clock (ppm)     %9.1f %12.1f\n", ppm, s.sfo_ppm);
    std::printf("phase error     %.1f deg before step 6, %.1f deg after\n",
                s.error_before_deg, s.error_after_deg);
    std::printf("bit errors      %ld of %d (before error correction)\n",
                bit_errors(s.symbols, tx.sent), 2 * K * (SYMBOLS - 1));
}

void demo_channels() {
    std::mt19937 rng(2);
    const int n = 1 << 16;
    std::normal_distribution<float> gauss(0.f, 1.f);
    Signal source(n);
    for (cf& v : source) {
        const float i = gauss(rng), q = gauss(rng);
        v = cf(i, q);
    }
    const ChannelOffset truth{1234.3, 0.8f, 2.1f};
    // make channel 1 by applying the offset to the source
    Signal ch = source;
    fft(ch);
    for (int i = 0; i < n; ++i)
        ch[i] *= std::polar(truth.gain / n, truth.phase) *
                 cf(std::polar(1.0, -2 * PI_D * signed_index(i, n) * truth.delay / n));
    fft(ch, true);
    Signal ref = source;
    add_noise(ref, 30.0f, rng);
    add_noise(ch, 30.0f, rng);

    const ChannelOffset got = measure_offset(ref, ch);
    auto mismatch_db = [&](const Signal& a) {
        double diff = 0, power = 0;
        for (int i = 0; i < n; ++i) {
            diff  += std::norm(a[i] - ref[i]);
            power += std::norm(ref[i]);
        }
        return 10 * std::log10(diff / power);
    };
    std::printf("\nchannel delay   %9.2f %12.2f\n", truth.delay, got.delay);
    std::printf("channel gain    %9.3f %12.3f\n", truth.gain, got.gain);
    std::printf("channel phase   %9.3f %12.3f\n", truth.phase, got.phase);
    std::printf("mismatch        %.1f dB before, %.1f dB after alignment\n",
                mismatch_db(ch), mismatch_db(align_channel(ch, got)));
}

// Read a raw rtl_sdr file (unsigned 8-bit I,Q,I,Q... at 2.048 MS/s)
int process_file(const char* path) {
    std::FILE* f = std::fopen(path, "rb");
    if (!f) { std::perror(path); return 1; }
    std::fseek(f, 2L * TF, SEEK_SET);          // skip the first frame (tuner settling)
    Signal x;
    uint8_t iq[2];
    while (x.size() < 3u * TF && std::fread(iq, 1, 2, f) == 2)
        x.emplace_back((iq[0] - 127.5f) / 127.5f, (iq[1] - 127.5f) / 127.5f);
    std::fclose(f);

    cf mean(0, 0);                             // remove the DC spike
    for (cf v : x) mean += v;
    if (!x.empty()) mean /= static_cast<float>(x.size());
    for (cf& v : x) v -= mean;

    SyncResult s;
    if (!synchronise(x, make_prs(), s)) {
        std::puts("no DAB signal found (or file too short: record at least 1 second)");
        return 1;
    }
    std::printf("PRS starts at sample %ld of the file\n", s.start + TF);
    std::printf("frequency error      %.1f Hz\n", s.cfo_hz);
    std::printf("clock error          %.1f ppm (rough, from one frame)\n", s.sfo_ppm);
    const float e = s.error_after_deg;
    std::printf("phase error          %.1f deg: %s\n", e,
                e < 15 ? "good" : e < 22 ? "weak signal" : "NOT usable (not locked, or too weak)");
    return 0;
}

int main(int argc, char** argv) {
    if (argc > 1) return process_file(argv[1]);

    demo_receiver();
    demo_channels();

    uint8_t header[11] = {0, 0, 0x60, 0x12, 0x34, 5, 6, 7, 8, 9, 10};
    const uint16_t code = fire_code(header + 2, 9);
    header[0] = static_cast<uint8_t>(code >> 8);
    header[1] = static_cast<uint8_t>(code & 0xFF);
    const bool good = is_superframe_start(header);
    header[5] ^= 0x01;                          // damage one bit
    std::printf("\nfire code       intact: %s, damaged: %s\n",
                good ? "accepted" : "rejected",
                is_superframe_start(header) ? "accepted" : "rejected");
}
```

### Build and run

Use the `dab_sync.cpp` file that comes with this guide, or create it from the guide yourself (Linux, macOS):

```bash
awk '/^```cpp/{f=1;next} /^```/{f=0} f' dab_sync_explained.md > dab_sync.cpp
g++ -O2 -std=c++17 dab_sync.cpp -o dab_sync
./dab_sync
```

Expected output:

```text
                     true      estimated
frame start        149761       149761
frequency (Hz)     7300.0       7300.3
clock (ppm)         -36.5        -36.4
phase error     11.2 deg before step 6, 8.7 deg after
bit errors      266 of 230400 (before error correction)

channel delay     1234.30      1234.30
channel gain        0.800        0.799
channel phase       2.100        2.100
mismatch        2.1 dB before, -27.0 dB after alignment

fire code       intact: accepted, damaged: rejected
```

Notice three things. The receiver chose the **weaker first path**, not the stronger echo. And the few remaining bit errors are normal: the echo makes some carriers very weak, and the error correction (Viterbi) is there to fix them. And in the channel test, -27 dB of leftover mismatch is just the noise that was added, so the alignment itself is as good as it can get.

With your own recording (replace the frequency with the DAB+ block you receive, in Hz):

```bash
rtl_sdr -f 227360000 -s 2048000 -g 30 -n 4096000 rec.iq
./dab_sync rec.iq
```

---

## How far this was tested

The code was compiled with g++ 13 and run against **simulated** signals:

- 120 random cases: frequency error up to ±35 kHz, clock error up to ±60 ppm, signal-to-noise ratio 8 to 30 dB, one echo, random start. Timing was within 0.5 samples, frequency within about 2 Hz, clock within 1 ppm.
- 100 random channel calibration cases at 25 dB signal-to-noise: delays up to ±5000 samples, any phase. All passed.
- An 8-bit recording file written by the simulator, plus broken inputs (I/Q swapped, pure noise, too short).

It has **not** been run on an off-air recording. Real signals have several echoes, interference and overload, so treat your first recording as the next test.

---

## What is deliberately left out

- The code is written to be read, not to be fast. For live reception, use an optimised FFT library such as FFTW and process the stream continuously.
- Only Mode I is covered.
- It stops after synchronisation. Turning symbols into audio still needs deinterleaving, Viterbi decoding, energy dispersal removal, Reed-Solomon and an HE-AAC decoder.
- The clock error is measured but the signal is not resampled. Over one frame that is fine; a continuous receiver keeps adjusting its timing (step 7) or resamples.

## Where to read more

- **ETSI EN 300 401**: the DAB signal, including the PRS tables.
- **ETSI TS 102 563**: DAB+ audio and the superframe.
- **welle.io** and **DABlin** (open source): complete working receivers. In welle.io start with `ofdm-processor.cpp`; in DABlin with `dabplus_decoder.cpp`.
