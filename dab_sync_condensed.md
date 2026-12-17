# DAB+ synchronisation with SDR: the essentials

Condensed from [dab_sync_explained.md](./dab_sync_explained.md), which has the full explanation and a complete, tested C++ program (about 500 lines, no libraries). This page keeps the ideas, the numbers and the traps.

## The idea in one sentence

A transmitter and your SDR never agree on **when** things start, **what frequency** they are on, and **how fast** their clocks tick. Synchronisation means **measure each difference, then undo it**.

| A musician joining a band must find... | In DAB+ this is called |
|---|---|
| where a new bar begins | frame sync |
| the exact beat | symbol timing |
| the same pitch | frequency offset (CFO) |
| the same tempo | sampling clock offset (SFO) |

Phase, the fourth classic offset, is almost free: DAB carries data in phase *changes* (DQPSK), so an unknown constant phase cancels. DAB+ differs from classic DAB only in audio coding and its error protection; **radio sync is identical**.

## The signal (Mode I, VHF Band III, 2.048 million samples per second)

OFDM: 1536 carriers, 1 kHz apart. Symbols are grouped into frames of 96 ms:

```text
| NULL (silence) | PRS (known) | FIC x3 (service info) | MSC x72 (audio) |
```

Every symbol except NULL starts with a **guard interval**: a copy of its own last 504 samples.

| Item | Samples | Time |
|---|---|---|
| NULL symbol | 2656 | 1.297 ms |
| Useful part (= FFT size) | 2048 | 1 ms |
| Guard interval | 504 | 246 µs |
| Full symbol | 2552 | 1.246 ms |
| Whole frame (NULL + 76 symbols) | 196608 | 96 ms |

Two words to remember:

- **PRS** (phase reference symbol): the first symbol after the silence. Its content is fixed by the standard, so you know exactly what *should* have arrived. It is your ruler.
- **DQPSK**: the data is the phase *change* of a carrier from one symbol to the next, one of ±45° or ±135°.

## What can be wrong, and how big it is

| Offset | Why | If you ignore it | Measured with |
|---|---|---|---|
| Frame start | you start recording at a random moment | you don't know what is what | the silent NULL symbol |
| Symbol timing | same, on a finer scale | symbols leak into each other | correlation with the PRS |
| Frequency (CFO) | your SDR crystal is slightly wrong | carriers leak into each other or land in the wrong bins | guard interval + PRS |
| Phase | unknown path and tuner phase | nothing, thanks to DQPSK | not needed |
| Sampling clock (SFO) | same crystal drives the sampler | timing slowly slides | phase tilt across carriers |

At 200 MHz, **1 ppm of crystal error = 200 Hz**. A dongle that is 36.5 ppm off is 7.3 kHz away: more than **7 whole carriers**.

## Order of work

Each step needs the previous one to be roughly right.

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

## The six steps

### 1. Frame sync: find the silence

Slide a 2656-sample window over the signal and take the lowest energy: that is the NULL symbol. Accept it only if it is a clear dip (at least 3 dB below the average).

- Turn the SDR's **AGC off**. It turns the volume up during the silence and hides the gap.
- NULL is not always empty: it can carry a weak transmitter ID (TII). Look for a *dip*, not for zero.

### 2. Fine frequency: compare the guard with the tail

The guard is a copy of the tail sent exactly 2048 samples (1 ms) earlier. A frequency error rotates the second copy, and the angle tells you the error:

**error in Hz = angle / 360° x 1000 Hz** (36° means 100 Hz)

Average `x[n + 2048] * conj(x[n])` over the guards of a whole frame and read the angle. An angle can only be read between ±180°, so this sees **only ±500 Hz**. Step 3 finds the rest.

### 3. Coarse frequency: slide the ruler

What is left is a whole number of carriers, `m`. Take the FFT of the received PRS and compare it with the known PRS for every `m` in a range (±40 carriers covers any dongle). Compare products of **neighbouring carriers** instead of single carriers: a timing error rotates every neighbour pair by the same angle, so you don't need exact timing yet.

**Watch out.** Remove `m` kHz on the **time samples**. If you only move FFT bins, each symbol keeps a rotation of 2π x m x 504/2048 (about 260° for m = 7) and DQPSK decoding breaks.

### 4. Fine timing: where exactly does it start?

Correlate the received PRS with the known PRS (multiply the spectra, inverse FFT). The result is the **echo picture** of the channel: one spike per path, and often per transmitter, because DAB networks use one frequency for many sites. Lock onto the **first strong spike** (for example at least 0.4 times the biggest), not the biggest one: later arrivals then fall inside the guard interval, which covers about **74 km** of extra path and does no harm there.

### 5. Phase: only the change matters

For each carrier, multiply by the conjugate of the same carrier one symbol earlier: `d = current * conj(previous)`. The unknown phase of path and tuner is in both, so it cancels. What remains should be one of ±45° or ±135°. Start every FFT a few samples early, inside the guard: a small timing offset cancels the same way.

### 6. Leftovers: tiny frequency error and clock error

Plot how far the received points sit from the ideal ones, against carrier number:

```text
rotation
   ^                      .  '          average height = leftover frequency error
   |              .  '                  tilt           = sampling clock error
   |      .  '
   +------------------------------> carrier number (-768 ... +768)
```

- A leftover **frequency** error rotates **all carriers equally**.
- A **clock** error rotates carriers **in proportion to their number**.

To remove the data first, **raise every point to the 4th power**: all four ideal points land on 180°, so whatever differs from 180° is four times the error. Unlike deciding each point first, this is not pulled toward zero by noise.

Conversions: frequency error = common rotation per symbol / (2π) x 2048000 / 2552 Hz; clock error (as a ratio) = tilt per symbol per carrier x 2048 / (2π x 2552), sign by convention.

- **Limit.** The leftover rotation must be well under 45°. For the clock that means roughly ±130 ppm; every real SDR is far inside.
- **Quality meter** that works on real signals: the RMS angle from the nearest ideal point. **Below 15° good, 15-22° weak, near 26° pure noise or not locked** (26° is what a random phase gives).
- **Handy check.** One crystal drives tuner and sampler, so the clock error in ppm should be about CFO / carrier frequency: 7300 Hz / 200 MHz = 36.5 ppm.

## 7. Stay locked

Do the big search (steps 1-4) once, then only make small corrections:

```text
TRACK : for every new frame
          expect the PRS 196608 samples after the last one
          nudge timing to where the PRS spike really is
          frequency += 0.1 x (leftover error just measured)
          several bad frames in a row -> SEARCH again
```

The small factor stops one noisy frame from throwing you off. In a full receiver the best "am I locked?" test is whether the FIC data passes its CRC.

## 8. DAB+ only: the superframe

Audio comes in **superframes** of 5 logical frames (5 x 24 ms = 120 ms), and you must find which frame is the first. The first one starts with a 16-bit **Fire code** computed over the next 9 bytes: polynomial (x^11 + 1)(x^5 + x^3 + x^2 + x + 1) = `0x782F`, register starting at zero. Collect 5 frames, run Reed-Solomon, check the Fire code; if it fails, drop the oldest frame, add the next one, try again. (Checking the Fire code on the raw bytes first and running Reed-Solomon afterwards also works.) Reject all-zero data: it would pass the check.

## Several SDR channels (direction finding, passive radar)

The question changes: not "where is the transmitter's frame?" but **"how do my channels differ?"** (whole-sample delay, fraction of a sample, phase, gain, drift).

| Your hardware | Good enough? |
|---|---|
| separate dongles, each with its own crystal | practically no: phase drifts all the time |
| tuners sharing one clock | yes, after calibration at every start or retune |
| coherent units such as KrakenSDR | yes, a built-in noise source does the calibration |

Four golden rules:

1. **Calibrate with one common signal fed into all inputs** (noise source + splitter + equal cables). Not with the antenna signals: their phase differences are exactly what you want to measure.
2. **Run DAB sync on one channel only and apply identical corrections to all.** Correcting each channel on its own destroys the phase differences.
3. **Calibrate again** after a restart, retune, sample rate change or gain change.
4. **Fixed gain, no AGC.**

Measuring the difference: cross-correlation gives the whole-sample delay; the tilt of the remaining phase across frequency gives the fraction; what is left is phase and gain. Repeat on several blocks: a phase that keeps creeping means the channels are not coherent.

**Direction finding.** Phase difference = 360° x d x sin(angle) / wavelength, angle measured from straight ahead. At 200 MHz the wavelength is 1.5 m; keep the spacing d at half a wavelength (0.75 m) or less, or two directions give the same reading. Two antennas cannot tell front from back. Antenna cables must be equal or measured; calibration does not see them. Several transmitters share the frequency, so you may see several directions mixed.

**Passive radar.** Align the channels, sync on the reference antenna, rebuild a clean reference by deciding the bits and modulating them again, remove the direct signal from the surveillance antenna, correlate over delay and Doppler. One sample is about 146 m of extra path; the 1.536 MHz bandwidth separates echoes about 195 m apart.

## When it does not work

| What you see | Likely reason | What to try |
|---|---|---|
| no NULL dip found | wrong frequency, weak signal, AGC on | check the channel, fix the gain, move the antenna |
| dip found, phase error near 26° | I and Q swapped, wrong sample rate, frequency error beyond the search range, very weak signal | check the file format, widen the step 3 search, improve the antenna |
| frequency estimate jumps by 1000 Hz | error is close to halfway between carriers | always run step 3 **after** step 2; use only the sum |
| timing jumps between places | echoes, or TII making the NULL dip shallower | prefer the earliest peak, only search near the last position |
| fine at first, then fails | no tracking | step 7 |
| direction jumps after restart | old calibration | calibrate again |

## Status and where to go next

- The program in the full guide was tested on **simulated** signals only (frequency error up to ±35 kHz, clock error up to ±60 ppm, 8-30 dB signal-to-noise, one echo): timing within about half a sample, clock within 1 ppm, frequency within 0.2 Hz once the clock error's scaling of the frequency is accounted for. It has not been run on an off-air recording yet.
- It covers Mode I only and stops after synchronisation; deinterleaving, Viterbi, Reed-Solomon and the AAC decoder are not included.
- Build and run it from the full guide:

```bash
awk '/^```cpp/{f=1;next} /^```/{f=0} f' dab_sync_explained.md > dab_sync.cpp
g++ -O2 -std=c++17 dab_sync.cpp -o dab_sync
./dab_sync            # simulation: damaged signal, repaired
./dab_sync rec.iq     # your own rtl_sdr recording (8-bit IQ at 2.048 MS/s)
```

- Read more: **ETSI EN 300 401** (the signal, PRS tables), **ETSI TS 102 563** (DAB+ audio and superframe), **welle.io** `ofdm-processor.cpp` and **DABlin** `dabplus_decoder.cpp` (complete open-source receivers).
