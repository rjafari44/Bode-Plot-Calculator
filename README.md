# Bode Plot Calculator
#### Type a transfer function the way you'd write it on paper, and get its Bode plot, pole-zero map, filter type, and stability margins in one window. Drag a pole or zero and everything redraws.

**[Try the interactive version in your browser](https://rjafari44.github.io/projects/software/bode-plot-calculator.html)**, with nothing to install.

![The plot window for H(s) = 50 / (s(s + 1)(s + 5))](images/bode-plot-window.png)

---

### Features

- Accepts expressions in **factored**, **distributed**, or **mixed** form, with optional asterisks and powers such as `(s + 1)^2`
- **Draggable poles and zeros**: move one on the map and the magnitude, phase, filter type, and margins update. Complex poles and zeros move as a pair
- **Gain and phase margins**, marked on the plots at the frequency where each is measured
- **Straight-line sketch** drawn over the real curve, to check hand-drawn Bode plots
- **Filter type and stability** for systems of any order
- **Input validation**: if a typo is detected, the script asks you to re-enter rather than crashing or guessing
- Runs from prompts or **straight from the command line**, and can save the plot as an image

---

### Setup

Create a virtual environment and install the dependencies (Python 3.11 or newer):

```bash
python3 -m venv venv
source venv/bin/activate
pip install -r requirements.txt
```

---

### How to Run

With prompts:

```bash
./run.sh
```

In one line:

```bash
./run.sh "50" "s(s + 1)(s + 5)"
```

Saving an image instead of opening a window:

```bash
./run.sh "50" "s(s + 1)(s + 5)" --save plot.png
```

---

### Input Format

The numerator and denominator are entered separately, so the slash between them is never typed.

- **Factored**: `0.2(s + 10)(s + 2)`, `s(s + 2)`, `(s + 1)^2`
- **Distributed**: `0.2s + 2`, `s^5 + 5s^4 + 3s + 1`
- **Mixed**: `0.2(s + 10)(s^2 + 3s + 2)`

Missing powers are filled in automatically, and `0.2*(s+10)` and `0.2(s+10)` are treated identically.

---

### Example

For the transfer function:

$$H(s) = \frac{50}{s(s + 1)(s + 5)}$$

```
Parsed numerator coefficients:   [50.0]
Parsed denominator coefficients: [1.0, 6.0, 5.0, 0.0]

Detected filter type: Integrator / Low-Pass
Stability: Marginally Stable
Phase Margin: -10.5° at 2.86 rad/s   |   Gain Margin: -4.4 dB at 2.24 rad/s
```

Both margins are negative, so this system would be unstable if it were put in a feedback loop as it is. Lowering the gain by more than 4.4 dB fixes that.

---

### How It Works

The transfer function is stored as a gain, a list of zeros, and a list of poles:

$$H(s) = K\,\frac{(s - z_1)(s - z_2)\cdots}{(s - p_1)(s - p_2)\cdots}$$

Dragging a point changes one number in those lists. The script multiplies the roots back into coefficients, SciPy computes the new frequency response, and Matplotlib redraws the window.

**Filter type** comes from the shape of the curve: what it does at very low frequencies, at very high frequencies, and in between.

- **Low-Pass**: passes lows, blocks highs (named "with a Resonant Peak" when there is one)
- **High-Pass**: blocks lows, passes highs
- **Band-Pass**: blocks both ends
- **Notch / Band-Stop**: passes both ends, dips between
- **Peaking**: passes both ends, peaks between
- **All-Pass**: same level everywhere
- **Shelving**: settles at two different levels
- **Integrator or Differentiator**: a pole or extra zero at s = 0

**Margins** treat H(s) as the open loop of a feedback system. The phase margin is how far the phase is from -180° where the gain crosses 0 dB, and the gain margin is how far the gain is below 0 dB where the phase crosses -180°.

---

### Tests

```bash
python3 -m unittest
```
