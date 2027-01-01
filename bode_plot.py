import matplotlib.pyplot as plt   # Import plotting library for graphs
import numpy as np                # Import numerical library for arrays and math
from scipy import signal          # From the scipy library, just bring in the signal module
import argparse                   # Import command line option handling
import re                         # Import regex library for flexible expression parsing

# This is the complete Transfer function H(s) = 0.2*(s + 10) / (s*(s + 2))
# Inputs can be in factored form:     e.g.  0.2*(s^2 + 3s + 2)(s + 10)  or  0.2(s+10)
# Inputs can be in distributed form:  e.g.  s^5 + 5s^4 + 2s + 1         or  0.2*s + 2
# Factored and distributed forms can be mixed, e.g.  (s^2 + 2s + 5)(s + 1)
# Asterisks for multiplication are optional in all cases


def parse_distributed(expr, scalar=1.0):
    """
    Parse a single distributed polynomial string like s^5 + 5s^4 + 2s + 1
    into a coefficient array in descending power order, e.g. [1, 5, 0, 0, 2, 1].
    An optional scalar is applied to the entire result.
    """

    # Split on + or - boundaries, keeping the sign attached to each term
    terms = re.findall(r'[+-]?[^+-]+', expr)    # Each element is one term like '-3s^2' or '+5'
    if not terms or ''.join(terms) != expr:     # Leftover characters mean a typo such as 's +' or 's ++ 2'
        raise ValueError(f"could not read '{expr}'")
    parsed = {}     # Map from integer power -> float coefficient

    for term in terms:
        term = term.strip('*')      # Remove any stray asterisks at the edges of the term

        # A term can be divided by a number, as in the s/10 of '(s/10 + 1)'
        divisor = 1.0
        division = re.fullmatch(r'(.+)/(\d*\.?\d+)', term)
        if division:
            term, divisor = division.group(1), float(division.group(2))

        if 's' in term:
            # Term contains 's', so split around it to get the coefficient and exponent
            parts = term.split('s')
            if len(parts) > 2 or (parts[1] and not parts[1].startswith('^')):   # e.g. 's2' or 'ss'
                raise ValueError(f"could not read '{term}'")
            coeff_str = parts[0].strip('*')     # Everything left of 's' is the coefficient

            # Handle cases where coefficient is implicit: '', '+' -> 1, '-' -> -1
            if coeff_str in ('', '+'):  coeff_str = '1'
            if coeff_str == '-':        coeff_str = '-1'

            exp_part = parts[1].lstrip('^')                            # Exponent is after 's^'
            power = int(exp_part) if exp_part else 1                    # Default power of bare 's' is 1

            coeff = float(coeff_str)
        else:
            # No 's' in term, it is a pure constant
            coeff = float(term)
            power = 0

        parsed[power] = parsed.get(power, 0) + coeff / divisor   # Accumulate in case of duplicate powers
    
    max_power = max(parsed.keys()) if parsed else 0     # Highest power present in the expression

    # Build array in descending power order and apply the scalar multiplier
    coeffs = np.array([parsed.get(p, 0.0) for p in range(max_power, -1, -1)])
    coeffs *= scalar

    return coeffs   # Return numpy array for use with np.polymul


def parse_expression(expr):
    """
    Parse a polynomial expression string of any order into a coefficient list
    in descending power order, e.g. [1, 2, 0] = s^2 + 2s + 0.
    Accepts factored form, distributed form, or a mix of both.
    Handles optional asterisks and a leading scalar multiplier.
    Examples:
        's^5 + 5s^4 + 3s + 1'          -> distributed, any order
        '(s^2 + 2s + 5)(s + 1)'        -> factored with quadratic inner group
        '0.2(s + 10)(s^3 + s + 4)'     -> scalar * mixed-order factored form
        's(s^2 + 3s + 2)'              -> bare s token times a quadratic group
        '(s + 1)^2'                    -> repeated factor
    """

    expr = expr.replace(" ", "")        # Strip all whitespace for uniform processing
    expr = expr.replace("**", "^")      # Normalize Python exponent ** to caret ^

    # --- Step 1: Decide between factored and pure distributed form ---
    # If there are no parentheses, the entire expression is one distributed polynomial.
    # This check comes before the scalar step so the 5 in '5s + 1' stays with its own term.
    if '(' not in expr:
        return parse_distributed(expr).tolist()     # Parse and return immediately

    # --- Step 2: Extract an optional leading sign and scalar multiplier ---
    # A scalar is a plain number sitting before the first '(' or 's'
    scalar = 1.0
    if expr[0] in '+-':
        scalar = -1.0 if expr[0] == '-' else 1.0    # Keep the sign of e.g. '-(s - 1)'
        expr = expr[1:]
    scalar_match = re.match(r'^(\d*\.?\d+)\*?(?=[\(s])', expr)
    if scalar_match:
        scalar *= float(scalar_match.group(1))      # Store the numeric scalar value
        expr = expr[scalar_match.end():]            # Trim the scalar off the front

    # --- Step 3: Factored form, tokenise into individual multiplicative factors ---
    # Tokens are: bare 's', 's^n', or a '(...)' group containing any polynomial, optionally raised to a power
    tokens = re.findall(r's\^\d+|s(?!\^)|\([^()]+\)(?:\^\d+)?', expr)
    if ''.join(tokens) != expr.replace('*', ''):    # Anything left over means part of the input was not understood
        raise ValueError(f"could not read '{expr}'")

    poly = np.array([scalar])       # Running product polynomial, seeded with the scalar

    for token in tokens:
        if token == 's':
            factor = np.array([1.0, 0.0])   # Bare 's' is the polynomial [1, 0] = s^1 + 0

        elif token.startswith('s^'):
            power = int(token[2:])          # Extract integer exponent n from 's^n'
            factor = np.zeros(power + 1)    # Build [1, 0, 0, ..., 0] of length power+1
            factor[0] = 1.0

        else:
            # Parenthesised group — strip the parens and parse the inside as a distributed polynomial
            # This handles any order: (s+1), (s^2+2s+5), (s^3+4s^2+s+2), etc.
            inner, _, power = token[1:].partition(')')      # Split '(s+1)^2' into 's+1' and '^2'
            base = parse_distributed(inner, scalar=1.0)     # Parse inner polynomial, scalar applied later
            factor = np.array([1.0])
            for _ in range(int(power[1:]) if power else 1): # Repeat the factor for powers such as (s+1)^2
                factor = np.polymul(factor, base)

        poly = np.polymul(poly, factor)     # Multiply the running product by this factor

    return poly.tolist()    # Return as plain list for use with scipy.signal


def unwrap(expr):
    """Take off parentheses that wrap the whole expression: '(s(s+1))' becomes 's(s+1)'."""
    while expr.startswith('('):
        depth = 0
        for i, char in enumerate(expr):
            depth += (char == '(') - (char == ')')
            if depth == 0:
                break
        if i != len(expr) - 1:      # The first '(' closes before the end, so it belongs to one factor
            break
        expr = expr[1:-1]
    return expr


def split_transfer_function(text):
    """
    Split a whole transfer function at its main slash and return (numerator, denominator) as text.
    'K(s + 10) / (s(s + 2))' becomes ('(s+10)', 's(s+2)'). With no slash, the denominator is None.
    A letter K may stand in for the gain. It is taken out because the gain is entered on its own.
    """
    expr = text.replace(' ', '').replace('**', '^').replace('k', 'K')
    expr = unwrap(re.sub(r'^[A-Za-z]\(s\)=', '', expr))    # Allow 'H(s) = ...' to be pasted as is

    slashes, depth = [], 0
    for i, char in enumerate(expr):
        depth += (char == '(') - (char == ')')
        if depth < 0:
            raise ValueError("there is a closing parenthesis without an opening one")
        if char == '/' and depth == 0:
            slashes.append(i)
    if depth:
        raise ValueError("a closing parenthesis is missing")
    if len(slashes) > 1:
        raise ValueError("use one main slash, and put parentheses around everything under it")

    num, den = (expr[:slashes[0]], expr[slashes[0] + 1:]) if slashes else (expr, None)
    if not num or den == '':
        raise ValueError("one side of the slash is empty")
    num = unwrap(num)

    if 'K' in num:
        outside = num.lstrip('+-')
        while '(' in outside:                       # Blank out the parentheses to look only at what is outside them
            outside, count = re.subn(r'\([^()]*\)', '#', outside)
            if not count:
                break
        if num.count('K') > 1 or 'K' not in outside or '+' in outside or '-' in outside:
            raise ValueError("K can only multiply the whole numerator, like K(s + 10)")
        num = re.sub(r'\*?K\*?', '', num)
        if num in ('', '+', '-'):
            num += '1'
    if den and 'K' in den:
        raise ValueError("K needs to be in the numerator")
    return num, unwrap(den) if den else None


def roots_of(coeffs):
    """Return the roots of a polynomial as a list, with tiny rounding errors cleaned up."""
    roots = np.roots(coeffs)
    return [complex(0 if abs(r.real) < 1e-9 * max(1, abs(r)) else r.real, r.imag) for r in roots]


class System:
    """
    A transfer function stored as a gain, a list of zeros, and a list of poles:
        H(s) = gain * (s - z1)(s - z2)... / ((s - p1)(s - p2)...)
    Storing it this way is what lets a pole or zero be dragged and the plots redrawn.
    """

    def __init__(self, num_coeffs, den_coeffs, gain=1.0):
        num = np.trim_zeros(np.atleast_1d(num_coeffs), 'f')     # Drop zero coefficients at the front
        den = np.trim_zeros(np.atleast_1d(den_coeffs), 'f')
        if len(num) == 0 or len(den) == 0:
            raise ValueError("the numerator and denominator can't be zero")
        if not np.isfinite(gain) or gain == 0:
            raise ValueError("the gain needs to be a number other than 0")
        self.gain = gain * num[0] / den[0]          # The gain multiplies whatever was typed
        self.zeros = roots_of(num)
        self.poles = roots_of(den)

    def coefficients(self):
        """Multiply the roots back out into numerator and denominator coefficients."""
        return self.gain * np.atleast_1d(np.poly(self.zeros).real), np.atleast_1d(np.poly(self.poles).real)

    def corners(self):
        """Distance of every root from the origin, which is where the magnitude curve bends."""
        return [abs(r) for r in self.zeros + self.poles if abs(r) > 1e-9] or [1.0]

    def frequencies(self, decades=1, points=1000):
        """Log-spaced frequencies covering every corner, plus extra points where a peak or notch is narrow."""
        low = np.floor(np.log10(min(self.corners())) + 1e-9) - decades
        high = np.ceil(np.log10(max(self.corners())) - 1e-9) + decades
        w = np.logspace(low, high, points)
        for r in self.zeros + self.poles:
            if r.imag > 0:
                w = np.append(w, r.imag + max(abs(r.real), r.imag * 1e-4) * np.linspace(-2, 2, 13))
        return np.sort(w[(w >= 10**low) & (w <= 10**high)])

    def bode(self, w):
        """Magnitude in dB and phase in degrees, from SciPy."""
        with np.errstate(divide='ignore'):      # A zero exactly on the axis gives log10(0), which is fine to plot
            _, mag, phase = signal.bode(signal.TransferFunction(*self.coefficients()), w=w)
        return mag, phase

    def sketch(self, w):
        """
        The straight-line approximation drawn by hand: each root is flat until its corner
        frequency, then bends the line by 20 dB per decade (up for a zero, down for a pole).
        """
        mag = np.full(len(w), 20 * np.log10(abs(self.gain)))
        for z in self.zeros: mag += 20 * np.log10(np.maximum(w, abs(z)))
        for p in self.poles: mag -= 20 * np.log10(np.maximum(w, abs(p)))
        return mag


def stability(system):
    """A system is stable when every pole is in the left half of the s-plane."""
    rightmost = max((p.real for p in system.poles), default=-1)
    if rightmost > 0:   return "Unstable"
    if rightmost == 0:  return "Marginally Stable"
    return "Stable"


def classify_filter(system):
    """
    Name the filter from the shape of its response, so it works at any order:
    what happens at very low frequency, at very high frequency, and in between.
    """
    at_origin = sum(abs(z) < 1e-9 for z in system.zeros) - sum(abs(p) < 1e-9 for p in system.poles)
    excess = len(system.zeros) - len(system.poles)      # Above 0 the curve ends rising, below 0 it ends falling

    if not system.zeros and not system.poles:
        return "Plain Gain"
    if at_origin < 0:                                   # Pole at s=0, so the curve starts infinitely high
        return "Integrator / Low-Pass" if excess < 0 else "Integrator"
    if excess > 0:                                      # More zeros than poles, so the curve never stops rising
        return "Differentiator" if at_origin > 0 else "Rises at High Frequency"
    if at_origin > 0:                                   # Zero at s=0 blocks low frequencies
        return "Band-Pass" if excess < 0 else "High-Pass"

    mag, _ = system.bode(system.frequencies(decades=3))
    left, right, top, bottom = mag[0], mag[-1], mag.max(), mag.min()
    if excess < 0:
        return "Low-Pass with a Resonant Peak" if top > left + 3 else "Low-Pass"
    if top - bottom < 0.1:
        return "All-Pass"                               # Only the phase changes
    if bottom < min(left, right) - 3:
        return "Notch / Band-Stop"
    if top > max(left, right) + 3:
        return "Peaking"
    return "Shelving"


def find_margins(system):
    """
    Treat H(s) as the open loop of a feedback system and measure how close it is to instability.
    Returns (phase margin, its frequency) and (gain margin, its frequency), or None where there is no crossing.
    """
    if stability(system) == "Unstable":
        return None, None                               # The usual margins don't apply with an unstable open loop

    w = system.frequencies(decades=4, points=20000)
    mag, phase = system.bode(w)
    turn = (phase + 180 + 180) % 360 - 180              # Distance from -180 degrees, wrapped to -180..180

    def crossings(y, other, max_jump):
        found = []
        keep = np.flatnonzero(np.abs(y) > 1e-9)         # A point sitting on the line is not a crossing yet
        for i, j in zip(keep[:-1], keep[1:]):
            if y[i] * y[j] < 0 and abs(y[i] - y[j]) < max_jump:
                t = y[i] / (y[i] - y[j])                # Interpolate between the two points
                found.append((other[i] + t * (other[j] - other[i]), w[i] * (w[j] / w[i]) ** t))
        return min(found, key=lambda m: abs(m[0])) if found else None

    phase_margin = crossings(mag, turn, np.inf)         # Where the gain is 0 dB
    gain_margin = crossings(turn, -mag, 170)            # Where the phase is -180 degrees
    return phase_margin, gain_margin


class BodeWindow:
    """One window with the pole-zero map, magnitude, and phase. Poles and zeros can be dragged with the mouse."""

    def __init__(self, system):
        self.system = system
        self.dragged = None         # (list, index, index of its mirror image) while the mouse is down

        self.fig = plt.figure(figsize=(12, 6.5), layout='constrained')
        grid = self.fig.add_gridspec(2, 2, width_ratios=[1, 1.3])
        self.map_ax = self.fig.add_subplot(grid[:, 0])
        self.mag_ax = self.fig.add_subplot(grid[0, 1])
        self.phase_ax = self.fig.add_subplot(grid[1, 1], sharex=self.mag_ax)

        self.reach = 1.4 * max(system.corners())        # Half the width of the pole-zero map
        self.fig.canvas.mpl_connect('button_press_event', self.grab)
        self.fig.canvas.mpl_connect('motion_notify_event', self.drag)
        self.fig.canvas.mpl_connect('button_release_event', self.drop)
        self.draw()

    def draw(self):
        system = self.system
        w = system.frequencies()
        mag, phase = system.bode(w)
        phase_margin, gain_margin = find_margins(system)

        # --- Pole-zero map ---
        ax = self.map_ax
        ax.clear()
        ax.axvspan(0, self.reach, color='tab:red', alpha=0.07)      # The unstable half
        ax.axhline(0, color='gray', lw=0.8)
        ax.axvline(0, color='gray', lw=0.8)
        ax.plot([z.real for z in system.zeros], [z.imag for z in system.zeros], 'o', ms=10, mew=2, mfc='none', color='tab:blue', label='Zeros')
        ax.plot([p.real for p in system.poles], [p.imag for p in system.poles], 'x', ms=10, mew=2.5, color='black', label='Poles')
        ax.set(xlim=(-self.reach, self.reach), ylim=(-self.reach, self.reach), box_aspect=1,
               xlabel='Real', ylabel='Imaginary [rad/s]', title='Poles and Zeros (drag to move)')
        ax.grid(True, alpha=0.4)
        ax.legend(loc='upper left')

        # --- Magnitude Bode Plot ---
        ax = self.mag_ax
        ax.clear()
        ax.semilogx(w, system.sketch(w), '--', color='gray', lw=1.2, label='Straight-line sketch')
        ax.semilogx(w, mag, color='tab:green', lw=2, label='Magnitude')
        ax.set(ylabel='Magnitude [dB]', title='Magnitude')
        top = np.ceil(max(mag[np.isfinite(mag)].max(), 0) / 20) * 20 + 5
        ax.set_ylim(max(mag[np.isfinite(mag)].min() - 5, top - 125), top)
        ax.legend(loc='best')

        # --- Phase Bode Plot ---
        ax = self.phase_ax
        ax.clear()
        ax.semilogx(w, phase, color='tab:green', lw=2)
        ax.set(xlabel='Frequency [rad/s]', ylabel='Phase [degrees]', title='Phase', xlim=(w[0], w[-1]))
        ax.yaxis.set_major_locator(plt.MultipleLocator(90 if np.ptp(phase) > 180 else 45))

        # Mark where each margin is measured
        for ax, margin, name, unit in ((self.mag_ax, gain_margin, 'Gain', ' dB'), (self.phase_ax, phase_margin, 'Phase', '°')):
            if margin and w[0] <= margin[1] <= w[-1]:
                ax.axvline(margin[1], color='tab:orange', ls=':', lw=1.5, label=f'{name} margin: {margin[0]:.1f}{unit}')
                ax.legend(loc='best')
        for ax in (self.mag_ax, self.phase_ax):
            ax.grid(True, which='both', alpha=0.4)

        self.fig.suptitle(f"Filter Type: {classify_filter(system)}   |   {stability(system)}\n{describe_margins(phase_margin, gain_margin)}")
        self.fig.canvas.draw_idle()

    def grab(self, event):
        """Pick up the nearest pole or zero, as long as the click was close to it."""
        if event.inaxes is not self.map_ax or self.fig.canvas.toolbar and self.fig.canvas.toolbar.mode:
            return
        click = complex(event.xdata, event.ydata)
        nearest = min(((abs(r - click), roots, i) for roots in (self.system.zeros, self.system.poles)
                       for i, r in enumerate(roots)), key=lambda n: n[0], default=None)
        if nearest and nearest[0] < 0.08 * self.reach:
            _, roots, i = nearest
            # Complex roots come in mirrored pairs, so find the partner that has to move too
            twin = None
            if abs(roots[i].imag) > 1e-9:
                twin = min((j for j in range(len(roots)) if j != i), key=lambda j: abs(roots[j] - roots[i].conjugate()))
            self.dragged = (roots, i, twin)

    def drag(self, event):
        if not self.dragged or event.inaxes is not self.map_ax:
            return
        roots, i, twin = self.dragged
        if twin is None:
            roots[i] = complex(event.xdata, 0)          # A lone real root can only slide along the real axis
        else:
            roots[i] = complex(event.xdata, event.ydata)
            roots[twin] = roots[i].conjugate()
        self.draw()

    def drop(self, event):
        self.dragged = None


def describe_margins(phase_margin, gain_margin):
    """Put both margins into one line of text."""
    pm = f"{phase_margin[0]:.1f}° at {phase_margin[1]:.3g} rad/s" if phase_margin else "none"
    gm = f"{gain_margin[0]:.1f} dB at {gain_margin[1]:.3g} rad/s" if gain_margin else "none"
    return f"Phase Margin: {pm}   |   Gain Margin: {gm}"


def prompt(label, read):
    """
    Repeatedly prompt the user until the answer can be read.
    Prints a clean error block on failure and asks again.
    """
    while True:
        raw = input(label)
        try:
            return read(raw)                            # Return on success, exiting the loop
        except Exception as error:
            print()
            print("  ----------------------------------------")
            print("  Error: could not read that.")
            print(f"  {error}")
            print("  Double-check your typing and try again.")
            print("  ----------------------------------------")
            print()                                     # Clean visual separation before re-prompt


def read_polynomial(text):
    """Parse one side of the transfer function, and reject zero."""
    coeffs = parse_expression(text)
    if not any(coeffs):
        raise ValueError("neither side can be zero")
    return coeffs


def read_transfer_function(text):
    """Parse 'numerator / denominator' into two coefficient lists. The second is None if there was no slash."""
    num, den = split_transfer_function(text)
    return read_polynomial(num), read_polynomial(den) if den else None


def read_gain(text):
    """Parse the gain. A blank answer means it isn't known, and returns None."""
    if not text.strip():
        return None
    gain = float(text)
    if not np.isfinite(gain) or gain == 0:
        raise ValueError("the gain needs to be a number other than 0")
    return gain


def main():
    options = argparse.ArgumentParser(description="Draw the Bode plot of a transfer function H(s).")
    options.add_argument('transfer_function', nargs='?', help='e.g. "50 / (s(s + 1)(s + 5))"')
    options.add_argument('denominator', nargs='?', help='only if the first expression is just the numerator')
    options.add_argument('--gain', type=float, help='gain K that multiplies the transfer function (1 if left out)')
    options.add_argument('--save', metavar='FILE', help='save the plot as an image instead of opening a window')
    args = options.parse_args()

    if args.transfer_function:
        # Everything was given on the command line, so there is nothing to ask
        gain = args.gain
        try:
            numerator_coeffs, denominator_coeffs = read_transfer_function(args.transfer_function)
            if args.denominator:
                if denominator_coeffs:
                    raise ValueError("the denominator was given twice")
                denominator_coeffs = read_polynomial(unwrap(args.denominator.replace(' ', '')))
            denominator_coeffs = denominator_coeffs or [1.0]
            system = System(numerator_coeffs, denominator_coeffs, 1.0 if gain is None else gain)
        except Exception as error:
            options.error(f"could not read that transfer function: {error}")
    else:
        # --- Prompt the user for the transfer function ---
        print("\nEnter your transfer function on one line.")
        print("  For example:  50 / (s(s + 1)(s + 5))   or   (0.2s + 2) / (s^2 + 2s)")
        print("  Asterisks are optional.\n")
        numerator_coeffs, denominator_coeffs = prompt("H(s) = ", read_transfer_function)
        if denominator_coeffs is None:                  # No slash, so the other half may still be coming
            denominator_coeffs = prompt("Denominator [press Enter if there isn't one]: ",
                                        lambda text: read_polynomial(unwrap(text.replace(' ', '')) or '1'))
        gain = args.gain
        if gain is None:
            gain = prompt("Gain K [press Enter if you don't know it]: ", read_gain)
        system = System(numerator_coeffs, denominator_coeffs, 1.0 if gain is None else gain)

    print(f"\nParsed numerator coefficients:   {numerator_coeffs}")     # Confirm parsed numerator
    print(f"Parsed denominator coefficients: {denominator_coeffs}")     # Confirm parsed denominator
    if gain is None:
        print("Gain K: not given, so it counts as 1. The shape and the phase are right either way,")
        print("        but the height of the magnitude plot and both margins depend on the real K.\n")
    else:
        print(f"Gain K: {gain:g}\n")
    print(f"Detected filter type: {classify_filter(system)}")
    print(f"Stability: {stability(system)}")
    print(describe_margins(*find_margins(system)) + "\n")

    window = BodeWindow(system)
    if args.save:
        window.fig.savefig(args.save, dpi=150)
        print(f"Saved {args.save}")
    else:
        plt.show()                                      # Open the window


if __name__ == '__main__':
    main()
