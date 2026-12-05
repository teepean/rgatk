# Behaviour specification: `Double.toString(double)` in JDK 17

Status: clean-room behaviour specification for rgatk (GPL-3.0-or-later). It describes, as
mathematics and rules, exactly which string JDK 17 returns from `Double.toString(double)` (and
hence `String.valueOf(double)` and string concatenation of a `double`). It contains no source code.
It is complete enough to reproduce every line of the committed fixtures, including the outputs that
are *not* the shortest decimal (JDK 17 predates the JDK 19 change to shortest output).

The same digit generator, with one difference (section 6.4), feeds `String.format("%.Nf"/"%.Ne")`;
see `formatter.md` in this directory.

Fixtures: `crates/rgatk-java/tests/data/hc/jformat_values.tsv` (column 2) and the digests in
`jformat_digests.tsv` (categories `specials`, `literals`, `bigties`, `pow10`, `ties`, `raw`,
`annot`; generators in `crates/rgatk-java/tests/jformat.rs`). Hex inputs below are the raw IEEE 754
bit patterns, as in the fixture's first column.

## 1. Overview

1. NaN, infinities and zeros have fixed outputs (section 2).
2. Otherwise the absolute value is converted to a **digit string** d1 d2 … dn (each 0–9) and a
   **decimal exponent** X, meaning |v| ≈ 0.d1d2…dn × 10^X. There are two procedures: the
   *integer procedure* (section 4) for integral values below 2^63, and the *general procedure*
   (sections 5–7) for everything else.
3. The digits and exponent are laid out in plain or computerized scientific notation
   (section 3), with a leading `-` if the sign bit is set.

The digit string normally has no trailing zeros, but it can end in zero in the two special cases
of sections 7.2 and 7.3. The layout prints whatever digits it is given.

## 2. Special values

| input | output |
|---|---|
| any NaN (whatever its sign bit and payload) | `NaN` |
| +∞ / −∞ | `Infinity` / `-Infinity` |
| +0.0 | `0.0` |
| −0.0 (bits 8000000000000000) | `-0.0` |

For the layout, zero is the digit string `0` with X = 0.

## 3. Layout (digits and exponent to text)

Given digits d1…dn and exponent X (and a `-` prefix for a set sign bit):

- **Plain, 1 ≤ X ≤ 7** (|v| in [1, 10^7) after rounding):
  - if n ≤ X: all n digits, then X − n zeros, then `.0`;
  - if n > X: the first X digits, `.`, the remaining n − X digits.
- **Plain, −2 ≤ X ≤ 0** (|v| in [10^−3, 1)): `0.`, then −X zeros, then all n digits.
- **Scientific, otherwise** (X ≥ 8 or X ≤ −3): d1, `.`, then d2…dn (or a single `0` if n = 1),
  then `E`, then X − 1 written in decimal with a `-` sign if negative and no `+` sign or leading
  zeros.

Examples: digits `1`, X = 1 → `1.0`; digits `5`, X = 3 → `500.0`; digits `125`, X = 1 →
`1.25`; digits `1`, X = −4 → `1.0E-5`; digits `17976931348623157`, X = 309 →
`1.7976931348623157E308`; digits `1`, X = 0 → `0.1`; digits `1`, X = −2 → `0.001`.

## 4. Unpacking the value

For finite non-zero v, take |v| and write it as

    |v| = F × 2^(E − 52),   2^52 ≤ F < 2^53 (F an integer).

- Normal numbers: F is the 52 stored fraction bits plus the implicit leading 1, E is the stored
  exponent minus 1023. Let **P = 53**.
- Subnormal numbers (stored exponent 0, fraction f ≠ 0): let P = the bit length of f (1…52). F is f
  shifted left until bit 52 is set (shift 53 − P), and E = −1022 − (53 − P), so that the equation
  above still holds. (P is the number of significant bits actually available.)

Further quantities:

- **N** = the number of bits of F from its leading 1 to its lowest set bit (i.e. 53 minus the
  number of trailing zero bits of F). **F′** = F with those trailing zeros removed (odd, N bits).
  So |v| = F′ × 2^(E − N + 1).
- **T** = max(0, N − 1 − E): the number of binary digits after the binary point in |v|.

### 4.1 Integer procedure (|v| an integer below 2^63)

If T = 0 and E ≤ 62 (|v| is an integer and |v| < 2^63), the digits come from the exact integer
value I = |v|, with a possible coarsening for E ≥ 58:

- Let p = E − 54. If p ≥ 2, let k = ⌊log10(2^p)⌋ (number of decimal digits of 2^p, minus one);
  otherwise k = 0. Over the possible range E ≤ 62 this gives k = 0 for E ≤ 57, k = 1 for
  E = 58…60, k = 2 for E = 61, 62.
- If k > 0: divide I by 10^k; if the remainder is at least 10^k / 2, add one to the quotient
  (round half up on the discarded decimal digits). The result I′ represents I′ × 10^k.
- The digit string is the decimal representation of I′ with trailing zeros removed; X is the
  number of decimal digits of I′ plus k.

This procedure ignores the shortest-uniqueness criterion entirely: integers in [10^16, 2^63) are
printed with all their (up to 19) significant digits, minus k.

Fixture examples (`pow10` category): 4376345785d8a001 = 100000000000000016 → `1.00000000000000016E17`
(18 digits); 43abc16d674ec7ff = 999999999999999872 (E = 59, k = 1, 99999999999999987|2 → rounds to
99999999999999987) → `9.9999999999999987E17`; 4376345785d89fff → `9.9999999999999984E16`.
Small integers: 3ff0000000000000 → digits `1`, X = 1 → `1.0`; 1e7 → `1.0E7`.
Black-box check: 2^62 = 4611686018427387904 (E = 62, k = 2, …879|04 → …879) →
`4.6116860184273879E18`.

All other finite non-zero values use the general procedure.

## 5. General procedure: exponent estimate and scaled integers

### 5.1 Decimal exponent estimate K

Let m = 1 + (F − 2^52)/2^52 be the significand of F scaled into [1, 2) (for subnormals, computed
from the shifted F). The estimate K is the floor of the IEEE double-precision evaluation, left to
right with each operation rounded to nearest, of

    (m − 1.5) × c1 + c2 + E × c3

where c1, c2, c3 are the doubles nearest to these decimal numbers:

- c1 = 0.289529654 (the value 1/(1.5 · ln 10) = 0.28952965460… truncated to nine decimals),
- c2 = 0.176091259 (log10 1.5 = 0.17609125905… to nine decimals),
- c3 = 0.301029995663981 (log10 2 = 0.30102999566398119… to fifteen decimals).

That is, log10 is approximated by its tangent line at m = 1.5. Because log10 is concave the
tangent line is never below log10 m (the shortened coefficients lower it by at most about
10^−10), so K is either ⌊log10 |v|⌋ (the correct exponent) or one more than it. It is one too high
in a band just below each power of ten, whose width depends on the significand. (Checked at the
smallest double at or above every power of ten from 10^−323 to 10^308; the estimate is monotone in
|v|, so K is never too low.) The procedure below detects and corrects a too-high K in its first
step, but the value of K also selects the arithmetic path (section 5.3) and is responsible for
the leading-zero case of section 7.2, so it must be reproduced exactly as defined here.

### 5.2 The integers B, S and M

The general procedure works with three positive integers with these ratios:

- B / S = |v| / 10^K (so 1 ≤ B/S < 10 if K is correct, and 0.1 ≤ B/S < 1 if K is one too high);
- M / S = μ / 10^K, where μ is the **error bound**: half of one unit in the last place of v,
  i.e. 2^(E − P), except that when F′ = 1 (F is a power of two, N = 1) μ is halved again to
  2^(E − P − 1). This halving applies to every power-of-two significand, including the smallest
  normal number and subnormal powers of two, even where the gap below the value is not actually
  smaller.

Their exact scaling matters (it decides the arithmetic path and, on the 64-bit path, overflow), so
define them as products of powers of 2 and 5 (f for exponents of five, t for exponents of two):

    B = F′ × 5^f_B × 2^t_B,   S = 5^f_S × 2^t_S,   M = 5^f_M × 2^t_M

where the exponents are defined as follows. The exponents of five are f_B = max(0, −K),
f_S = max(0, K) and f_M = f_B. The ratios above fix the exponents of two up to a common additive
constant:

    t_B − t_S = E − (N − 1) − K
    t_M − t_S = E − P − K,  less one more when N = 1

and the constant is chosen so that the smallest of t_B, t_S, t_M is exactly zero (so all three
are non-negative).

Consequences worth knowing: B/M = 2F for N > 1 and 4F for N = 1 when v is normal, so B ≥ 2^53.

### 5.3 Arithmetic path: 64-bit word path or big-number path

Let L(i) = ⌈log2(5^i)⌉ (so L(0) = 0, L(1) = 3, L(2) = 5, L(3) = 7, …; for i ≥ 1 it is the bit length
of 5^i). Compute

    λ_B   = N + t_B + L(f_B)
    λ_10S = t_S + 1 + L(f_S + 1)

(these bound the bit lengths of B and of 10·S). If λ_B < 64 and λ_10S < 64, the **word
path** is used; otherwise the **big-number path**. The paths run the same digit loop but differ in
one comparison (section 6.2) and, on the word path, in 64-bit overflow (section 6.3).

Because λ_B ≥ 54 for every double, the word path always works with 64-bit two's-complement
integers (JDK has a narrower 32-bit variant that only `float` values can reach).

Rough guide (sampled): non-integral values from about 10^−3 up to about 10^26 take the word path;
values below about 10^−3 (including all subnormals) and above about 10^26 take the big-number path.
The edges depend on the significand. Always compute the condition; do not rely on the guide.

## 6. Digit generation

### 6.1 The step

All quantities are exact integers. Keep a running remainder r (initially B) and bound m
(initially M). One **step** does:

- q = ⌊r / S⌋ (always 0…9);
- r ← 10 × (r mod S);
- m ← 10 × m;
- **low** := r < m;
- **high** := r + m > 10·S on the word path, r + m ≥ 10·S on the big-number path (6.2).

In words: after emitting q, "low" means the digits so far (truncated) are within the error bound
below the value, and "high" means the digits so far with the last digit increased by one are within
the error bound above the value.

### 6.2 Stopping comparisons per path

- low is always strict (r < m) on both paths.
- high is **strict** (r + m > 10S) on the word path and **non-strict** (r + m ≥ 10S) on the
  big-number path. When r + m = 10S exactly, the word path continues (or, at the end, does not
  round up) while the big-number path stops and rounds up. This is the `bigties` fixture category
  (section 8).

### 6.3 64-bit overflow on the word path

On the word path r, S, 10S, m and r + m are held as signed 64-bit integers. r is always below 10S
< 2^63 and never overflows, but m (after a multiplication by ten) and the sum r + m can reach 2^63:

- **Sum overflow**: if the true value of r + m is ≥ 2^63, it wraps to a negative number, and the
  high comparison is therefore **false**, although mathematically r + m > 10S. In every observed
  case low is true at that point, so the digit loop stops and the last digit is **not** rounded up
  (where exact arithmetic would compare 2r with 10S and might round up).
- **Bound overflow** (from the second step on): the stored m is the true 10 × m reduced modulo
  2^64 into the signed range. If that stored value is zero or negative, the step is treated as both
  low and high (which is what exact arithmetic gives, since then m > 10S > r). If it is positive,
  the comparisons use the reduced value (not observed for doubles; listed for completeness).
- The tie comparison of section 7.1 (2r against 10S) is unaffected: the difference 2r − 10S lies
  within the signed 64-bit range even if 2r alone does not.
- On the big-number path all arithmetic is exact.

The sum overflow is real and visible. Black-box example: 4539537801191dfd (≈ 3.0617e25, word path,
10S ≈ 0.32 · 2^63, M = 64): at the seventeenth digit r ≈ 0.319 · 2^63 and m ≈ 0.694 · 2^63, the
true sum ≈ 1.013 · 2^63 overflows, high is false, low is true, and JDK 17 prints
`3.0617315596860195E25` where exact arithmetic would round to `…196E25`. Likewise 4534ad502dd8e5e4
→ `2.4996964836998022E25`. Such values (word path with 10S near 2^63; observed for integers of
about 2 × 10^25 to 4 × 10^25, E = 84) occur at a rate of roughly one in 100 000 random bit
patterns. The `raw` digest (1 000 000 values) contains 11 of them and fails without this rule; for
example raw value number 83 102 (counting from 0), c532b0782541cb93, prints
`-2.2594017547987912E25` (exact arithmetic: `…913E25`), and number 86 626, 453fc8b0615f7628, prints
`3.8424427348041064E25` (exact: `…065E25`). The bound overflow, by contrast, always lands on a
non-positive stored value in practice and then agrees with exact arithmetic.

### 6.4 The digit loop

1. **First step, with exponent correction.** Do one step, giving q, low, high.
   - If q = 0 and high is false: the estimate K was one too high. Discard this 0 (emit nothing) and
     decrease K by one.
   - Otherwise emit q as the first digit — **even if q = 0** (this happens only when K was one too
     high and the value lies within the error bound below 10^K; see section 7.2).
2. **Forced second digit.** For `Double.toString`, if the (possibly corrected) K satisfies
   K < −3 or K ≥ 8, set low and high to false regardless of their values. (For the formatter,
   `formatter.md`, low and high are reset to false here unconditionally.) This guarantees at least
   two significant digits for values that print in scientific notation, which is why JDK 17 prints
   `4.9E-324` rather than `5.0E-324`, and `1.0E-5` from the digits `10`.

   Note the asymmetry with the layout: values with K = 7 (|v| in [10^7, 10^8)) print in scientific
   notation but are not forced. (Integers there use the integer procedure, and non-integers there
   always need many digits, so this has no visible effect.)
3. **Loop.** While both low and high are false, do another step and emit its q.
4. **Exponent.** X = K + 1, using the corrected K.

### 6.5 Note on what this produces

This is Steele & White / dtoa-style free-format generation with a *symmetric* error bound μ, a
strict or non-strict high test depending on the path, and no final check that the result is the
shortest or the closest. Consequently JDK 17 sometimes prints more digits than necessary (e.g.
1e23 → `9.999999999999999E22`; see the examples), and the last digit can differ from the correctly
rounded one.

## 7. Final rounding of the last digit

### 7.1 Rule

After the loop, with the final r, low and high:

- high and not low → round up;
- high and low → compare 2r with 10S: greater → round up; equal → round up exactly when the last
  digit is odd; less → keep;
- not high (whether or not low) → keep.

**Round up** means: add one to the last digit; a digit 9 becomes 0 and carries into the digit
before it. If every digit is 9, the digit string becomes `1` followed by n − 1 zeros (the length
stays n) and X increases by one. Examples: `09` (section 7.2) → `10` with X unchanged; a full carry
`99` → `10` with X + 1.

### 7.2 Leading zero kept by the first step

If the first step finds q = 0 with high true, the 0 is kept as the first digit and K is not
decreased. This requires K one too high and |v| + μ > 10^K (word path) or ≥ 10^K (big-number path),
i.e. |v| is the largest double below 10^K and within the error bound of it. The following
digit(s) are then 9s and the final round-up carries into the leading 0, producing `1` followed by
zeros, X one larger. A check of the doubles within three ulps of every power of ten (both the
`Double.toString` and the formatter variant of the generator) found no case where the final
digits still start with 0; the result always prints as if the digit string were `1`.

Fixture example (`specials`): 0000000000000002 (2 × 2^−1074 ≈ 9.88e−324, a power-of-two
subnormal, so μ is a quarter unit): K = −323 (one too high); first step q = 0 but
B + M ≥ S, so `0` is kept; K < −3 forces a second step, q = 9, both low and high, 2r > 10S → round
up: `09` → `10`, X = −322 → `1.0E-323`. With the correct exponent the result would have been
`9.9E-324`. Likewise 0000000000000014 → `1.0E-322` and 00000000000007e8 → `1.0E-320`.

### 7.3 Summary of where non-shortest or unusual output comes from

1. the integer procedure for integers in [10^16, 2^63) (section 4.1);
2. forced second digit for K < −3 or K ≥ 8 (e.g. `4.9E-324`);
3. the strict high test on the word path when r + m = 10S exactly (e.g. 1e23 below);
4. the non-strict high test on the big-number path when r + m = 10S exactly (`bigties`);
5. symmetric error bound halved for power-of-two significands;
6. 64-bit sum overflow on the word path (section 6.3);
7. kept leading zero (section 7.2).

## 8. Worked examples (fixture hex → output)

- 3fb999999999999a (0.1): P = 53, E = −4, N = 52, T = 55, K = −1. f_B = 1, t_B = 2, f_S = 0, t_S = 56,
  f_M = 1, t_M = 0; λ_B = 57, λ_10S = 60 → word path. First step q = 1, then low (r < m) →
  digits `1`, X = 0 → `0.1`.
- 0000000000000001 (min subnormal): P = 1, F = 2^52, E = −1074, N = 1, T = 1074, K = −324;
  f_B = f_M = 324, t_B − t_S = −750 and t_M − t_S = −752 (μ halved), hence t_B = 2, t_S = 752,
  t_M = 0. Big-number path. First step q = 4 with low and high both true, but K < −3 forces a
  second step: q = 9, low and high, 2r < 10S → keep → digits `49`, X = −323 → `4.9E-324`.
- 44b52d02c7e14af6 (1e23 = 99999999999999991611392): E = 76, N = 52, T = 0, K = 23 (one too high);
  t_B = 2, f_S = 23, t_S = 0, t_M = 0; λ_B = 55, λ_10S = 57 → word path. |v| + μ is exactly
  10^23, so in the first step q = 0 and r + m = 10S: strict → high false → the 0 is discarded and
  K = 22. Sixteen 9s follow; the last step has r + m = 10S again (not high) and low → keep →
  `9.999999999999999E22`. (On the big-number path this would have been `1.0E23`.)
- `bigties`, 456000000061f086 (≈ 1.5474e26): E = 87, N = 52, T = 0, K = 26, t_B = 10, f_S = 26,
  t_S = 0, t_M = 8; λ_B = 63 but λ_10S = 82 → big-number path. Digits 1,5,4,7,4,2,5,0,5,1,3,1,2,1,2
  are generated with neither test true; the sixteenth step gives q = 7 with r + m = 10S exactly
  and low false. Non-strict → high → round up 7 → 8: `1.547425051312128E26` (the word-path rule
  would continue to `1.5474250513121278E26`). The other `bigties` values behave the same way:
  4560000006340e40 → `1.54742508486656E26`, 4560000031dbed33 → `1.5474253365248E26`,
  456000010c2347f2 → `1.547426594816E26`, 45600003e3bbcbc4 → `1.54743078912E26`,
  4560001934b3a86b → `1.5474622464E26`, 45600060429887ed → `1.547567104E26`, 45600326cd894301 →
  `1.54861568E26`, 4560069efb362cda → `1.5499264E26`, 456017f7df96be17 → `1.55648E26`,
  47b52d02c7e14af6 → `2.81474976710656E37`, 47bda56a4b0835bf → `3.940649673949184E37`,
  c56000000061f086 → `-1.547425051312128E26`.
- 0000000000000002 → `1.0E-323` (section 7.2).
- 7fefffffffffffff (`Double.MAX_VALUE`) → `1.7976931348623157E308`; 000fffffffffffff (largest
  subnormal) → `2.225073858507201E-308`; 0010000000000000 (`Double.MIN_NORMAL`) →
  `2.2250738585072014E-308`.
- 4376345785d8a001 → `1.00000000000000016E17` (integer procedure, section 4.1).

## 9. Checklist for an implementation

- Use arbitrary-precision integers for the big-number path (B, S, M up to about 2^1100 · 5^340).
- On the word path apply section 6.3: wrapping 64-bit arithmetic is right for r + m, but a
  non-positive stored m after m × 10 must be treated as both low and high; plain wrapping there
  is not equivalent (it makes both comparisons false). Black-box JDK 17 evidence: 3f60000000000001
  prints `0.0019531250000000004` and 3f6fffffffffffff prints `0.0039062499999999996`, whereas
  plain wrapping of m gives `0.00195312500000000043368` and `0.0039062499999999995663191`.
- Reproduce K bit-for-bit with double arithmetic (section 5.1).
- Keep digits exactly as generated (a kept leading zero, trailing zeros after a full carry).
- The same digits (with the section 6.4 step 2 difference) feed `formatter.md`.
