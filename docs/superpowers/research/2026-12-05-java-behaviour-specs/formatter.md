# Behaviour specification: `String.format(Locale.US, "%.Nf" / "%.Ne", double)` in JDK 17, and htsjdk's VCF number formatting

Status: clean-room behaviour specification for rgatk (GPL-3.0-or-later). It describes, as rules,
the strings JDK 17's `java.util.Formatter` produces for a `double` argument with the conversions
`%.Nf` (decimal) and `%.Ne` (scientific), with `Locale.US`, no width and no flags; and the two htsjdk
4.2.0 helpers built on them. No JDK source code is reproduced. The htsjdk helpers are MIT-licensed
and are quoted in section 6.

Read `double-to-string.md` (same directory) first: the formatter starts from the digit string
produced by that generator.

Fixtures: `crates/rgatk-java/tests/data/hc/jformat_values.tsv`, columns 3 (`%.2f`), 4 (`%.3f`),
5 (`%.3e`), 6 (htsjdk `formatVCFDouble`), 7 (htsjdk `formatQualValue`); digests in
`jformat_digests.tsv` cover all seven columns. The `ties` digest category is designed for this
document: values k/1000 + 0.0005 and k/100 + 0.005 (k < 100001) and their neighbours one ulp up and
down, i.e. values at or next to a decimal half-way point for 2 and 3 fraction digits.

## 1. Sign, NaN and infinity

- NaN (any sign bit, any payload): the whole result is `NaN`.
- Otherwise the value is **negative** if it is less than zero **or is −0.0** (the result of
  comparing with `Double.compare`, under which −0.0 < 0.0). A negative value gets a leading `-`;
  nothing is printed for non-negative values (no `+`, no space).
- ±∞: `Infinity` / `-Infinity` (for both `%f` and `%e`).
- The rest of the procedure works on |v|.

## 2. Starting digits

For finite |v|, obtain digits d1…dn and exponent X (|v| ≈ 0.d1…dn × 10^X) with the generator of
`double-to-string.md` (sections 4–7), with one change: in step 2 of section 6.4 ("forced second
digit"), the low and high flags are reset to false **always**, not only when K < −3 or K ≥ 8. So
the formatter's generator never stops after the first digit (except via the integer procedure of
section 4.1 there, which is unaffected). In practice the resulting digits equal those of
`Double.toString` up to trailing zeros (no difference was found in about 400 000 sampled values and
all fixtures), but the rule above is the definition.

For zero (either sign) the digits are `0` and X = 0.

Important consequence: the formatter rounds the **decimal digits of the shortest-style
representation**, not the exact binary value. 1.005 is stored as 1.00499999999999989…, but its
digits are `1005`, so `%.2f` gives `1.01`.

## 3. Rounding to a digit position (half up on the digit string)

To keep the first p digits of d1…dn (p an integer, possibly ≤ 0):

- If p ≥ n: nothing changes.
- If p < 0: nothing changes (the value lies entirely below the precision; the layout then prints
  zeros).
- If p = 0: if d1 ≥ 5, the digits become `1` followed by zeros and X increases by one; otherwise all
  digits become 0 (X unchanged).
- If 1 ≤ p < n: look at d(p+1). If it is 5 or more, add one to dp, carrying through 9s towards
  d1; if every one of d1…dp is 9, the digits become `1` followed by zeros and X increases by one.
  In all cases, every digit after position p (in the possibly carried string) becomes 0.

This is **round half up** applied to the decimal digit string (ties go away from zero: 0.125 →
`0.13`, 2.675 → `2.68`), and the digit string length never changes.

## 4. `%.Nf` (N ≥ 1; N = 2 and 3 are fixture-tested)

1. Round at p = X + N (section 3).
2. Let D be the decimal number 0.d1…dn × 10^X after rounding. Print the integer part of D in
   decimal without leading zeros (a single `0` if D < 1), then `.`, then exactly N fraction digits
   of D: its first N digits after the decimal point, padded with zeros on the right. (After step 1
   every non-zero digit lies within those N positions, except when p < 0, where D < 10^(−N−1)
   and all N printed digits are 0.)
3. Prefix `-` per section 1.

Concretely: if X ≥ 1, the integer part is d1…dX (with zeros appended if n < X) and the fraction is
d(X+1)… ; if X ≤ 0, the integer part is `0` and the fraction is −X zeros followed by d1…dn, cut or
padded to N digits. No grouping separators (Locale.US with no `,` flag).

(For N = 0 the result has no decimal point; not used by rgatk.)

## 5. `%.Ne` (N ≥ 1; N = 3 is fixture-tested)

1. Round at p = N + 1 (keep N + 1 significant digits; section 3).
2. Mantissa: d1, `.`, then d2…d(N+1), padding with zeros if n < N + 1.
3. Exponent: `e`, then a sign and the decimal value of X − 1 written with at least two digits:
   `+` followed by X − 1 when X ≥ 1, `-` followed by 1 − X when X ≤ 0; zero-padded to two digits,
   three digits when ≥ 100 (subnormals reach `e-324`, the largest values `e+308`).
4. Zero (±0.0) always has exponent `e+00`: `0.000e+00`, `-0.000e+00`.
5. Prefix `-` per section 1.

## 6. htsjdk 4.2.0 (`htsjdk.variant.vcf.VCFEncoder`, MIT licence, The Broad Institute)

Quoted from htsjdk 4.2.0 `VCFEncoder.java`:

```java
private static final String QUAL_FORMAT_STRING = "%.2f";
private static final String QUAL_FORMAT_EXTENSION_TO_TRIM = ".00";

private static String formatQualValue(final double qual) {
    String s = String.format(Locale.US, QUAL_FORMAT_STRING, qual);
    if (s.endsWith(QUAL_FORMAT_EXTENSION_TO_TRIM)) {
        s = s.substring(0, s.length() - QUAL_FORMAT_EXTENSION_TO_TRIM.length());
    }
    return s;
}

public static String formatVCFDouble(final double d) {
    final String format;
    if (d < 1) {
        if (d < 0.01) {
            if (Math.abs(d) >= 1e-20) {
                format = "%.3e";
            } else {
                // return a zero format
                return "0.00";
            }
        } else {
            format = "%.3f";
        }
    } else {
        format = "%.2f";
    }

    return String.format(Locale.US, format, d);
}
```

Behaviour notes (all comparisons are IEEE: false for NaN):

- `formatVCFDouble`: NaN fails `d < 1` and is formatted with `%.2f` → `NaN`. +∞ → `%.2f` →
  `Infinity`. −∞ and every negative value are `< 0.01`, so they use `%.3e` (e.g. −1.0 →
  `-1.000e+00`) unless |d| < 1e-20, which returns `0.00` **without a sign** (also for −0.0). The
  bound 1e-20 is the double nearest to 10^−20 (3bc79ca10c924223): that value itself uses `%.3e`
  (`1.000e-20`), its predecessor 3bc79ca10c924222 returns `0.00`.
- `formatQualValue`: `%.2f`, then a trailing `.00` is removed: `30.00` → `30`, `-0.00` → `-0`
  (for −0.0 and tiny negatives), `0.10` stays `0.10`, `NaN` and `Infinity` unchanged.

## 7. Worked examples (fixture hex: digits, X → outputs)

| hex | value | digits, X | `%.2f` | `%.3f` | `%.3e` | `formatVCFDouble` | `formatQualValue` |
|---|---|---|---|---|---|---|---|
| 3ff0147ae147ae14 | 1.005 | `1005`, 1 | `1.01` | `1.005` | `1.005e+00` | `1.01` | `1.01` |
| 4023fd70a3d70a3d | 9.995 | `9995`, 1 | `10.00` (p = 3, carry through 9s, X → 2) | `9.995` | `9.995e+00` | `10.00` | `10` |
| 3fefd70a3d70a3d7 | 0.995 | `995`, 0 | `1.00` | `0.995` | `9.950e-01` | `0.995` | `1` |
| 3f747ae147ae147b | 0.005 | `50`, −2 | `0.01` (p = 0, d1 = 5 → `1`, X = −1) | `0.005` | `5.000e-03` | `5.000e-03` | `0.01` |
| 3f40624dd2f1a9fc | 0.0005 | `50`, −3 | `0.00` (p = −1) | `0.001` (p = 0) | `5.000e-04` | `5.000e-04` | `0` |
| 3f1a368d04e0ba6a | 9.9995e-5 | `99995`, −4 | `0.00` | `0.000` | `1.000e-04` (carry, X → −3) | `1.000e-04` | `0` |
| 3f847ad3dbb4c71d | 0.0099999 | `99999`, −2 | `0.01` | `0.010` | `1.000e-02` | `1.000e-02` | `0.01` |
| 3fc0000000000000 | 0.125 | `125`, 0 | `0.13` (half up) | `0.125` | `1.250e-01` | `0.125` | `0.13` |
| 4005666666666666 | 2.675 | `2675`, 1 | `2.68` | `2.675` | `2.675e+00` | `2.68` | `2.68` |
| 3fefffffffffffff | 1 − 2^−53 | `9999999999999999`, 0 | `1.00` | `1.000` | `1.000e+00` | `1.000` | `1` |
| 8000000000000000 | −0.0 | `0`, 0 | `-0.00` | `-0.000` | `-0.000e+00` | `0.00` | `-0` |
| bbc79ca10c924223 | −1e-20 | `10`, −19 | `-0.00` | `-0.000` | `-1.000e-20` | `-1.000e-20` | `-0` |
| 3bc79ca10c924222 | 9.999999999999998e-21 | `9999999999999998`, −20 | `0.00` | `0.000` | `1.000e-20` | `0.00` | `0` |
| c023fd70a3d70a3d | −9.995 | `9995`, 1 | `-10.00` | `-9.995` | `-9.995e+00` | `-9.995e+00` | `-10` |
| 416312d000000000 | 1e7 | `1`, 8 | `10000000.00` | `10000000.000` | `1.000e+07` | `10000000.00` | `10000000` |
| 0000000000000001 | 4.9e-324 | `49`, −323 | `0.00` | `0.000` | `4.900e-324` | `0.00` | `0` |
| 7fefffffffffffff | `Double.MAX_VALUE` | `17976931348623157`, 309 | `17976931348623157` + 292 zeros + `.00` | (same, `.000`) | `1.798e+308` | as `%.2f` | as `%.2f` without `.00` |
| 7ff8000000000000 | NaN | – | `NaN` | `NaN` | `NaN` | `NaN` | `NaN` |
| fff0000000000000 | −∞ | – | `-Infinity` | `-Infinity` | `-Infinity` | `-Infinity` | `-Infinity` |
