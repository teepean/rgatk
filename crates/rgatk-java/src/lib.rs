//! rgatk-java: the few Java/htsjdk behaviours that reach GATK output.
//!
//! Many functions here share a name with another (Java or Rust) function that gives different
//! bits. Use this table to pick the right one: the lint in the workspace `clippy.toml` bans the
//! platform `f64` methods that diverge from Java.
//!
//! | Java method | Rust function |
//! |---|---|
//! | `Math.log` / `StrictMath.log` (fdlibm) | [`jmath::log`] |
//! | `Math.log10` / `StrictMath.log10` | [`jmath::log10`] |
//! | `Math.exp` / `StrictMath.exp` | [`jmath::exp`] |
//! | `Math.pow` / `StrictMath.pow` | [`jmath::pow`] |
//! | `Math.log1p` / `StrictMath.log1p` | [`jmath::log1p`] |
//! | `Math.expm1` / `StrictMath.expm1` | [`jmath::expm1`] |
//! | `Math.round(double)` (half up toward +inf) | [`jmath::round`] |
//! | `Math.max(double, double)` / `Math.min(double, double)` (NaN and signed-zero rules) | [`jmath::max`] / [`jmath::min`] |
//! | `FastMath.log` / `exp` / `pow` / `log1p` / `sin` (Commons Math 3.5) | [`commons_math::fast_math::log`] / `exp` / `pow` / `log1p` / `sin` |
//! | `FastMath.sqrt` / `abs` / `floor` / `ceil` / `rint` / `round` | [`commons_math::fast_math::sqrt`] / `abs` / `floor` / `ceil` / `rint` / `round` |
//! | `Gamma.logGamma` / `gamma` / `digamma` / `regularizedGammaP` / `regularizedGammaQ` | [`commons_math::gamma::log_gamma`] / `gamma` / `digamma` / `regularized_gamma_p` / `regularized_gamma_q` |
//! | `Precision.equals(double, double)` (1 ulp) / `equals(x, y, int maxUlps)` / `equals(x, y, double eps)` | [`commons_math::precision::equals`] / `equals_ulps` / `equals_eps` |
//! | `Erf.erf` / `erfc` / `erfInv` | [`commons_math::erf::erf`] / `erfc` / `erf_inv` |
//! | `CombinatoricsUtils.binomialCoefficient` / `binomialCoefficientDouble` / `binomialCoefficientLog` / `factorialLog` | [`commons_math::combinatorics::binomial_coefficient`] / `binomial_coefficient_double` / `binomial_coefficient_log` / `factorial_log` |
//! | `new HypergeometricDistribution(N, K, n).logProbability(x)` | [`commons_math::distribution::HypergeometricDistribution`]`::new` / `log_probability` |
//! | `new NormalDistribution(mean, sd)` `.cumulativeProbability` / `.inverseCumulativeProbability` | [`commons_math::distribution::NormalDistribution`]`::new` / `cumulative_probability` / `inverse_cumulative_probability` |
//! | `new Random(seed)`, `nextInt()`, `nextInt(bound)`, `nextLong()`, `nextBoolean()`, `nextDouble()`, `nextGaussian()` | [`random::JavaRandom`]`::new` / `next_int` / `next_int_bounded` / `next_long` / `next_boolean` / `next_double` / `next_gaussian` |
//! | `HashMap` / `HashSet` iteration order (keys by Java hash code) | [`hash_order::JavaHashOrder`], [`hash_set_iteration_order`] |
//! | `new PriorityQueue<>(cmp)` `add` / `addAll` / `poll` / `peek` / `remove(Object)` / iteration order | [`priority_queue::JavaPriorityQueue`]`::new` / `add` / `add_all` / `poll` / `peek` / `remove_first` / `iter` |
//! | `Stream.max(cmp)` / `Collections.max` (first of equal maxima) | [`priority_queue::stream_max_by`] |
//! | `Stream.min(cmp)` / `Collections.min` (first of equal minima) | [`priority_queue::stream_min_by`] |
//! | `Double.compare(a, b)` | [`jcompare::double_compare`] |
//! | `Double.parseDouble` / `Integer.parseInt` / `Long.parseLong` (no hexadecimal floats) | [`jparse::parse_double`] / [`jparse::parse_int`] / [`jparse::parse_long`] |
//! | `String.hashCode` | [`string_hash_code`] |
//! | `Arrays.hashCode(byte[])` | [`arrays_hash_code_bytes`] |
//! | `Integer.hashCode` / `Long.hashCode` / `Double.hashCode` | [`int_hash_code`] / [`long_hash_code`] / [`double_hash_code`] |
//! | `String.compareTo` | [`java_utf16_cmp`] |
//! | `Double.toString(double)` | [`jformat::double_to_string`] |
//! | `String.format("%.Nf", v)` (Locale.US) | [`jformat::format_fixed`]`(v, N)` |
//! | `String.format("%.Ne", v)` (Locale.US) | [`jformat::format_sci`]`(v, N)` |
//! | htsjdk `VCFEncoder.formatVCFDouble` | [`jformat::vcf_format_double`] |
//! | htsjdk `VCFEncoder.formatQualValue` | [`jformat::vcf_format_qual`] |
//! | htsjdk `FormatUtil.format(double)` / `format(long)` (metrics) | [`format_metric_double`] / [`format_metric_long`] |

mod base36;
pub mod commons_math;
mod decimal_format;
mod hash;
pub mod hash_order;
mod hash_set_order;
pub mod jcompare;
pub mod jformat;
pub mod jmath;
pub mod jparse;
pub mod priority_queue;
pub mod random;

pub use base36::positive_four_digit_base36;
pub use decimal_format::{format_metric_double, format_metric_long};
pub use hash::{
    arrays_hash_code_bytes, double_hash_code, int_hash_code, java_utf16_cmp, long_hash_code,
    string_hash_code,
};
pub use hash_set_order::hash_set_iteration_order;
