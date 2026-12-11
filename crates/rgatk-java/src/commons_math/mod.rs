// Ported from Apache Commons Math 3.5 (`FastMath`, `FastMathLiteralArrays`, `Gamma`,
// `ContinuedFraction`, `Precision`, `Erf`, `CombinatoricsUtils`, `ArithmeticUtils`,
// `HypergeometricDistribution`, `SaddlePointExpansion` and `NormalDistribution`, all `.java`),
// Copyright 2001-2015 The Apache Software Foundation, licensed under the Apache License 2.0
// (see LICENSE-APACHE-2.0 and NOTICE). Changes: translated to Rust by rgatk contributors, 2026.
//! Bit-exact ports of the Apache Commons Math 3.5 routines GATK 4.6.2.0's HaplotypeCaller path
//! reaches (3.5 is the version bundled in the GATK jar): `FastMath` (with its tables), `Gamma`,
//! `Erf`, `CombinatoricsUtils`, `HypergeometricDistribution.logProbability` and
//! `NormalDistribution`'s CDF and inverse CDF. Sources: `reference/commons-math3/src/` (3.5).
//!
//! The ported paths call `Math`/`StrictMath` only for IEEE-exact operations (`Math.sqrt` behind
//! `FastMath.sqrt`, `int` `Math.min`/`Math.abs` in `gcdPositive`), so none needs
//! [`crate::jmath`]; every transcendental goes through `FastMath`. Java exceptions are
//! `panic!`s whose message starts with the Java exception's simple class name
//! (`NotPositiveException: ...`); GATK never reaches them on valid input.

pub mod combinatorics;
pub mod distribution;
pub mod erf;
pub mod fast_math;
mod fast_math_literal_arrays;
pub mod gamma;
pub mod precision;
