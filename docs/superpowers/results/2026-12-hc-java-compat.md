# Results: HaplotypeCaller plans 1 and 1b (Java compatibility layer, licence clean-up)

## Delivered

Plan 1 added `crates/rgatk-java` modules reproducing, bit for bit, the Java behaviour GATK 4.6.2.0
HaplotypeCaller output depends on: `jmath` (fdlibm-exact `log10`/`pow`/`exp`/`log`/`log1p`, Java
`Math.max`/`min` semantics), `random` (`java.util.Random`), `hash_order` and `hash_set_order`
(`HashMap`/`HashSet` iteration order), `jformat` (`Double.toString`, `String.format` `%.Nf`), and
`commons_math` (FastMath, Gamma, Erf, CombinatoricsUtils, Hypergeometric and Normal distributions
from Apache Commons Math 3.5).

Plan 1b relicensed rgatk to GPL-3.0-or-later and replaced every part that had been derived from
OpenJDK source (GPLv2-only, incompatible with GPLv3).

## Verification

- `cargo test --workspace`: 353 passed, 2 ignored.
- `cargo test -p rgatk-java --release`: 54 passed.
- The 13 fixture files under `crates/rgatk-java/tests/data/hc/` reproduce byte-identically from
  `scripts/oracle/java-fixtures-hc.jsh` run against the GATK 4.6.2.0 oracle jar.

## Clean-room method

Implementations were written from permissively licensed sources (netlib fdlibm 5.3, Apache Commons
Math 3.5, htsjdk/Picard MIT), the Java SE API specification, black-box fixtures dumped from the
JVM, and prose behaviour specifications (`docs/superpowers/research/2026-12-05-java-behaviour-specs/`)
written by a separate agent. Implementing agents never read OpenJDK source or the replaced Rust
code. `NOTICE` records the third-party licences; Commons Math files carry Apache-2.0 headers.

## History note

Phase 1's `crates/rgatk-java/src/hash_set_order.rs` was published on main earlier under the
Apache-2.0 label. It was OpenJDK-derived and has been replaced by a clean implementation. Git
history on main was not rewritten.
