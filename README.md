# rgatk

A pure Rust port of GATK 4.6.2.0 / Picard 3.4.0 `MarkDuplicates` in flow mode. It aims to produce the same duplicate flags, record fields and metrics values as GATK, without any Java or C library dependency.

## Tests

    export PATH="$HOME/.cargo/bin:$PATH"
    cargo test --workspace

## Oracle (real GATK, for golden tests)

    scripts/oracle/install.sh            # installs openjdk@17 via Homebrew, downloads GATK 4.6.2.0 into oracle/
    scripts/oracle/gatk --version
    scripts/fetch-reference-sources.sh   # shallow clones Picard 3.4.0 and htsjdk 4.2.0 into reference/

`oracle/` and `reference/` are git-ignored.

## Licence

Apache License 2.0, like GATK (see `LICENSE`; ported Picard/htsjdk notices are in `NOTICE`).
