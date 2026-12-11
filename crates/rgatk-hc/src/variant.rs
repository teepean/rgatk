// Ported from htsjdk 4.2.0 Allele.java, SimpleAllele.java, VariantContext.java and Genotype.java (Copyright The Broad Institute; MIT License). Changes: translated to Rust by rgatk contributors, 2026.
//! The variant records of normal-mode HaplotypeCaller: htsjdk's `Allele` (with the `*` spanning
//! deletion as a non-symbolic alternate allele), a `VariantContext` holding only what a
//! one-sample normal-mode record needs (contig index, start/end, alleles, QUAL, FILTER, INFO and
//! one genotype), and its `Genotype` (GT as allele indexes, PL, AD, DP, GQ).
//!
//! INFO values are an [`InfoValue`] per key in a `BTreeMap` (htsjdk keeps attributes in a
//! `TreeMap` once a record is built by the annotation engine; keys are ASCII, so `String` order is
//! Java's `String.compareTo` order). Values GATK formats itself (`String.format`, `%.2f` …) are
//! stored already formatted as [`InfoValue::Str`]/[`InfoValue::StrList`]; values htsjdk's VCF
//! encoder formats (integers, Java `Double`s through `formatVCFDouble`) are stored typed and
//! formatted by the writer.

use std::cmp::Ordering;
use std::collections::BTreeMap;
use std::fmt;

use crate::error::HcError;
use crate::likelihoods::ReferenceFlag;

fn err(msg: impl Into<String>) -> HcError {
    HcError::Variant(msg.into())
}

/// `GATKVCFConstants.SPANNING_DELETION_SYMBOLIC_ALLELE_DEPRECATED`.
pub const SPAN_DEL_SYMBOLIC_DEPRECATED: &[u8] = b"<*:DEL>";

/// `Allele.SPAN_DEL_STRING`.
pub const SPAN_DEL_STRING: &[u8] = b"*";
/// `Allele.NON_REF_STRING`: the symbolic `<NON_REF>` allele of reference-confidence output.
pub const NON_REF_STRING: &[u8] = b"<NON_REF>";

/// htsjdk `Allele` (`SimpleAllele`): the bases (upper-cased unless symbolic) and the reference
/// flag. No-call alleles are not modelled (a genotype's no-call is `None` in
/// [`Genotype::alleles`]). Equality and hashing are `equals` / `hashCode`: the bases and the
/// reference flag.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub struct Allele {
    pub bases: Vec<u8>,
    pub is_ref: bool,
}

/// `Allele.wouldBeSymbolicAllele`: longer than one base and `<…`, `…>`, a breakpoint
/// (`[`/`]` with a mate position) or a single breakend (`.` at either end).
fn would_be_symbolic(bases: &[u8]) -> bool {
    if bases.len() <= 1 {
        return false;
    }
    let (first, last) = (bases[0], bases[bases.len() - 1]);
    first == b'<'
        || last == b'>'
        || bases.contains(&b'[')
        || bases.contains(&b']')
        || first == b'.'
        || last == b'.'
}

impl Allele {
    /// `Allele.create(bases, isRef)`: `*` is the spanning deletion (never the reference); a
    /// symbolic allele keeps its text (never the reference); other bases are upper-cased and must
    /// be `ACGTN`. An empty allele, a no-call (`.`) and any other base are errors.
    pub fn create(bases: &[u8], is_ref: bool) -> Result<Allele, HcError> {
        if bases.is_empty() {
            return Err(err("Null alleles are not supported"));
        }
        if bases == b"." {
            return Err(err("no-call alleles are not modelled as alleles"));
        }
        if bases == SPAN_DEL_STRING {
            if is_ref {
                return Err(err(
                    "Cannot tag a spanning deletions allele as the reference allele",
                ));
            }
            return Ok(Allele::span_del());
        }
        if would_be_symbolic(bases) {
            if is_ref {
                return Err(err("Cannot tag a symbolic allele as the reference allele"));
            }
            return Ok(Allele {
                bases: bases.to_vec(),
                is_ref,
            });
        }
        let up = bases.to_ascii_uppercase();
        if let Some(&b) = up
            .iter()
            .find(|b| !matches!(b, b'A' | b'C' | b'G' | b'T' | b'N'))
        {
            return Err(if up.len() == 1 {
                err(format!("Illegal base [{}] seen in the allele", b as char))
            } else {
                err(format!(
                    "Unexpected base in allele bases '{}'",
                    String::from_utf8_lossy(&up)
                ))
            });
        }
        Ok(Allele { bases: up, is_ref })
    }

    /// `Allele.SPAN_DEL`.
    pub fn span_del() -> Allele {
        Allele {
            bases: SPAN_DEL_STRING.to_vec(),
            is_ref: false,
        }
    }

    /// `Allele.NON_REF_ALLELE`: the symbolic `<NON_REF>` alternate allele.
    pub fn non_ref() -> Allele {
        Allele {
            bases: NON_REF_STRING.to_vec(),
            is_ref: false,
        }
    }

    /// `equals(Allele.NON_REF_ALLELE)`.
    pub fn is_non_ref(&self) -> bool {
        !self.is_ref && self.bases == NON_REF_STRING
    }

    /// `isReference()`.
    pub fn is_reference(&self) -> bool {
        self.is_ref
    }

    /// `isNonReference()`.
    pub fn is_non_reference(&self) -> bool {
        !self.is_ref
    }

    /// `isSymbolic()`.
    pub fn is_symbolic(&self) -> bool {
        would_be_symbolic(&self.bases)
    }

    /// `equals(Allele.SPAN_DEL)`.
    pub fn is_span_del(&self) -> bool {
        !self.is_ref && self.bases == SPAN_DEL_STRING
    }

    /// `GATKVCFConstants.isSpanningDeletion`: `*` or the deprecated symbolic `<*:DEL>`.
    pub fn is_spanning_deletion(&self) -> bool {
        self.is_span_del() || (!self.is_ref && self.bases == SPAN_DEL_SYMBOLIC_DEPRECATED)
    }

    /// `length()`: 0 for a symbolic allele, else the number of bases.
    pub fn length(&self) -> usize {
        if self.is_symbolic() {
            0
        } else {
            self.bases.len()
        }
    }

    /// `Allele.extend(left, right)`: the bases followed by `right`, same reference flag; a
    /// symbolic allele cannot be extended.
    pub fn extend(&self, right: &[u8]) -> Result<Allele, HcError> {
        if self.is_symbolic() {
            return Err(err("Cannot extend a symbolic allele"));
        }
        let mut b = self.bases.clone();
        b.extend_from_slice(right);
        Allele::create(&b, self.is_ref)
    }

    /// `equals(other, true)`: the bases only.
    pub fn equals_ignore_ref_state(&self, other: &Allele) -> bool {
        self.bases == other.bases
    }

    /// `hashCode()`: `Arrays.hashCode(bases) * 31 + Boolean.hashCode(isRef)`.
    pub fn java_hash_code(&self) -> i32 {
        let h = self.bases.iter().fold(1i32, |h, &b| {
            h.wrapping_mul(31).wrapping_add(b as i8 as i32)
        });
        h.wrapping_mul(31)
            .wrapping_add(if self.is_ref { 1231 } else { 1237 })
    }

    /// `compareTo`: the reference before a non-reference allele, then the bases as signed bytes,
    /// then the length.
    pub fn compare_to(&self, other: &Allele) -> Ordering {
        match (self.is_ref, other.is_ref) {
            (true, false) => return Ordering::Less,
            (false, true) => return Ordering::Greater,
            _ => {}
        }
        for (&x, &y) in self.bases.iter().zip(&other.bases) {
            let c = (x as i8).cmp(&(y as i8));
            if c != Ordering::Equal {
                return c;
            }
        }
        self.bases.len().cmp(&other.bases.len())
    }

    /// `getDisplayString()`: the bases as text.
    pub fn display_string(&self) -> String {
        String::from_utf8_lossy(&self.bases).into_owned()
    }
}

/// `toString()`: the display string, with `*` appended for the reference.
impl fmt::Display for Allele {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "{}{}",
            self.display_string(),
            if self.is_ref { "*" } else { "" }
        )
    }
}

impl ReferenceFlag for Allele {
    fn is_reference(&self) -> bool {
        self.is_ref
    }
}

/// One INFO value (see the module documentation for which form to use).
#[derive(Clone, Debug, PartialEq)]
pub enum InfoValue {
    Int(i32),
    IntList(Vec<i32>),
    /// Already formatted as GATK formats it.
    Str(String),
    StrList(Vec<String>),
    Flag,
    /// A Java `double` the VCF writer formats (`VCFEncoder.formatVCFDouble`).
    Double(f64),
    DoubleList(Vec<f64>),
}

/// The record's one genotype. `alleles` are indexes into the record's alleles, `None` a no-call
/// (`.`); `phased` (GT written with `|`) and the phasing attributes are set only by physical
/// phasing ([`crate::phasing`], GVCF mode at ploidy 2). `min_dp` is the GVCF block's `MIN_DP`
/// FORMAT attribute (`HomRefBlock.createHomRefGenotype`).
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Genotype {
    pub alleles: Vec<Option<usize>>,
    pub pl: Option<Vec<i32>>,
    pub ad: Option<Vec<i32>>,
    pub dp: Option<i32>,
    pub gq: Option<i32>,
    pub min_dp: Option<i32>,
    /// `StrandBiasBySample`'s FORMAT `SB` (GVCF mode): the strand table flattened
    /// `[0][0], [0][1], [1][0], [1][1]`.
    pub sb: Option<Vec<i32>>,
    /// `Genotype.isPhased()`.
    pub phased: bool,
    /// Physical phasing's FORMAT `PGT` (`"0|1"` or `"1|0"`).
    pub pgt: Option<String>,
    /// Physical phasing's FORMAT `PID` (`<start>_<REF>_<ALT0>` of the group's first call).
    pub pid: Option<String>,
    /// FORMAT `PS`, the phase set: the start of the group's first call.
    pub ps: Option<i32>,
}

impl Genotype {
    /// `new GenotypeBuilder(sample).alleles(noCallAlleles(ploidy)).PL(pl)`.
    pub fn no_call(ploidy: usize, pl: Option<Vec<i32>>) -> Genotype {
        Genotype {
            alleles: vec![None; ploidy],
            pl,
            ad: None,
            dp: None,
            gq: None,
            ..Default::default()
        }
    }
}

/// htsjdk `VariantContext` restricted to a one-sample normal-mode HaplotypeCaller record.
///
/// `start`/`end` are 1-based inclusive; `alleles[0]` is the reference. `filters` is htsjdk's
/// filter state: `None` = filters not applied (`.`, what HaplotypeCaller writes), `Some(empty)` =
/// `PASS`, otherwise the failed filters. `qual` is `None` for a missing QUAL
/// (`NO_LOG10_PERROR`), else the phred-scaled value.
#[derive(Clone, Debug, PartialEq)]
pub struct VariantContext {
    pub contig: usize,
    pub start: i32,
    pub end: i32,
    pub alleles: Vec<Allele>,
    pub genotype: Option<Genotype>,
    pub info: BTreeMap<String, InfoValue>,
    pub qual: Option<f64>,
    pub filters: Option<Vec<String>>,
}

impl AsRef<VariantContext> for VariantContext {
    fn as_ref(&self) -> &VariantContext {
        self
    }
}

impl VariantContext {
    /// `new VariantContextBuilder(…).loc(contig, start, end).alleles(alleles).make()` with no
    /// genotypes, attributes, QUAL or filters: `makeAlleles` (the reference moved to the front,
    /// a duplicate allele — ignoring the reference flag — or more or less than one reference is
    /// an error) and `validateStop` (without symbolic alleles the span must be the reference
    /// length).
    pub fn new(
        contig: usize,
        start: i32,
        end: i32,
        alleles: Vec<Allele>,
    ) -> Result<VariantContext, HcError> {
        let alleles = make_alleles(alleles)?;
        let vc = VariantContext {
            contig,
            start,
            end,
            alleles,
            genotype: None,
            info: BTreeMap::new(),
            qual: None,
            filters: None,
        };
        vc.validate_stop()?;
        Ok(vc)
    }

    /// `getReference()`.
    pub fn reference(&self) -> &Allele {
        &self.alleles[0]
    }

    /// `getAlternateAlleles()`.
    pub fn alternate_alleles(&self) -> &[Allele] {
        &self.alleles[1..]
    }

    /// `hasSymbolicAlleles()`.
    pub fn has_symbolic_alleles(&self) -> bool {
        self.alleles.iter().any(Allele::is_symbolic)
    }

    /// `validateStop` (records without an `END` attribute).
    fn validate_stop(&self) -> Result<(), HcError> {
        let length = i64::from(self.end) - i64::from(self.start) + 1;
        if !self.has_symbolic_alleles() && length != self.reference().length() as i64 {
            return Err(err(format!(
                "BUG: GenomeLoc {}:{}-{} has a size == {length} but the variation reference allele has length {}",
                self.contig,
                self.start,
                self.end,
                self.reference().length()
            )));
        }
        Ok(())
    }
}

/// `VariantContext.makeAlleles`.
fn make_alleles(alleles: Vec<Allele>) -> Result<Vec<Allele>, HcError> {
    let mut list: Vec<Allele> = Vec::with_capacity(alleles.len());
    let mut saw_ref = false;
    for a in alleles {
        if list.iter().any(|b| a.equals_ignore_ref_state(b)) {
            return Err(err(format!(
                "Duplicate allele added to VariantContext: {a}"
            )));
        }
        if a.is_ref {
            if saw_ref {
                return Err(err(
                    "Alleles for a VariantContext must contain at most one reference allele",
                ));
            }
            list.insert(0, a);
            saw_ref = true;
        } else {
            list.push(a);
        }
    }
    if list.is_empty() {
        return Err(err(
            "Cannot create a VariantContext with an empty allele list",
        ));
    }
    if !list[0].is_ref {
        return Err(err(
            "Alleles for a VariantContext must contain at least one reference allele",
        ));
    }
    Ok(list)
}
