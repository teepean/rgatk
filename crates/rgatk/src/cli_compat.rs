// Ported from Barclay 5.0.0 Argument.java (suppressFileExpansion) and others (BSD 3-Clause, see
// NOTICE) and GATK 4.6.2.0 GATKReadFilterPluginDescriptor.java, GATKAnnotationPluginDescriptor.java
// (Copyright Broad Institute, Inc.; Apache License 2.0, see LICENSE-APACHE-2.0 and NOTICE).
// Changes: translated to Rust by rgatk contributors, 2026.

//! GATK / Picard command-line compatibility: invocation name, tool split and a normaliser that
//! turns any command line GATK 4.6.2.0 or Picard 3.4.0 accepts into canonical `--LONG value`
//! pairs for clap.
//!
//! References are to `reference/` (scripts/fetch-reference-sources.sh): Barclay 5.0.0 (the version
//! GATK 4.6.2.0's build.gradle pins), Picard 3.4.0. `B/` is
//! `barclay/src/main/java/org/broadinstitute/barclay/argparser/`, `P/` is
//! `picard/src/main/java/picard/cmdline/`. Every rule below was also run through the GATK and
//! Picard oracles (tests/fixtures/cli/spellings.tsv, tests/golden/cli/spellings.exit.tsv).
//!
//! # Which parser
//! GATK's own tools (HaplotypeCaller) always use Barclay's parser
//! (gatk/src/main/java/org/broadinstitute/hellbender/cmdline/CommandLineProgram.java, `parseArgs`;
//! [`normalize_gatk_tool`]). For Picard tools (MarkDuplicates, [`normalize`]),
//! Picard picks the legacy parser iff some argument does not start with `-` and contains `=`,
//! and no argument starts with `-`; a mixed line is Barclay syntax
//! (`P/CommandLineSyntaxTranslater.java:23-40`, `P/CommandLineProgram.java:392-403`). GATK runs
//! Picard tools through the same `instanceMain` (`P/CommandLineProgram.java:184-209`), so both
//! invocations follow this rule.
//!
//! # Barclay (`B/CommandLineArgumentParser.java`, jopt-simple underneath)
//! - Every alias (long or short name) is accepted after `-` or `--`: `--INPUT`, `-INPUT`, `-I`,
//!   `--I`. No abbreviations, no clustering of short names
//!   (`joptsimple/BarclayOptionParser.java:10-30`). Names are case sensitive (`--input` is
//!   unknown).
//! - `--X=v` / `-X=v`: GATK and Picard *reject* every token that starts with `-` and contains `=`
//!   ("Can't parse option name containing an embedded '='", `B/TaggedArgumentParser.java:70-85`,
//!   `:149-159`), and a `:` in such a token is tag syntax, which no MarkDuplicates option accepts
//!   (`B/NamedArgumentDefinition.java:523-543`). rgatk accepts `--X=v` / `-X=v` (split at the
//!   first `=`) as the spec and Phase 1 promise: an extension, since no working GATK command line
//!   contains it. A name with a tag (`-I:tag`) is an unknown option.
//! - A non-boolean option takes the next token as its value whatever it looks like
//!   (`getOptionParser`, `:540-556`, `withRequiredArg`).
//! - Booleans (`:544-546`, `withOptionalArg` + `B/StrictBooleanConverter.java:13-19`): the value
//!   is optional and is `T`, `True`, `F` or `False` in any case. The next token is taken only if
//!   it is one of those; otherwise the flag is `true` and the token is parsed on its own
//!   (`--FLOW_MODE yes` → `yes` is a positional argument → error). A boolean cannot be `null`
//!   (rgatk's `--X=v` extension takes the same four spellings).
//! - `null` (`B/NamedArgumentDefinition.java:27`): for a scalar it sets null (an error for a
//!   primitive type, `:361-365`); for a list it clears the values given before it
//!   (`:306-318`). Picard parses with `APPEND_TO_COLLECTIONS` (`P/CommandLineProgram.java:407-416`),
//!   so list defaults are appended to, never replaced.
//! - A scalar given twice (including a boolean, and including once from an arguments file) is an
//!   error (`:351-354`); a list may repeat.
//! - Positional arguments (any token not starting with `-`, a lone `-`, everything after `--`)
//!   are an error: neither MarkDuplicates nor HaplotypeCaller defines any (`propagateParsedValues`,
//!   `:504-511`).
//! - A list value ending in `.list` or `.args` is replaced by that file's lines, trimmed, without
//!   blank lines and lines starting with `#` (`:53-56`, `expandFromExpansionFile` `:638-655`,
//!   `loadCollectionListFile` `:664-682`), unless the argument sets `suppressFileExpansion`
//!   (`B/Argument.java`; GATK's `-L`/`-XL`, whose `.list` files `IntervalUtils` reads itself).
//! - `--help`/`-h` and `--version` (value-less or a true boolean) win once the line parses
//!   (`parseArguments` `:139-170`, `isSpecialFlagSet` `:561-568`); `--showHidden` only changes
//!   the help text.
//! - `--arguments_file F` (repeatable, `B/SpecialArgumentsCollection.java:24`): each file is read
//!   once (`expandFromArgumentFile` `:526-538`); lines starting with `#` (not trimmed first) and
//!   blank lines are skipped, every other line is split on whitespace with no quoting
//!   (`loadArgumentsFile` `:695-708`, `StringUtils.split`). The files' tokens are put *before* the
//!   whole command line and the line is parsed again (`:159-168`), so nested files come first:
//!   `--COMMENT A --arguments_file f --COMMENT E` with `f` = `--COMMENT B` gives `B A E`
//!   (checked against GATK).
//!
//! # Legacy (`B/LegacyCommandLineArgumentParser.java`)
//! - `NAME=value`, split at the first `=`; a token without `=` is a positional argument (an error
//!   here). `NAME=` followed by another token takes that token as the value (`:388-392`).
//! - Names are upper-cased, so any case works, for long and short names alike (`:522`,
//!   `:994-995`, `:815-830`). Barclay's special arguments (`help`, `version`, `arguments_file`,
//!   `showHidden`) do not exist (`P/CommandLineProgram.java:397`).
//! - Values are built with the type's `String` constructor (`:940-965`): booleans are
//!   `Boolean(String)`, so `true` in any case is true and *anything else* (`T`, `yes`) is false;
//!   enums are case sensitive.
//! - `null` (`:545-552`): scalar → null, list → cleared. On a primitive field (or a boolean, which
//!   then fails when used) the run fails, so it is rejected here.
//! - A scalar given twice is an error (`:538-541`), except that a value from an `OPTIONS_FILE`
//!   may be overridden by a later one.
//! - `OPTIONS_FILE=F` (any case) is read in place (`parseOptionsFile`, `:606-631`): lines
//!   starting with `#` and blank lines are skipped; every other line must contain `=` and is
//!   parsed as `NAME=value` (no trimming; nested `OPTIONS_FILE` allowed); unknown names in the
//!   file are silently ignored (`:529-536`).
use std::ffi::{OsStr, OsString};
use std::path::Path;

/// The name the binary was run under.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Invocation {
    Rgatk,
    Gatk,
    Picard,
}

/// `gatk`, `picard` (file name, `.exe` dropped, ASCII case-insensitive) or anything else.
pub fn invocation(argv0: &OsStr) -> Invocation {
    let name = Path::new(argv0)
        .file_name()
        .map(|n| n.to_string_lossy().to_ascii_lowercase())
        .unwrap_or_default();
    match name.strip_suffix(".exe").unwrap_or(&name) {
        "gatk" => Invocation::Gatk,
        "picard" => Invocation::Picard,
        _ => Invocation::Rgatk,
    }
}

/// A command line split into invocation, tool name and the tool's arguments.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ToolCall {
    pub invocation: Invocation,
    pub tool: String,
    pub args: Vec<OsString>,
    /// Where each of `args` is in `argv`.
    pub positions: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CliError {
    /// A usage error (exit 2); the message names the offending argument.
    Usage(String),
    Help,
    Version,
}

/// Splits `argv` (including argv\[0\]) into invocation, tool and arguments. For `gatk`, the
/// first `--java-options <v>` anywhere on the line is removed, as the gatk wrapper script does
/// (gatk-4.6.2.0/gatk:150-154, `getValueForArgument` :440-446); any other option before the tool
/// is a usage error naming it. `-h`/`--help`/`--version` in place of the tool give
/// `Help`/`Version`.
pub fn split_tool(argv: Vec<OsString>) -> Result<ToolCall, CliError> {
    let mut argv = argv.into_iter();
    let inv = argv.next().map_or(Invocation::Rgatk, |a| invocation(&a));
    let mut rest: Vec<OsString> = argv.collect();
    let mut positions: Vec<usize> = (1..=rest.len()).collect();
    if inv == Invocation::Gatk {
        if let Some(i) = rest.iter().position(|a| a == "--java-options") {
            if i + 1 >= rest.len() {
                return Err(CliError::Usage(
                    "--java-options requires a parameter".to_string(),
                ));
            }
            rest.drain(i..i + 2);
            positions.drain(i..i + 2);
        }
    }
    let Some(first) = rest.first() else {
        return Err(CliError::Usage(
            "no tool name given (rgatk implements MarkDuplicates and HaplotypeCaller)".to_string(),
        ));
    };
    match first.to_string_lossy().as_ref() {
        "-h" | "--help" => return Err(CliError::Help),
        "--version" => return Err(CliError::Version),
        o if o.starts_with('-') => {
            return Err(CliError::Usage(format!(
                "{o} before the tool name is not supported"
            )))
        }
        _ => {}
    }
    let args = rest.split_off(1);
    let positions = positions.split_off(1);
    let tool = rest.pop().unwrap();
    let tool = tool.into_string().map_err(|t| {
        CliError::Usage(format!(
            "tool name {} is not valid UTF-8",
            t.to_string_lossy()
        ))
    })?;
    Ok(ToolCall {
        invocation: inv,
        tool,
        args,
        positions,
    })
}

/// The indices in `args` (a tool's arguments, already accepted by `normalize`) of the tokens that
/// give option `long`, in any spelling: `--LONG v`, `--LONG=v`, `-LONG v` (Barclay) or
/// `LONG=v`, `LONG= v` in any case (legacy). Arguments files are not looked into. Used to leave
/// rgatk's thread count out of the command line recorded in `@PG CL`, so the output does not
/// depend on it.
pub fn option_tokens(args: &[OsString], table: &[OptionSpec], long: &str) -> Vec<usize> {
    let mut out = Vec::new();
    if is_legacy_style(args) {
        // As Legacy::parse_line reads the tokens.
        let mut i = 0;
        while i < args.len() {
            let Some((k, v)) = split_eq(&args[i]) else {
                break;
            };
            let end = if v.is_empty() && i + 1 < args.len() {
                i + 2
            } else {
                i + 1
            };
            if k.eq_ignore_ascii_case(long) {
                out.extend(i..end);
            }
            i = end;
        }
    } else if let Ok(spans) = barclay_scan(args, &Rules::picard(table)) {
        for (e, span) in spans {
            if table[e.spec].long == long {
                out.extend(span);
            }
        }
    }
    out
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OptionKind {
    /// A boolean.
    Flag,
    /// A scalar with a value.
    Value,
    /// A repeatable value.
    List,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OptionClass {
    Implemented,
    NoEffect,
    Performance,
    RejectedUnlessDefault,
    Rgatk,
    /// Set by a mode ([`ModeSpec`]) and shown in GATK's help: accepted at its default, or at the
    /// active mode's value, and passed on.
    Mode,
    /// Set by a mode and hidden from GATK's help: accepted at the active mode's value, or at its
    /// default when no mode is active, then dropped (its value is the mode's or the default).
    HiddenMode,
}

/// A mode option's value and the options it sets, as GATK's `ModeArgumentUtils.setArgValues`
/// applies them: only to the options not given on the command line.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ModeSpec {
    /// The mode option's long name (`flow-mode`).
    pub option: &'static str,
    /// The value that makes the mode active (`ADVANCED`).
    pub value: &'static str,
    /// (long name, value) of each option the mode sets, values spelled as Java prints them.
    pub sets: &'static [(&'static str, &'static str)],
}

/// What an option is without a value on the command line, as GATK / Picard print it.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OptionDefault {
    /// null; for a list, empty.
    Null,
    Is(&'static str),
    /// Different under `gatk` (also used for `rgatk`) and `picard`.
    ByInvocation {
        gatk: &'static str,
        picard: &'static str,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OptionSpec {
    pub long: &'static str,
    pub short: &'static [&'static str],
    pub kind: OptionKind,
    pub class: OptionClass,
    pub default: OptionDefault,
}

impl OptionSpec {
    /// The default value under `invocation`; None = null / empty list.
    pub fn default_value(&self, invocation: Invocation) -> Option<&'static str> {
        match self.default {
            OptionDefault::Null => None,
            OptionDefault::Is(v) => Some(v),
            OptionDefault::ByInvocation { gatk, picard } => Some(match invocation {
                Invocation::Picard => picard,
                Invocation::Gatk | Invocation::Rgatk => gatk,
            }),
        }
    }

    /// Barclay's special arguments, consumed by `normalize`.
    pub fn is_barclay_special(&self) -> bool {
        BARCLAY_SPECIALS.contains(&self.long)
    }
}

/// Two values of one option are the same to Java: equal text, or numbers equal once parsed
/// (`+100` is the `Integer` 100; GATK prints parsed numbers). `b` is the value as Java prints
/// it: an integer `b` is an integer option's, which `a` must spell as an integer (`1.0` is no
/// `Integer`); otherwise `b` is a `Double`'s (Java prints `30.0`), which `30` equals.
pub fn same_value(a: &OsStr, b: &str) -> bool {
    let Some(a) = a.to_str() else {
        return false;
    };
    if a == b {
        return true;
    }
    if let Ok(y) = b.parse::<i64>() {
        return a.parse::<i64>() == Ok(y);
    }
    matches!((a.parse::<f64>(), b.parse::<f64>()), (Ok(x), Ok(y)) if x == y)
}

/// Every option's effective value after `normalize`: the given values, else the default
/// (`invocation`'s), in table order, Barclay's special arguments left out. An empty Vec is
/// null / an empty list.
pub fn resolve(
    pairs: &[OsString],
    table: &[OptionSpec],
    invocation: Invocation,
) -> Vec<(&'static str, Vec<OsString>)> {
    table
        .iter()
        .filter(|o| !o.is_barclay_special())
        .map(|o| {
            let flag = OsString::from(format!("--{}", o.long));
            let given: Vec<&OsString> = pairs
                .chunks(2)
                .filter(|p| p[0] == flag)
                .map(|p| &p[1])
                .collect();
            let values = if given.is_empty() {
                o.default_value(invocation)
                    .map(OsString::from)
                    .into_iter()
                    .collect()
            } else {
                given
                    .into_iter()
                    .filter(|v| v.as_os_str() != NULL)
                    .cloned()
                    .collect()
            };
            (o.long, values)
        })
        .collect()
}

/// Enforces the default-only classes. A mode of `modes` is active when the pairs hold
/// `--<option> <value>` exactly.
/// - `RejectedUnlessDefault`: a value other than the default (a list: given at all) is a usage
///   error naming the option; the default changes nothing and is dropped.
/// - `Mode`: accepted at the default, or at the active mode's value, and kept.
/// - `HiddenMode`: accepted at the active mode's value only, or at the default only when no mode
///   is active, then dropped.
///
/// Returns the remaining pairs.
pub fn reject_non_defaults(
    pairs: &[OsString],
    table: &[OptionSpec],
    invocation: Invocation,
    tool: &str,
    modes: &[ModeSpec],
) -> Result<Vec<OsString>, CliError> {
    let active = modes.iter().find(|m| {
        let flag = OsString::from(format!("--{}", m.option));
        pairs.chunks(2).any(|p| p[0] == flag && p[1] == m.value)
    });
    let mut out = Vec::with_capacity(pairs.len());
    for p in pairs.chunks(2) {
        let long = p[0]
            .to_str()
            .and_then(|f| f.strip_prefix("--"))
            .unwrap_or("");
        let Some(o) = table.iter().find(|o| o.long == long) else {
            out.extend_from_slice(p);
            continue;
        };
        if !matches!(
            o.class,
            OptionClass::RejectedUnlessDefault | OptionClass::Mode | OptionClass::HiddenMode
        ) {
            out.extend_from_slice(p);
            continue;
        }
        let default = o.default_value(invocation).unwrap_or(NULL);
        if o.kind == OptionKind::List {
            return Err(CliError::Usage(format!(
                "rgatk {tool} supports only runs without --{long}"
            )));
        }
        // The active mode's value of this option, if the mode sets it.
        let mode_value = match o.class {
            OptionClass::RejectedUnlessDefault => None,
            _ => active.and_then(|m| {
                m.sets
                    .iter()
                    .find(|(l, _)| *l == long)
                    .map(|&(_, v)| (m, v))
            }),
        };
        let accepted = match (o.class, mode_value) {
            (OptionClass::HiddenMode, Some((_, v))) => same_value(&p[1], v),
            (OptionClass::Mode, Some((_, v))) => same_value(&p[1], default) || same_value(&p[1], v),
            _ => same_value(&p[1], default),
        };
        if !accepted {
            let got = lossy(&p[1]);
            return Err(CliError::Usage(match (o.class, mode_value) {
                (OptionClass::HiddenMode, Some((m, v))) => format!(
                    "rgatk {tool} supports --{long} only at its --{} {} value ({v}) (got {got})",
                    m.option, m.value
                ),
                (_, Some((m, v))) => format!(
                    "rgatk {tool} supports only the default --{long} ({default}) or its --{} {} \
                     value ({v}) (got {got})",
                    m.option, m.value
                ),
                _ => format!(
                    "rgatk {tool} supports only the default --{long} ({default}) (got {got})"
                ),
            }));
        }
        if o.class == OptionClass::Mode {
            out.extend_from_slice(p);
        }
    }
    Ok(out)
}

/// Barclay's / Picard's `mutex`: both options given (at any value) is an error
/// (barclay/.../NamedArgumentDefinition.java:389-404, LegacyCommandLineArgumentParser.java:424-436).
pub fn check_mutex(pairs: &[OsString], mutex: &[(&str, &str)]) -> Result<(), CliError> {
    let given = |long: &str| {
        let flag = OsString::from(format!("--{long}"));
        pairs.chunks(2).any(|p| p[0] == flag)
    };
    match mutex.iter().find(|(a, b)| given(a) && given(b)) {
        Some((a, b)) => Err(CliError::Usage(format!(
            "--{a} cannot be used in conjunction with --{b}"
        ))),
        None => Ok(()),
    }
}

/// GATK's plugin arguments (read filter and annotation arguments): one given, at any value, while
/// its plugin (`dependents`: argument, plugin) is not among `enabled` is a usage error, as GATK's
/// "Argument ... is only valid when the argument ... is specified"
/// (gatk/.../cmdline/GATKPlugin/GATKReadFilterPluginDescriptor.java:170-185,
/// GATKAnnotationPluginDescriptor.java:279-297).
pub fn check_plugin_arguments(
    pairs: &[OsString],
    dependents: &[(&str, &str)],
    enabled: &[&str],
    tool: &str,
) -> Result<(), CliError> {
    for p in pairs.chunks(2) {
        let long = p[0]
            .to_str()
            .and_then(|f| f.strip_prefix("--"))
            .unwrap_or("");
        if let Some((_, plugin)) = dependents
            .iter()
            .find(|(a, p)| *a == long && !enabled.contains(p))
        {
            return Err(CliError::Usage(format!(
                "--{long} is only valid when {plugin} is enabled; rgatk {tool} runs only its \
                 default read filters and annotations"
            )));
        }
    }
    Ok(())
}

/// Normalises a Picard tool's (MarkDuplicates') arguments (after the tool name) to `--LONG
/// value` pairs in effective order: a `Flag` always with an explicit `true`/`false`, a `List`
/// repeated once per value, a scalar `null` as `null`. Arguments files are expanded and the
/// legacy or Barclay syntax is chosen by Picard's rule (module docs).
pub fn normalize(args: &[OsString], table: &[OptionSpec]) -> Result<Vec<OsString>, CliError> {
    normalize_with(args, &Rules::picard(table))
}

/// [`normalize`] for a GATK tool (`tool`, for messages): Barclay syntax only (a `NAME=value`
/// token is a positional argument), and the `List` options named in `no_file_expansion` keep
/// `.list`/`.args` values as they are (Barclay's `suppressFileExpansion`). Besides the pairs, the
/// options given, seen in the same single pass (every arguments file is read once).
pub fn normalize_gatk_tool(
    args: &[OsString],
    table: &[OptionSpec],
    tool: &str,
    no_file_expansion: &[&str],
) -> Result<GatkArgs, CliError> {
    let rules = Rules {
        table,
        tool,
        legacy: false,
        no_file_expansion,
    };
    let tokens = barclay_expanded(args.to_vec(), &rules)?;
    let mut options_given: Vec<&'static str> = Vec::new();
    for e in &tokens {
        let o = &table[e.spec];
        if !options_given.contains(&o.long) {
            options_given.push(o.long);
        }
    }
    Ok(GatkArgs {
        pairs: pairs_of(barclay_values(tokens, &rules)?, table),
        options_given: OptionsGiven(options_given),
    })
}

/// A GATK tool's arguments as [`normalize_gatk_tool`] gives them.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GatkArgs {
    /// The `--LONG value` pairs, in effective order (as [`normalize`]'s).
    pub pairs: Vec<OsString>,
    /// The options given.
    pub options_given: OptionsGiven,
}

/// The options of a GATK tool's arguments given at least once, of every kind, in any spelling or
/// alias and in arguments files, `null` included: Barclay's `getHasBeenSet`.
/// - A list's default is emptied at its first value, so a list given only as `null` is empty,
///   while one not given keeps its default (`B/NamedArgumentDefinition.java:293-339`).
/// - A mode sets only the options not given (GATK's `ModeArgumentUtils.setArgValues`), even
///   when the value given is the default.
///
/// The pairs drop cleared values and [`reject_non_defaults`] drops default values, so this tells
/// the cases apart.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct OptionsGiven(Vec<&'static str>);

impl OptionsGiven {
    /// The long names, in the order first given.
    pub fn names(&self) -> &[&'static str] {
        &self.0
    }

    /// True if the option `long` was given.
    pub fn contains(&self, long: &str) -> bool {
        self.0.contains(&long)
    }
}

/// How one tool's arguments are parsed.
#[derive(Debug, Clone, Copy)]
struct Rules<'a> {
    table: &'a [OptionSpec],
    /// The tool, for messages.
    tool: &'a str,
    /// Picard's rule may pick the legacy `NAME=value` parser (Picard tools only).
    legacy: bool,
    /// `List` options whose values are never expanded as collection list files.
    no_file_expansion: &'a [&'a str],
}

impl<'a> Rules<'a> {
    /// MarkDuplicates': Picard's parser choice, every list expanded.
    fn picard(table: &'a [OptionSpec]) -> Self {
        Rules {
            table,
            tool: "MarkDuplicates",
            legacy: true,
            no_file_expansion: &[],
        }
    }
}

fn normalize_with(args: &[OsString], rules: &Rules<'_>) -> Result<Vec<OsString>, CliError> {
    let table = rules.table;
    let entries = if rules.legacy && is_legacy_style(args) {
        let mut p = Legacy {
            table,
            entries: Vec::new(),
            set_from_file: vec![None; table.len()],
            depth: 0,
        };
        p.parse_line(args)?;
        p.entries
    } else {
        barclay(args.to_vec(), rules)?
    };
    Ok(pairs_of(entries, table))
}

/// Entries as `--LONG value` pairs, null as `null`.
fn pairs_of(entries: Vec<Entry>, table: &[OptionSpec]) -> Vec<OsString> {
    let mut out = Vec::with_capacity(entries.len() * 2);
    for e in entries {
        out.push(OsString::from(format!("--{}", table[e.spec].long)));
        out.push(e.value.unwrap_or_else(|| OsString::from(NULL)));
    }
    out
}

/// The value that means null to both parsers (`B/NamedArgumentDefinition.java:27`).
const NULL: &str = "null";

/// Barclay's special arguments (`B/SpecialArgumentsCollection.java:12-28`): handled here, never
/// passed on, and unknown to the legacy parser.
const HELP: &str = "help";
const VERSION: &str = "version";
const ARGUMENTS_FILE: &str = "arguments_file";
const SHOW_HIDDEN: &str = "showHidden";
const BARCLAY_SPECIALS: [&str; 4] = [HELP, VERSION, ARGUMENTS_FILE, SHOW_HIDDEN];

/// The legacy parser's options file (`B/LegacyCommandLineArgumentParser.java:87`).
const OPTIONS_FILE: &str = "OPTIONS_FILE";

/// One parsed option: index into the table and its value (`None` = null). A `Flag`'s value is
/// already `true`/`false`.
#[derive(Debug, Clone)]
struct Entry {
    spec: usize,
    value: Option<OsString>,
}

/// Port of picard/src/main/java/picard/cmdline/CommandLineSyntaxTranslater.java:23-40
fn is_legacy_style(args: &[OsString]) -> bool {
    let dash = |a: &OsString| a.as_encoded_bytes().starts_with(b"-");
    let any_legacy = args
        .iter()
        .any(|a| !dash(a) && a.as_encoded_bytes().contains(&b'='));
    any_legacy && !args.iter().any(dash)
}

/// Splits at the first `=`: (name, value). None without `=` or when the name is not UTF-8.
fn split_eq(a: &OsStr) -> Option<(&str, OsString)> {
    let b = a.as_encoded_bytes();
    let i = b.iter().position(|&c| c == b'=')?;
    // SAFETY: both halves are split next to an ASCII byte of a valid encoded OsStr.
    let (k, v) = unsafe {
        (
            OsStr::from_encoded_bytes_unchecked(&b[..i]),
            OsStr::from_encoded_bytes_unchecked(&b[i + 1..]),
        )
    };
    Some((k.to_str()?, v.to_owned()))
}

fn lossy(a: &OsStr) -> String {
    a.to_string_lossy().into_owned()
}

fn read_text(what: &str, path: &OsStr) -> Result<String, CliError> {
    std::fs::read_to_string(path)
        .map_err(|e| CliError::Usage(format!("cannot read {what} {}: {e}", lossy(path))))
}

/// `T`, `True`, `F`, `False` in any case (port of `B/StrictBooleanConverter.java:13-19`).
fn strict_bool(v: &OsStr) -> Option<&'static str> {
    let v = v.to_str()?;
    if v.eq_ignore_ascii_case("true") || v.eq_ignore_ascii_case("t") {
        Some("true")
    } else if v.eq_ignore_ascii_case("false") || v.eq_ignore_ascii_case("f") {
        Some("false")
    } else {
        None
    }
}

/// Port of barclay/.../CommandLineArgumentParser.java:139-170 (parseArguments): parse, stop for
/// help/version, put newly named arguments files' tokens in front and parse again.
fn barclay(args: Vec<OsString>, rules: &Rules<'_>) -> Result<Vec<Entry>, CliError> {
    barclay_values(barclay_expanded(args, rules)?, rules)
}

/// Barclay's tokens with every arguments file expanded, before the value rules.
fn barclay_expanded(mut args: Vec<OsString>, rules: &Rules<'_>) -> Result<Vec<Entry>, CliError> {
    let table = rules.table;
    let mut loaded: Vec<OsString> = Vec::new();
    let tokens = loop {
        let tokens = barclay_tokens(&args, rules)?;
        let special_true = |name: &str| {
            tokens.iter().any(|e| {
                table[e.spec].long == name && e.value.as_deref() == Some(OsStr::new("true"))
            })
        };
        if special_true(HELP) {
            return Err(CliError::Help);
        }
        if special_true(VERSION) {
            return Err(CliError::Version);
        }
        // Port of CommandLineArgumentParser.java:526-538 (expandFromArgumentFile)
        let files: Vec<OsString> = tokens
            .iter()
            .filter(|e| table[e.spec].long == ARGUMENTS_FILE)
            .filter_map(|e| e.value.clone())
            .collect();
        let mut new_args = Vec::new();
        let mut fresh: Vec<&OsString> = Vec::new();
        for f in &files {
            if !loaded.contains(f) && !fresh.contains(&f) {
                fresh.push(f);
            }
        }
        for f in fresh {
            new_args.extend(load_arguments_file(f)?);
        }
        loaded.extend(files);
        if new_args.is_empty() {
            break tokens;
        }
        new_args.append(&mut args);
        args = new_args;
    };
    Ok(tokens)
}

/// Port of barclay/.../CommandLineArgumentParser.java:695-708 (loadArgumentsFile).
fn load_arguments_file(path: &OsStr) -> Result<Vec<OsString>, CliError> {
    let text = read_text("--arguments_file", path)?;
    Ok(text
        .lines()
        .filter(|l| !l.starts_with('#') && !l.trim().is_empty())
        .flat_map(str::split_whitespace)
        .map(OsString::from)
        .collect())
}

/// Tokens → entries with raw values (jopt-simple's view), positional arguments refused.
fn barclay_tokens(args: &[OsString], rules: &Rules<'_>) -> Result<Vec<Entry>, CliError> {
    Ok(barclay_scan(args, rules)?
        .into_iter()
        .map(|(e, _)| e)
        .collect())
}

/// `barclay_tokens`, with the tokens each entry was read from.
fn barclay_scan(
    args: &[OsString],
    rules: &Rules<'_>,
) -> Result<Vec<(Entry, std::ops::Range<usize>)>, CliError> {
    let table = rules.table;
    let mut out = Vec::new();
    let mut i = 0;
    while i < args.len() {
        let start = i;
        let a = &args[i];
        i += 1;
        let b = a.as_encoded_bytes();
        if b == b"--" {
            // Option terminator: anything after it is positional.
            if let Some(p) = args.get(i) {
                return Err(positional(p, rules));
            }
            break;
        }
        let body = if let Some(rest) = b.strip_prefix(b"--") {
            rest
        } else if b.len() > 1 && b[0] == b'-' {
            &b[1..]
        } else {
            return Err(positional(a, rules));
        };
        // SAFETY: split after an ASCII prefix of a valid encoded OsStr.
        let body = unsafe { OsStr::from_encoded_bytes_unchecked(body) };
        let (name, inline) = match split_eq(body) {
            Some((n, v)) => (n.to_string(), Some(v)),
            None => (lossy(body), None),
        };
        let spec = table
            .iter()
            .position(|o| o.long == name || o.short.contains(&name.as_str()))
            .ok_or_else(|| CliError::Usage(format!("{} is not a recognized option", lossy(a))))?;
        let value = match table[spec].kind {
            OptionKind::Flag => match inline {
                Some(v) => strict_bool(&v).ok_or_else(|| {
                    CliError::Usage(format!(
                        "{}: {} is not a boolean (T, True, F or False)",
                        lossy(a),
                        lossy(&v)
                    ))
                })?,
                None => match args.get(i).and_then(|n| strict_bool(n)) {
                    Some(v) => {
                        i += 1;
                        v
                    }
                    None => "true",
                },
            }
            .into(),
            OptionKind::Value | OptionKind::List => match inline {
                Some(v) => v,
                None => {
                    let v = args
                        .get(i)
                        .cloned()
                        .ok_or_else(|| CliError::Usage(format!("{} needs a value", lossy(a))))?;
                    i += 1;
                    v
                }
            },
        };
        out.push((
            Entry {
                spec,
                value: Some(value),
            },
            start..i,
        ));
    }
    Ok(out)
}

fn positional(a: &OsStr, rules: &Rules<'_>) -> CliError {
    let syntax = if rules.legacy {
        "--NAME value or NAME=value"
    } else {
        "--NAME value"
    };
    CliError::Usage(format!(
        "unexpected argument \"{}\": {} takes no positional arguments (options are {syntax})",
        lossy(a),
        rules.tool
    ))
}

/// Applies Barclay's value rules: specials dropped, a scalar at most once, `null`, and
/// collection list files (`.list`/`.args`).
fn barclay_values(tokens: Vec<Entry>, rules: &Rules<'_>) -> Result<Vec<Entry>, CliError> {
    let table = rules.table;
    let mut out: Vec<Entry> = Vec::new();
    let mut seen = vec![false; table.len()];
    for e in tokens {
        let o = &table[e.spec];
        if BARCLAY_SPECIALS.contains(&o.long) {
            continue;
        }
        let v = e.value.expect("tokens carry values");
        let is_null = v == NULL;
        if o.kind == OptionKind::List {
            // Port of barclay/.../NamedArgumentDefinition.java:304-339 (setCollectionValues)
            if is_null {
                out.retain(|x| x.spec != e.spec);
            } else if is_expansion_file(&v) && !rules.no_file_expansion.contains(&o.long) {
                for line in load_list_file(&v)? {
                    out.push(Entry {
                        spec: e.spec,
                        value: Some(line),
                    });
                }
            } else {
                out.push(Entry {
                    spec: e.spec,
                    value: Some(v),
                });
            }
            continue;
        }
        // Port of barclay/.../NamedArgumentDefinition.java:346-373 (setScalarValue)
        if std::mem::replace(&mut seen[e.spec], true) {
            return Err(CliError::Usage(format!(
                "--{} cannot be given more than once",
                o.long
            )));
        }
        out.push(Entry {
            spec: e.spec,
            value: (!is_null).then_some(v),
        });
    }
    Ok(out)
}

/// Port of barclay/.../CommandLineArgumentParser.java:53-56, 644
fn is_expansion_file(v: &OsStr) -> bool {
    let b = v.as_encoded_bytes();
    b.ends_with(b".list") || b.ends_with(b".args")
}

/// Port of barclay/.../CommandLineArgumentParser.java:664-682 (loadCollectionListFile)
fn load_list_file(path: &OsStr) -> Result<Vec<OsString>, CliError> {
    let text = read_text("list file", path)?;
    Ok(text
        .lines()
        .map(str::trim)
        .filter(|l| !l.is_empty() && !l.starts_with('#'))
        .map(OsString::from)
        .collect())
}

/// Port of barclay/.../LegacyCommandLineArgumentParser.java (parseArguments, parseOption,
/// parseOptionsFile).
struct Legacy<'a> {
    table: &'a [OptionSpec],
    entries: Vec<Entry>,
    /// Per option: None = not set, Some(from_options_file).
    set_from_file: Vec<Option<bool>>,
    depth: usize,
}

impl Legacy<'_> {
    /// Port of LegacyCommandLineArgumentParser.java:372-404
    fn parse_line(&mut self, args: &[OsString]) -> Result<(), CliError> {
        let mut i = 0;
        while i < args.len() {
            let a = &args[i];
            let Some((k, mut v)) = split_eq(a) else {
                return Err(positional(a, &Rules::picard(self.table)));
            };
            if v.is_empty() && i + 1 < args.len() {
                i += 1;
                v = args[i].clone();
            }
            self.parse_option(k, v, false)?;
            i += 1;
        }
        Ok(())
    }

    /// Port of LegacyCommandLineArgumentParser.java:521-590
    fn parse_option(
        &mut self,
        key: &str,
        value: OsString,
        from_file: bool,
    ) -> Result<(), CliError> {
        let key = key.to_uppercase();
        if key == OPTIONS_FILE {
            return self.options_file(&value);
        }
        let Some(spec) = self.table.iter().position(|o| {
            !o.is_barclay_special()
                && (o.long.to_uppercase() == key || o.short.iter().any(|s| s.to_uppercase() == key))
        }) else {
            if from_file {
                // An options file's unknown names are ignored (:529-532).
                return Ok(());
            }
            return Err(CliError::Usage(format!("{key} is not a recognized option")));
        };
        let o = &self.table[spec];
        let is_null = value == NULL;
        if o.kind == OptionKind::List {
            if is_null {
                self.entries.retain(|e| e.spec != spec);
            } else {
                self.entries.push(Entry {
                    spec,
                    value: Some(value),
                });
            }
            self.set_from_file[spec] = Some(from_file);
            return Ok(());
        }
        if self.set_from_file[spec] == Some(false) {
            return Err(CliError::Usage(format!(
                "{key} (--{}) cannot be given more than once",
                o.long
            )));
        }
        let value = match (o.kind, is_null) {
            (OptionKind::Flag, true) => {
                // A null boolean makes the Java tool fail (a primitive field cannot hold it; a
                // Boolean one is unboxed when used).
                return Err(CliError::Usage(format!(
                    "{key}=null: a boolean cannot be null"
                )));
            }
            // Boolean(String): `true` in any case, anything else false (:940-965).
            (OptionKind::Flag, false) => Some(OsString::from(
                if value
                    .to_str()
                    .is_some_and(|v| v.eq_ignore_ascii_case("true"))
                {
                    "true"
                } else {
                    "false"
                },
            )),
            (_, true) => None,
            (_, false) => Some(value),
        };
        match self.entries.iter_mut().find(|e| e.spec == spec) {
            // A value from an options file, overridden.
            Some(e) => e.value = value,
            None => self.entries.push(Entry { spec, value }),
        }
        self.set_from_file[spec] = Some(from_file);
        Ok(())
    }

    /// Port of LegacyCommandLineArgumentParser.java:606-631
    fn options_file(&mut self, path: &OsStr) -> Result<(), CliError> {
        self.depth += 1;
        if self.depth > 64 {
            return Err(CliError::Usage(format!(
                "OPTIONS_FILE={} nests too deeply",
                lossy(path)
            )));
        }
        let text = read_text("OPTIONS_FILE", path)?;
        for line in text.lines() {
            if line.starts_with('#') || line.trim().is_empty() {
                continue;
            }
            let Some((k, v)) = line.split_once('=') else {
                return Err(CliError::Usage(format!(
                    "strange line in OPTIONS_FILE {}: {line}",
                    lossy(path)
                )));
            };
            self.parse_option(k, OsString::from(v), true)?;
        }
        self.depth -= 1;
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::markdup_options::MARKDUP_OPTIONS;

    fn os(v: &[&str]) -> Vec<OsString> {
        v.iter().map(OsString::from).collect()
    }

    fn norm(v: &[&str]) -> Result<Vec<String>, CliError> {
        normalize(&os(v), MARKDUP_OPTIONS)
            .map(|r| r.into_iter().map(|s| s.into_string().unwrap()).collect())
    }

    fn usage(v: &[&str]) -> String {
        match norm(v) {
            Err(CliError::Usage(m)) => m,
            other => panic!("{v:?}: expected a usage error, got {other:?}"),
        }
    }

    /// A list given only as `null` is still given (Barclay empties its default); a list not
    /// given is not; an arguments file is looked into.
    #[test]
    fn gatk_lists_given_sees_null_and_argument_files() {
        let t = crate::hc_options::HC_OPTIONS;
        let given = |v: &[&str]| {
            normalize_gatk_tool(&os(v), t, "HaplotypeCaller", &["intervals"])
                .unwrap()
                .options_given
                .names()
                .iter()
                .copied()
                .filter(|n| t.iter().any(|o| o.long == *n && o.kind == OptionKind::List))
                .collect::<Vec<_>>()
        };
        let base = ["-R", "r.fa", "-I", "i.bam", "-O", "o.vcf"];
        assert_eq!(given(&base), ["input"]);
        let mut v = base.to_vec();
        v.extend(["-GQB", "null", "-L", "chr1"]);
        assert_eq!(given(&v), ["input", "gvcf-gq-bands", "intervals"]);
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("args.txt");
        std::fs::write(&file, "--gvcf-gq-bands null\n").unwrap();
        let mut v = base.to_vec();
        let f = file.to_str().unwrap();
        v.extend(["--arguments_file", f]);
        assert!(given(&v).contains(&"gvcf-gq-bands"));
    }

    #[test]
    fn invocation_from_argv0() {
        for (a, i) in [
            ("gatk", Invocation::Gatk),
            ("/usr/local/bin/GATK", Invocation::Gatk),
            ("gatk.exe", Invocation::Gatk),
            ("C:\\tools\\Picard.EXE", Invocation::Picard),
            ("picard", Invocation::Picard),
            ("rgatk", Invocation::Rgatk),
            ("./target/debug/rgatk", Invocation::Rgatk),
            ("gatk.py", Invocation::Rgatk),
            ("", Invocation::Rgatk),
        ] {
            let a = if cfg!(windows) {
                a.to_string()
            } else {
                a.replace('\\', "/")
            };
            assert_eq!(invocation(OsStr::new(&a)), i, "{a}");
        }
    }

    #[test]
    fn option_tokens_finds_every_spelling() {
        let t = crate::markdup_options::MARKDUP_OPTIONS;
        let find = |v: &[&str]| option_tokens(&os(v), t, "RGATK_THREADS");
        // Barclay: separate value, `=` value, single dash; a value that looks like the option is
        // not it.
        assert_eq!(
            find(&["-I", "a", "--RGATK_THREADS", "4", "-O", "b"]),
            [2, 3]
        );
        assert_eq!(find(&["--RGATK_THREADS=4", "-I", "a"]), [0]);
        assert_eq!(find(&["-RGATK_THREADS", "2"]), [0, 1]);
        assert_eq!(
            find(&["--COMMENT", "--RGATK_THREADS", "-I", "a"]),
            Vec::<usize>::new()
        );
        assert_eq!(find(&["-I", "a"]), Vec::<usize>::new());
        // Legacy: `NAME=v` in any case, and `NAME= v`.
        assert_eq!(find(&["I=a", "RGATK_THREADS=4", "O=b"]), [1]);
        assert_eq!(find(&["I=a", "rgatk_threads=4"]), [1]);
        assert_eq!(find(&["RGATK_THREADS=", "4", "I=a"]), [0, 1]);
        // Other options are not touched.
        assert_eq!(
            option_tokens(
                &os(&["--RGATK_THREADS", "4", "--RGATK_READ_ENDS_IN_RAM", "9"]),
                t,
                "RGATK_READ_ENDS_IN_RAM"
            ),
            [2, 3]
        );
    }

    #[test]
    fn split_tool_skips_java_options_for_gatk() {
        // The first `--java-options <v>` goes, wherever it is (the gatk wrapper's rule).
        for argv in [
            &[
                "gatk",
                "--java-options",
                "-Xmx4g -Dx=y",
                "MarkDuplicates",
                "-I",
                "x",
            ][..],
            &[
                "gatk",
                "MarkDuplicates",
                "-I",
                "x",
                "--java-options",
                "-Xmx4g",
            ],
            &[
                "gatk",
                "MarkDuplicates",
                "--java-options",
                "-Xmx4g",
                "-I",
                "x",
            ],
        ] {
            let c = split_tool(os(argv)).unwrap();
            assert_eq!(c.invocation, Invocation::Gatk);
            assert_eq!(c.tool, "MarkDuplicates");
            assert_eq!(c.args, os(&["-I", "x"]), "{argv:?}");
            let at = argv.iter().position(|a| *a == "-I").unwrap();
            assert_eq!(c.positions, [at, at + 1], "{argv:?}");
        }
        // Only the first: a second one reaches the tool, which does not know it.
        let c = split_tool(os(&[
            "gatk",
            "MarkDuplicates",
            "--java-options",
            "a",
            "--java-options",
            "b",
        ]))
        .unwrap();
        assert_eq!(c.args, os(&["--java-options", "b"]));
        // The wrapper has no `=` form.
        match split_tool(os(&["gatk", "--java-options=-Xmx4g", "MarkDuplicates"])) {
            Err(CliError::Usage(m)) => assert!(m.contains("--java-options=-Xmx4g"), "{m}"),
            other => panic!("{other:?}"),
        }
        match split_tool(os(&["gatk", "MarkDuplicates", "--java-options"])) {
            Err(CliError::Usage(m)) => assert!(m.contains("--java-options"), "{m}"),
            other => panic!("{other:?}"),
        }
        match split_tool(os(&["gatk", "--spark-runner", "LOCAL", "MarkDuplicates"])) {
            Err(CliError::Usage(m)) => assert!(m.contains("--spark-runner"), "{m}"),
            other => panic!("{other:?}"),
        }
        // Only gatk has --java-options.
        match split_tool(os(&[
            "picard",
            "--java-options",
            "-Xmx4g",
            "MarkDuplicates",
        ])) {
            Err(CliError::Usage(m)) => assert!(m.contains("--java-options"), "{m}"),
            other => panic!("{other:?}"),
        }
        let c = split_tool(os(&["picard", "MarkDuplicates", "--java-options", "x"])).unwrap();
        assert_eq!(c.args, os(&["--java-options", "x"]));
        assert!(matches!(
            split_tool(os(&["rgatk"])),
            Err(CliError::Usage(_))
        ));
        for name in ["rgatk", "gatk", "picard"] {
            assert_eq!(split_tool(os(&[name, "--help"])), Err(CliError::Help));
            assert_eq!(split_tool(os(&[name, "-h"])), Err(CliError::Help));
            assert_eq!(split_tool(os(&[name, "--version"])), Err(CliError::Version));
        }
    }

    #[test]
    fn class_drives_default_only_options() {
        let tbl = MARKDUP_OPTIONS;
        let ok = |v: &[&str], inv| reject_non_defaults(&os(v), tbl, inv, "MarkDuplicates", &[]);
        // At the default: accepted and dropped.
        assert_eq!(
            ok(
                &[
                    "--INPUT",
                    "a",
                    "--TAG_DUPLICATE_SET_MEMBERS",
                    "false",
                    "--BARCODE_TAG",
                    "null"
                ],
                Invocation::Gatk
            ),
            Ok(os(&["--INPUT", "a"]))
        );
        // A numeric default whose value depends on the invocation (as COMPRESSION_LEVEL's did
        // before rgatk implemented it): any spelling Java reads as equal is the default.
        let level = [OptionSpec {
            long: "LEVEL",
            short: &[],
            kind: OptionKind::Value,
            class: OptionClass::RejectedUnlessDefault,
            default: OptionDefault::ByInvocation {
                gatk: "2",
                picard: "5",
            },
        }];
        let lvl = |v: &str, inv| reject_non_defaults(&os(&["--LEVEL", v]), &level, inv, "T", &[]);
        assert_eq!(lvl("+2", Invocation::Gatk), Ok(vec![]));
        assert!(lvl("2", Invocation::Gatk).is_ok());
        assert!(lvl("5", Invocation::Picard).is_ok());
        assert!(lvl("5", Invocation::Rgatk).is_err());
        // Every RejectedUnlessDefault option refuses a value other than its default, naming it;
        // no other class is touched by the check.
        for o in tbl.iter().filter(|o| !o.is_barclay_special()) {
            let flag = format!("--{}", o.long);
            let other = match o.kind {
                OptionKind::Flag if o.default_value(Invocation::Gatk) == Some("true") => "false",
                OptionKind::Flag => "true",
                _ => "12345",
            };
            let r = ok(&[&flag, other], Invocation::Gatk);
            if o.class == OptionClass::RejectedUnlessDefault {
                match r {
                    Err(CliError::Usage(m)) => assert!(m.contains(&flag), "{m}"),
                    other => panic!("{flag}: {other:?}"),
                }
            } else {
                assert_eq!(r, Ok(os(&[&flag, other])), "{flag}");
            }
        }
        assert_eq!(
            check_mutex(
                &os(&["--ASSUME_SORTED", "false", "--ASSUME_SORT_ORDER", "null"]),
                crate::markdup_options::MARKDUP_MUTEX
            ),
            Err(CliError::Usage(
                "--ASSUME_SORTED cannot be used in conjunction with --ASSUME_SORT_ORDER".into()
            ))
        );
    }

    /// `Mode` and `HiddenMode` options follow the active mode (`--M on`, exactly).
    #[test]
    fn modes_drive_mode_options() {
        let spec = |long, kind, class, default| OptionSpec {
            long,
            short: &[],
            kind,
            class,
            default: OptionDefault::Is(default),
        };
        let tbl = [
            spec("M", OptionKind::Value, OptionClass::Implemented, "off"),
            spec("V", OptionKind::Value, OptionClass::Mode, "20"),
            spec("D", OptionKind::Value, OptionClass::Mode, "2.5"),
            spec("H", OptionKind::Flag, OptionClass::HiddenMode, "false"),
            spec(
                "R",
                OptionKind::Value,
                OptionClass::RejectedUnlessDefault,
                "7",
            ),
        ];
        const MODES: &[ModeSpec] = &[ModeSpec {
            option: "M",
            value: "on",
            sets: &[("V", "1"), ("D", "3.0"), ("H", "true")],
        }];
        let run = |v: &[&str]| reject_non_defaults(&os(v), &tbl, Invocation::Gatk, "T", MODES);
        let msg = |v: &[&str]| match run(v) {
            Err(CliError::Usage(m)) => m,
            other => panic!("{v:?}: {other:?}"),
        };
        // No mode: the defaults only; Mode kept, HiddenMode dropped; today's message.
        assert_eq!(
            run(&["--V", "+20", "--H", "false", "--R", "7"]),
            Ok(os(&["--V", "+20"]))
        );
        assert_eq!(
            msg(&["--V", "1"]),
            "rgatk T supports only the default --V (20) (got 1)"
        );
        assert_eq!(
            msg(&["--H", "true"]),
            "rgatk T supports only the default --H (false) (got true)"
        );
        // A value other than the mode's exact spelling leaves the mode off.
        assert!(run(&["--M", "ON", "--V", "1"]).is_err());
        // The mode on: Mode at its default or the mode's value, HiddenMode at the mode's only.
        assert_eq!(
            run(&["--M", "on", "--V", "20", "--D", "3", "--H", "true"]),
            Ok(os(&["--M", "on", "--V", "20", "--D", "3"]))
        );
        assert_eq!(
            run(&["--V", "1", "--D", "2.5", "--M", "on"]),
            Ok(os(&["--V", "1", "--D", "2.5", "--M", "on"]))
        );
        assert_eq!(
            msg(&["--M", "on", "--V", "5"]),
            "rgatk T supports only the default --V (20) or its --M on value (1) (got 5)"
        );
        assert!(msg(&["--M", "on", "--H", "false"]).contains("--H"));
        // The mode does not change the other classes.
        assert!(msg(&["--M", "on", "--R", "8"]).contains("--R (7)"));
        // Without modes, as before.
        assert!(reject_non_defaults(&os(&["--V", "1"]), &tbl, Invocation::Gatk, "T", &[]).is_err());
    }

    /// Every option given counts, in any spelling, alias or arguments file, `null` included.
    #[test]
    fn options_given_covers_every_kind() {
        let t = crate::hc_options::HC_OPTIONS;
        let dir = tempfile::tempdir().unwrap();
        let file = dir.path().join("args.txt");
        std::fs::write(&file, "-mbq 10\n").unwrap();
        let v = [
            "-R",
            "r.fa",
            "--input",
            "i.bam",
            "-O",
            "o.vcf",
            "--flow-filter-alleles",
            "false",
            "--pruning-lod-threshold",
            "2.302585092994046",
            "--dbsnp",
            "null",
            "--arguments_file",
            file.to_str().unwrap(),
        ];
        let given = normalize_gatk_tool(&os(&v), t, "HaplotypeCaller", &[])
            .unwrap()
            .options_given;
        for long in [
            "reference",
            "input",
            "output",
            "flow-filter-alleles",
            "pruning-lod-threshold",
            "dbsnp",
            "min-base-quality-score",
        ] {
            assert!(given.contains(long), "{long}: {:?}", given.names());
        }
        assert!(!given.contains("apply-frd"));
    }

    #[test]
    fn numbers_equal_as_java_reads_them() {
        let same = |a: &str, b: &str| same_value(OsStr::new(a), b);
        assert!(same("+100", "100") && same("30", "30.0") && same("1.25E-4", "1.25E-4"));
        assert!(same("0.000125", "1.25E-4") && same("+2.0", "2.0"));
        assert!(!same("1.0", "1") && !same("1e0", "1") && !same("31", "30.0"));
        assert!(!same("x", "30.0") && !same("null", "1"));
    }

    #[test]
    fn plugin_arguments_need_their_plugin() {
        let deps = [
            ("max-clipped-bases", "ExcessiveEndClippedReadFilter"),
            ("min-mq", "MQ"),
        ];
        let check = |v: &[&str]| check_plugin_arguments(&os(v), &deps, &["MQ"], "T");
        assert_eq!(check(&["--min-mq", "20", "--other", "x"]), Ok(()));
        match check(&["--other", "x", "--max-clipped-bases", "1000"]) {
            Err(CliError::Usage(m)) => assert!(
                m.contains("--max-clipped-bases") && m.contains("ExcessiveEndClippedReadFilter"),
                "{m}"
            ),
            other => panic!("{other:?}"),
        }
    }

    /// GATK tools: Barclay syntax only, and no `.list` expansion for the options named.
    #[test]
    fn gatk_tool_syntax() {
        let t = crate::hc_options::HC_OPTIONS;
        let norm = |v: &[&str]| {
            normalize_gatk_tool(&os(v), t, "HaplotypeCaller", &["intervals"]).map(|r| {
                r.pairs
                    .into_iter()
                    .map(|s| s.into_string().unwrap())
                    .collect::<Vec<_>>()
            })
        };
        match norm(&["R=ref.fa", "I=in.bam"]) {
            Err(CliError::Usage(m)) => {
                assert!(
                    m.contains("R=ref.fa") && m.contains("HaplotypeCaller"),
                    "{m}"
                );
                assert!(!m.contains("NAME=value"), "{m}");
            }
            other => panic!("{other:?}"),
        }
        let d = Dir::new();
        let list = d.file("x.list", "a.bam\nb.bam\n");
        assert_eq!(
            norm(&["-L", &list, "-I", &list, "--sample-ploidy", "1"]).unwrap(),
            [
                "--intervals",
                list.as_str(),
                "--input",
                "a.bam",
                "--input",
                "b.bam",
                "--sample-ploidy",
                "1"
            ]
        );
        assert_eq!(
            norm(&[
                "-ploidy",
                "2",
                "--L",
                "chr1",
                "-AX",
                "QualByDepth",
                "--QUIET"
            ])
            .unwrap(),
            [
                "--sample-ploidy",
                "2",
                "--intervals",
                "chr1",
                "--annotations-to-exclude",
                "QualByDepth",
                "--QUIET",
                "true"
            ]
        );
        assert_eq!(norm(&["--version"]), Err(CliError::Version));
        assert_eq!(norm(&["-h"]), Err(CliError::Help));
    }

    #[test]
    fn resolve_fills_defaults() {
        let r = resolve(
            &os(&[
                "--INPUT",
                "a",
                "--INPUT",
                "b",
                "--FLOW_MODE",
                "true",
                "--BARCODE_TAG",
                "null",
            ]),
            MARKDUP_OPTIONS,
            Invocation::Picard,
        );
        let get = |n: &str| r.iter().find(|(l, _)| *l == n).unwrap().1.clone();
        assert_eq!(get("INPUT"), os(&["a", "b"]));
        assert_eq!(get("FLOW_MODE"), os(&["true"]));
        assert_eq!(get("BARCODE_TAG"), os(&[]));
        assert_eq!(get("COMPRESSION_LEVEL"), os(&["5"]));
        assert_eq!(get("TMP_DIR"), os(&[]));
        assert!(r
            .iter()
            .all(|(l, _)| *l != "help" && *l != "arguments_file"));
    }

    const WGSE_CANONICAL: &[&str] = &[
        "--INPUT",
        "in.bam",
        "--OUTPUT",
        "out.bam",
        "--METRICS_FILE",
        "m.txt",
        "--TMP_DIR",
        "t",
        "--VALIDATION_STRINGENCY",
        "SILENT",
        "--FLOW_MODE",
        "true",
    ];

    #[test]
    fn legacy_detection_matches_picard() {
        // All legacy: the legacy parser (names in any case, booleans by Boolean(String)).
        assert_eq!(
            norm(&[
                "I=in.bam",
                "o=out.bam",
                "Metrics_File=m.txt",
                "TMP_DIR=t",
                "VALIDATION_STRINGENCY=SILENT",
                "flow_mode=TRUE"
            ])
            .unwrap(),
            WGSE_CANONICAL
        );
        // Any dash argument: Barclay, where `I=in.bam` is a positional argument.
        let m = usage(&["I=in.bam", "-O", "out.bam"]);
        assert!(m.contains("I=in.bam"), "{m}");
        // A value containing `=` beside dash options stays Barclay.
        assert_eq!(
            norm(&[
                "--INPUT",
                "in.bam",
                "--PROGRAM_GROUP_COMMAND_LINE",
                "date=1/1"
            ])
            .unwrap(),
            [
                "--INPUT",
                "in.bam",
                "--PROGRAM_GROUP_COMMAND_LINE",
                "date=1/1"
            ]
        );
        // Legacy booleans: anything but `true` (any case) is false; Barclay's T is legacy false.
        assert_eq!(norm(&["FLOW_MODE=T"]).unwrap(), ["--FLOW_MODE", "false"]);
        assert_eq!(
            norm(&["--FLOW_MODE", "T"]).unwrap(),
            ["--FLOW_MODE", "true"]
        );
        // `NAME=` takes the next token.
        assert_eq!(
            norm(&["I=", "in.bam", "O=out.bam"]).unwrap(),
            ["--INPUT", "in.bam", "--OUTPUT", "out.bam"]
        );
        // Legacy has no Barclay special arguments and no positional arguments.
        assert!(usage(&["I=in.bam", "help=true"]).contains("HELP"));
        assert!(usage(&["I=in.bam", "extra"]).contains("extra"));
        // Legacy scalar twice.
        assert!(usage(&["O=a.bam", "OUTPUT=b.bam"]).contains("OUTPUT"));
    }

    #[test]
    fn multi_letter_short_names() {
        assert_eq!(
            norm(&["-PG_NAME", "x"]).unwrap(),
            ["--PROGRAM_GROUP_NAME", "x"]
        );
        assert_eq!(
            norm(&["-MAX_SEQS", "5"]).unwrap(),
            ["--MAX_SEQUENCES_FOR_DISK_READ_ENDS_MAP", "5"]
        );
        assert_eq!(
            norm(&["-use_jdk_deflater", "true"]).unwrap(),
            ["--USE_JDK_DEFLATER", "true"]
        );
        assert_eq!(
            norm(&[
                "-MAX_FILE_HANDLES=7",
                "-ASO",
                "coordinate",
                "--DS",
                "RANDOM"
            ])
            .unwrap(),
            [
                "--MAX_FILE_HANDLES_FOR_READ_ENDS_MAP",
                "7",
                "--ASSUME_SORT_ORDER",
                "coordinate",
                "--DUPLICATE_SCORING_STRATEGY",
                "RANDOM"
            ]
        );
        // Legacy short names, any case.
        assert_eq!(
            norm(&["pg_name=x", "use_jdk_inflater=TRUE"]).unwrap(),
            ["--PROGRAM_GROUP_NAME", "x", "--USE_JDK_INFLATER", "true"]
        );
        // Barclay names are case sensitive.
        assert!(usage(&["-pg_name", "x"]).contains("pg_name"));
        assert!(usage(&["--input", "x"]).contains("input"));
    }

    #[test]
    fn equals_forms() {
        for a in [
            &["--INPUT=a=b.bam"][..],
            &["-INPUT=a=b.bam"],
            &["-I=a=b.bam"],
            &["--I=a=b.bam"],
            &["-I", "a=b.bam"],
            &["INPUT=a=b.bam"],
        ] {
            assert_eq!(norm(a).unwrap(), ["--INPUT", "a=b.bam"], "{a:?}");
        }
        // Booleans: value-less, separate T/True/F/False (any case), or with `=`.
        assert_eq!(norm(&["--FLOW_MODE"]).unwrap(), ["--FLOW_MODE", "true"]);
        assert_eq!(
            norm(&["--FLOW_MODE", "-I", "x"]).unwrap(),
            ["--FLOW_MODE", "true", "--INPUT", "x"]
        );
        assert_eq!(
            norm(&["--FLOW_MODE", "f"]).unwrap(),
            ["--FLOW_MODE", "false"]
        );
        assert_eq!(
            norm(&["--FLOW_MODE=tRuE"]).unwrap(),
            ["--FLOW_MODE", "true"]
        );
        assert_eq!(
            norm(&["-FLOW_MODE=False"]).unwrap(),
            ["--FLOW_MODE", "false"]
        );
        assert!(usage(&["--FLOW_MODE=yes"]).contains("FLOW_MODE"));
        assert!(usage(&["--FLOW_MODE", "yes"]).contains("yes"));
        assert!(usage(&["--FLOW_MODE=null"]).contains("FLOW_MODE"));
        // A value is required and taken verbatim, even if it looks like an option.
        assert_eq!(
            norm(&["--FLOW_SKIP_FIRST_N_FLOWS", "-1"]).unwrap(),
            ["--FLOW_SKIP_FIRST_N_FLOWS", "-1"]
        );
        assert!(usage(&["-O"]).contains("-O"));
        // null: scalar → null; list → clears the values before it.
        assert_eq!(
            norm(&["-R", "null"]).unwrap(),
            ["--REFERENCE_SEQUENCE", "null"]
        );
        assert_eq!(
            norm(&[
                "--TMP_DIR",
                "a",
                "--COMMENT",
                "c",
                "--TMP_DIR",
                "null",
                "--TMP_DIR",
                "b"
            ])
            .unwrap(),
            ["--COMMENT", "c", "--TMP_DIR", "b"]
        );
        assert_eq!(
            norm(&["TMP_DIR=a", "TMP_DIR=null", "TMP_DIR=b"]).unwrap(),
            ["--TMP_DIR", "b"]
        );
        assert!(usage(&["QUIET=null"]).contains("QUIET"));
        // Scalars given twice (any spelling) are errors; lists repeat.
        assert!(usage(&["-O", "a", "--OUTPUT", "b"]).contains("OUTPUT"));
        assert!(usage(&["--FLOW_MODE", "--FLOW_MODE", "true"]).contains("FLOW_MODE"));
        assert_eq!(
            norm(&["-I", "a", "--INPUT", "b"]).unwrap(),
            ["--INPUT", "a", "--INPUT", "b"]
        );
        // Positional arguments, `--` and a lone `-`.
        assert_eq!(norm(&["-I", "a", "--"]).unwrap(), ["--INPUT", "a"]);
        assert!(usage(&["-I", "a", "--", "-O", "b"]).contains("-O"));
        assert!(usage(&["-I", "a", "-"]).contains('-'));
    }

    struct Dir(tempfile::TempDir);
    impl Dir {
        fn new() -> Self {
            Dir(tempfile::tempdir().unwrap())
        }
        fn file(&self, name: &str, text: &str) -> String {
            let p = self.0.path().join(name);
            std::fs::write(&p, text).unwrap();
            p.to_str().unwrap().to_string()
        }
    }

    #[test]
    fn arguments_file_tokens_prepended_like_barclay() {
        let d = Dir::new();
        let n = d.file("n.args", "--COMMENT C\n");
        let f = d.file(
            "f.txt",
            "# a comment\n\n-O out.bam   --COMMENT\tB\n#-M never.txt\n",
        );
        let g = d.file("g.txt", &format!("--COMMENT D\n--arguments_file {n}\n"));
        // Barclay puts the files' tokens before the command line (nested files first): the
        // order GATK gives the COMMENT list.
        assert_eq!(
            norm(&[
                "--COMMENT",
                "A",
                "--arguments_file",
                &f,
                "--COMMENT",
                "E",
                "--arguments_file",
                &g,
                "--arguments_file",
                &f
            ])
            .unwrap(),
            [
                "--COMMENT",
                "C",
                "--OUTPUT",
                "out.bam",
                "--COMMENT",
                "B",
                "--COMMENT",
                "D",
                "--COMMENT",
                "A",
                "--COMMENT",
                "E"
            ]
        );
        // A scalar in a file and on the line is given twice.
        assert!(usage(&["-O", "x.bam", "--arguments_file", &f]).contains("OUTPUT"));
        // No quoting; a `#` that is not the first character is a token.
        let q = d.file("q.txt", "--COMMENT \"a b\"\n");
        assert!(usage(&["--arguments_file", &q]).contains("b\""));
        let c = d.file("c.txt", "-O x.bam\n  # not a comment\n");
        assert!(usage(&["--arguments_file", &c]).contains('#'));
        // --help inside a file.
        let h = d.file("h.txt", "--help\n");
        assert_eq!(norm(&["--arguments_file", &h]), Err(CliError::Help));
        let missing = d.0.path().join("missing.txt");
        assert!(usage(&["--arguments_file", missing.to_str().unwrap()]).contains("missing.txt"));
        // Collection list files: a list value ending in .list/.args is the file's lines.
        let l = d.file("in.list", "  a.bam \n# no\n\nb.bam\n");
        assert_eq!(
            norm(&["-I", &l, "-O", "o.bam"]).unwrap(),
            ["--INPUT", "a.bam", "--INPUT", "b.bam", "--OUTPUT", "o.bam"]
        );
        // Legacy OPTIONS_FILE: in place, unknown names ignored, its scalars overridable.
        let o = d.file(
            "o.txt",
            "# legacy\nO=from_file.bam\nBOGUS=1\nTMP_DIR=t1\n\nopTIONS_file=NESTED\n",
        );
        let nested = d.file("nested.txt", "COMMENT=nested\n");
        let o = {
            let text = std::fs::read_to_string(&o)
                .unwrap()
                .replace("NESTED", &nested);
            d.file("o.txt", &text)
        };
        assert_eq!(
            norm(&["TMP_DIR=t0", &format!("OPTIONS_FILE={o}"), "O=line.bam"]).unwrap(),
            [
                "--TMP_DIR",
                "t0",
                "--OUTPUT",
                "line.bam",
                "--TMP_DIR",
                "t1",
                "--COMMENT",
                "nested"
            ]
        );
        // ...but not a scalar already set on the line.
        assert!(usage(&["O=line.bam", &format!("OPTIONS_FILE={o}")]).contains("O"));
        let s = d.file("s.txt", "FLOW_MODE true\n");
        assert!(usage(&[&format!("OPTIONS_FILE={s}")]).contains("FLOW_MODE true"));
    }

    #[test]
    fn unknown_option_named_in_error() {
        assert!(usage(&["-I", "a", "--NOT_AN_OPTION", "x"]).contains("NOT_AN_OPTION"));
        assert!(usage(&["-I", "a", "-NOPE=1"]).contains("NOPE"));
        assert!(usage(&["I=a", "NOT_AN_OPTION=x"]).contains("NOT_AN_OPTION"));
        // Barclay has no OPTIONS_FILE; legacy has no arguments_file.
        assert!(usage(&["--OPTIONS_FILE", "x"]).contains("OPTIONS_FILE"));
        assert!(usage(&["I=a", "arguments_file=x"]).contains("ARGUMENTS_FILE"));
    }

    #[test]
    fn help_and_version() {
        assert_eq!(norm(&["-h"]), Err(CliError::Help));
        assert_eq!(norm(&["-I", "x", "--help"]), Err(CliError::Help));
        assert_eq!(norm(&["--help", "true", "--version"]), Err(CliError::Help));
        assert_eq!(norm(&["--version"]), Err(CliError::Version));
        assert_eq!(
            norm(&["--help", "false", "-I", "x"]).unwrap(),
            ["--INPUT", "x"]
        );
        assert_eq!(
            norm(&["--showHidden", "-I", "x"]).unwrap(),
            ["--INPUT", "x"]
        );
        // Unknown options are reported first, as Barclay parses the whole line before --help.
        assert!(usage(&["--help", "--bogus"]).contains("bogus"));
    }

    #[test]
    fn rgatk_options_in_legacy_syntax() {
        assert_eq!(
            norm(&["I=in.bam", "RGATK_READ_ENDS_IN_RAM=3"]).unwrap(),
            ["--INPUT", "in.bam", "--RGATK_READ_ENDS_IN_RAM", "3"]
        );
    }

    /// Long and short names of tests/fixtures/cli/markdup-help.txt (`--LONG,-SHORT <Type>` lines)
    /// equal MARKDUP_OPTIONS minus the rgatk extensions.
    #[test]
    fn table_covers_gatk_help() {
        let help = include_str!("../../../tests/fixtures/cli/markdup-help.txt");
        let mut from_help: Vec<(String, Vec<String>)> = help
            .lines()
            .filter(|l| l.starts_with("--"))
            .map(|l| {
                let names = l.split([' ', '<']).next().unwrap();
                let mut it = names.split(',');
                let long = it.next().unwrap().trim_start_matches("--").to_string();
                let short = it.map(|s| s.trim_start_matches('-').to_string()).collect();
                (long, short)
            })
            .collect();
        from_help.sort();
        from_help.dedup();
        let mut from_table: Vec<(String, Vec<String>)> = MARKDUP_OPTIONS
            .iter()
            .filter(|o| o.class != OptionClass::Rgatk)
            .map(|o| {
                (
                    o.long.to_string(),
                    o.short.iter().map(|s| s.to_string()).collect(),
                )
            })
            .collect();
        from_table.sort();
        assert_eq!(from_help.len(), 52);
        assert_eq!(from_help, from_table);
        // Defaults: `Default value: X.` in each option's (wrapped) help block, GATK's view.
        let text = help.split_whitespace().collect::<Vec<_>>().join(" ");
        for o in MARKDUP_OPTIONS
            .iter()
            .filter(|o| o.class != OptionClass::Rgatk)
        {
            let start = text
                .find(&format!("--{}", o.long))
                .unwrap_or_else(|| panic!("{}", o.long));
            let block = &text[start + 2..];
            let block = &block[..block.find(" --").unwrap_or(block.len())];
            let gatk_default = block.split_once("Default value: ").map(|(_, rest)| {
                let end = rest.find(". ").unwrap_or(rest.trim_end_matches('.').len());
                &rest[..end]
            });
            let gatk_default = gatk_default.filter(|d| *d != "null");
            assert_eq!(
                o.default_value(Invocation::Gatk),
                gatk_default,
                "{}: {block}",
                o.long
            );
        }
        for o in MARKDUP_OPTIONS
            .iter()
            .filter(|o| o.class == OptionClass::Rgatk)
        {
            assert!(o.long.starts_with("RGATK_"), "{}", o.long);
        }
    }
}
