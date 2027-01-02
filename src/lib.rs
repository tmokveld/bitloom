//! Pack reusable DNA records with [`dna`], scan contiguous words with
//! [`kmer`] and gapped words with [`spaced`], or select some of the words with
//! [`minimizer`], [`syncmer`] or [`sample`]. Look up where any of them occur with
//! [`postings`], keep the scan settings with the postings using [`seed_index`],
//! or find patterns of any length with [`fm`]. For a sequence graph in
//! [`segments`], index its seeds with [`seed_index::graph`] or find patterns
//! of any length with [`fm::graph`].
//!
//! Use [`kmer::DnaKmer`] for a single word and [`kmer::DnaKmers`] for a
//! resumable rolling scan. For whole records, use a
//! [`kmer::DnaKmerScanner`], a [`kmer::CodeScanner`] for bare codes in any
//! [`format`](mod@format) or a [`spaced::SpacedScanner`] for one or more
//! masks. All of them read ASCII and packed records alike. The optional
//! `simd` feature uses vector instructions. It speeds up packing, minimizers,
//! syncmers and scans of ASCII records and of masks. Positions always refer to
//! the original input.
#![forbid(unsafe_code)]

mod block;
pub mod dna;
mod file;
pub mod fm;
pub mod format;
pub mod hash;
pub mod kmer;
pub mod minimizer;
pub mod postings;
mod records;
pub mod sample;
pub mod seed_index;
pub mod segments;
mod select;
pub mod spaced;
mod suffix;
pub mod syncmer;
mod window;

/// The examples of these pages, which run as tests.
#[cfg(doctest)]
mod proofs {
    #[doc = include_str!("../docs/proofs/gaps.md")]
    mod gaps {}
    #[doc = include_str!("../docs/proofs/graph.md")]
    mod graph {}
    #[doc = include_str!("../docs/proofs/patterns.md")]
    mod patterns {}
    #[doc = include_str!("../docs/proofs/strands.md")]
    mod strands {}
}

/// The instructions this build packs and extracts with, such as `neon`,
/// `ssse3`, `sse2` or `simd128`, and `portable` without the `simd` feature
/// or on other targets. The choice is made at compile time.
pub const fn backend() -> &'static str {
    if !dna::VECTORS {
        "portable"
    } else if cfg!(target_arch = "aarch64") {
        "neon"
    } else if cfg!(target_feature = "simd128") {
        "simd128"
    } else if cfg!(target_feature = "ssse3") {
        "ssse3"
    } else {
        "sse2"
    }
}
