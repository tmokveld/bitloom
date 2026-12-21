//! Pack reusable DNA records with [`dna`] or scan ASCII directly with [`kmer`].
//!
//! Use [`kmer::DnaKmer`] for a single word and [`kmer::DnaKmers`] for a
//! resumable rolling scan. For repeated whole-record scans, reuse a
//! [`kmer::DnaKmerScanner`]. The optional `simd` feature accelerates its
//! block processing on supported targets. All three work without heap
//! allocation. Positions always refer to the original input.
#![forbid(unsafe_code)]

pub mod dna;
pub mod kmer;
