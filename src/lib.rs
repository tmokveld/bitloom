//! Sequence seeding and indexing primitives. Currently available: [`kmer`].
//!
//! Use [`kmer::DnaKmer`] for a single word and [`kmer::DnaKmers`] for a
//! rolling scan. Both work on byte slices without allocating. Positions
//! always refer to the original input, even when choosing a canonical strand.
#![forbid(unsafe_code)]

pub mod kmer;
