//! Version 1 of the prefix in the metadata of ordinary postings. All numbers
//! are little-endian. The version includes AcgtMsb, the selection hash,
//! the rules for ties and repeats, and the sample hash.
//!
//! | Bytes | Meaning |
//! |---:|---|
//! | 8 | Magic |
//! | 4 | Version |
//! | 1 | Method and rule |
//! | 1 | Strand choice |
//! | 1 | Number of bases per key, also checked against the postings |
//! | 1 | Zero |
//! | 8 | Window, s-mer length, mask span, or zero for k-mers |
//! | 8 | Inclusive sample limit, zero for no sample |
//! | span | ASCII 0 and 1 for a mask only |
//!
//! The rest belongs to the caller.

use super::{MinimizerRule, SeedIndex, SeedMethod, SeedSpec, SyncmerRule};
use crate::kmer::DnaKmer;
use crate::postings::{self, Postings};
use crate::sample::Sample;
use crate::spaced::StrandPolicy;
use core::fmt;
use std::io::{self, Read, Write};

const MAGIC: &[u8; 8] = b"bitseed\0";
const VERSION: u32 = 1;
const HEADER: usize = 32;

const KMERS: u8 = 1;
const STANDARD: u8 = 2;
const MODULO: u8 = 3;
const CLOSED: u8 = 4;
const OPEN: u8 = 5;
const SPACED: u8 = 6;

const FORWARD: u8 = 0;
const CANONICAL: u8 = 1; // Both for masks
const EITHER: u8 = 2;

/// Why a [`SeedIndex`] could not be loaded.
#[derive(Debug)]
#[non_exhaustive]
pub enum ReadError {
    /// The postings reader failed, including an I/O or checksum error.
    Postings(postings::ReadError),
    /// No seed specification at the start of the metadata.
    MissingSpec,
    /// The seed specification has an unsupported version.
    Version(u32),
    /// Incomplete or invalid settings, or a different key length in the postings.
    InvalidSpec,
    /// The index was built with different settings than requested.
    Mismatch { expected: SeedSpec, found: SeedSpec },
}

impl From<postings::ReadError> for ReadError {
    fn from(error: postings::ReadError) -> Self {
        Self::Postings(error)
    }
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Postings(error) => error.fmt(f),
            Self::MissingSpec => f.write_str("the postings have no seed specification"),
            Self::Version(version) => write!(f, "unsupported seed specification version {version}"),
            Self::InvalidSpec => f.write_str("the seed specification is invalid"),
            Self::Mismatch { expected, found } => write!(
                f,
                "incompatible seed configuration, expected {expected}, found {found}"
            ),
        }
    }
}

impl core::error::Error for ReadError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Postings(error) => Some(error),
            _ => None,
        }
    }
}

impl SeedIndex {
    /// Write ordinary postings with the scan settings and your `metadata`.
    /// To replace a file safely, see [`Postings::write_to`].
    ///
    /// # Errors
    /// Returns the first error of `output`.
    pub fn write_to(&self, output: impl Write, metadata: &[u8]) -> io::Result<()> {
        let mut bytes = self.spec.encode();
        bytes.extend_from_slice(metadata);
        self.postings.write_to(output, &bytes)
    }

    /// Load one index and return the caller's metadata unchanged. Leaves any
    /// following indexes in the stream.
    ///
    /// # Errors
    /// Returns a [`ReadError`] for invalid postings or missing, invalid or
    /// unsupported settings. Never guesses how raw postings were built.
    pub fn read_from(mut input: impl Read) -> Result<(Self, Vec<u8>), ReadError> {
        Self::read(&mut input, None)
    }

    /// Like [`read_from`](Self::read_from), requiring exactly `expected`.
    ///
    /// # Errors
    /// Also returns [`ReadError::Mismatch`] if the settings differ. This check
    /// runs after reading and checking the metadata, before reading any tables.
    /// On failure the stream may be partway through the index.
    pub fn read_from_checked(
        mut input: impl Read,
        expected: &SeedSpec,
    ) -> Result<(Self, Vec<u8>), ReadError> {
        Self::read(&mut input, Some(expected))
    }

    fn read(
        input: &mut dyn Read,
        expected: Option<&SeedSpec>,
    ) -> Result<(Self, Vec<u8>), ReadError> {
        let (postings, (spec, metadata)) =
            Postings::read_with(input, |k, bytes| SeedSpec::split(bytes, 0, k, expected))?;
        Ok((Self { spec, postings }, metadata))
    }
}

impl SeedSpec {
    /// Read the settings that begin at `start` of the metadata, and compare them. Returns
    /// what follows them.
    pub(super) fn split(
        mut bytes: Vec<u8>,
        start: usize,
        k: usize,
        expected: Option<&Self>,
    ) -> Result<(Self, Vec<u8>), ReadError> {
        let (spec, prefix) = Self::decode(&bytes[start..], k)?;
        if let Some(expected) = expected
            && expected != &spec
        {
            return Err(ReadError::Mismatch {
                expected: expected.clone(),
                found: spec,
            });
        }
        bytes.drain(..start + prefix);
        Ok((spec, bytes))
    }

    pub(super) fn encode(&self) -> Vec<u8> {
        let strand = |canonical| if canonical { CANONICAL } else { FORWARD };
        let (kind, strands, parameter) = match self.method() {
            SeedMethod::Kmers { canonical, .. } => (KMERS, strand(*canonical), 0),
            SeedMethod::Minimizers {
                w, rule, canonical, ..
            } => {
                let kind = match rule {
                    MinimizerRule::Standard => STANDARD,
                    MinimizerRule::Modulo => MODULO,
                };
                (kind, strand(*canonical), *w)
            }
            SeedMethod::Syncmers {
                s, rule, canonical, ..
            } => {
                let kind = match rule {
                    SyncmerRule::Closed => CLOSED,
                    SyncmerRule::Open => OPEN,
                };
                (kind, strand(*canonical), *s)
            }
            SeedMethod::Spaced { mask, policy } => {
                let strands = match policy {
                    None => FORWARD,
                    Some(StrandPolicy::Both) => CANONICAL,
                    Some(StrandPolicy::Either) => EITHER,
                };
                (SPACED, strands, mask.span())
            }
        };
        let mut bytes = Vec::with_capacity(HEADER);
        bytes.extend_from_slice(MAGIC);
        bytes.extend_from_slice(&VERSION.to_le_bytes());
        bytes.extend_from_slice(&[kind, strands, self.k() as u8, 0]);
        bytes.extend_from_slice(&(parameter as u64).to_le_bytes());
        bytes.extend_from_slice(&self.sampling().map_or(0, Sample::limit).to_le_bytes());
        if let SeedMethod::Spaced { mask, .. } = self.method() {
            bytes.resize(HEADER + mask.span(), b'0');
            for &offset in mask.offsets() {
                bytes[HEADER + offset] = b'1';
            }
        }
        bytes
    }

    fn decode(bytes: &[u8], k: usize) -> Result<(Self, usize), ReadError> {
        use ReadError::InvalidSpec;
        let rest = bytes.strip_prefix(MAGIC).ok_or(ReadError::MissingSpec)?;
        let (version, _) = rest.split_first_chunk::<4>().ok_or(InvalidSpec)?;
        let version = u32::from_le_bytes(*version);
        if version != VERSION {
            return Err(ReadError::Version(version));
        }
        let (header, rest) = bytes.split_first_chunk::<HEADER>().ok_or(InvalidSpec)?;
        let [kind, strands, width, reserved] = header[12..16].try_into().unwrap();
        if usize::from(width) != k || reserved != 0 {
            return Err(InvalidSpec);
        }
        let parameter = u64::from_le_bytes(header[16..24].try_into().unwrap());
        let parameter = usize::try_from(parameter).map_err(|_| InvalidSpec)?;
        let limit = u64::from_le_bytes(header[24..32].try_into().unwrap());
        let mut prefix = HEADER;
        let mut spec = match (kind, strands) {
            (KMERS, FORWARD | CANONICAL) if parameter == 0 => {
                Self::words(k, strands == CANONICAL).map_err(|_| InvalidSpec)?
            }
            (STANDARD | MODULO, FORWARD | CANONICAL) => {
                let rule = if kind == STANDARD {
                    MinimizerRule::Standard
                } else {
                    MinimizerRule::Modulo
                };
                Self::window(k, parameter, rule, strands == CANONICAL).map_err(|_| InvalidSpec)?
            }
            (CLOSED | OPEN, FORWARD | CANONICAL) => {
                let rule = if kind == CLOSED {
                    SyncmerRule::Closed
                } else {
                    SyncmerRule::Open
                };
                Self::parts(k, parameter, rule, strands == CANONICAL).map_err(|_| InvalidSpec)?
            }
            (SPACED, _) => {
                let pattern = rest.get(..parameter).ok_or(InvalidSpec)?;
                // Bound the allocation in Mask::new even for a fabricated prefix.
                if !pattern.iter().all(|b| matches!(b, b'0' | b'1'))
                    || pattern.iter().filter(|&&b| b == b'1').count() != k
                    || k > DnaKmer::MAX_K
                {
                    return Err(InvalidSpec);
                }
                prefix += pattern.len();
                match strands {
                    FORWARD => Self::spaced(pattern),
                    CANONICAL => Self::canonical_spaced(pattern, StrandPolicy::Both),
                    EITHER => Self::canonical_spaced(pattern, StrandPolicy::Either),
                    _ => return Err(InvalidSpec),
                }
                .map_err(|_| InvalidSpec)?
            }
            _ => return Err(InvalidSpec),
        };
        if limit != 0 {
            spec = spec.sample(Sample::from_limit(limit).ok_or(InvalidSpec)?);
        }
        Ok((spec, prefix))
    }
}
