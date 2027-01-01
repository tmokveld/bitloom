//! Version 1 of the prefix in the metadata of ordinary postings. It comes before the settings
//! of the seeds, so a reader of seed indexes does not find these and refuses the file. All
//! numbers are little-endian. The version includes what the digest is computed from.
//!
//! | Bytes | Meaning |
//! |---:|---|
//! | 8 | Magic |
//! | 4 | Version |
//! | 4 | Links: 1 between segments, which are the records, 2 between strands, which are the records |
//! | 8 | Most walks of a start that is not skipped |
//! | 8 | Number of skipped starts |
//! | 8 | Digest of the graph |
//!
//! Then come the settings of the seeds and what belongs to the caller.

use super::GraphSeedIndex;
use crate::postings::{self, Postings};
use crate::seed_index::{self, SeedIndex, SeedSpec};
use crate::segments::{self, Segments};
use core::fmt;
use std::io::{self, Read, Write};

const MAGIC: &[u8; 8] = b"bitwalk\0";
const VERSION: u32 = 1;
const HEADER: usize = 40;

/// Links between segments that are read forward.
const FORWARD: u32 = 1;
/// Links between strands. Seeds are canonical, and a strand has an even number or the one behind
/// that of its reverse complement.
const STRANDS: u32 = 2;

/// Why a [`GraphSeedIndex`] could not be loaded.
#[derive(Debug)]
#[non_exhaustive]
pub enum ReadError {
    /// The postings or the settings of the seeds are at fault, or these are not the expected
    /// ones.
    Seeds(seed_index::ReadError),
    /// The postings do not come from a graph.
    MissingGraph,
    /// The description of the graph has an unsupported version.
    Version(u32),
    /// The description of the graph is incomplete or invalid.
    InvalidGraph,
    /// The index was built from another graph than the one it is compared with.
    OtherGraph,
    /// The graph to compare with is not sound.
    Segments(segments::Error),
}

impl From<seed_index::ReadError> for ReadError {
    fn from(error: seed_index::ReadError) -> Self {
        Self::Seeds(error)
    }
}

impl From<postings::ReadError> for ReadError {
    fn from(error: postings::ReadError) -> Self {
        Self::Seeds(error.into())
    }
}

impl From<segments::Error> for ReadError {
    fn from(error: segments::Error) -> Self {
        Self::Segments(error)
    }
}

impl fmt::Display for ReadError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Seeds(error) => error.fmt(f),
            Self::MissingGraph => f.write_str("the postings have no description of a graph"),
            Self::Version(version) => {
                write!(
                    f,
                    "unsupported version {version} of the description of a graph"
                )
            }
            Self::InvalidGraph => f.write_str("the description of the graph is invalid"),
            Self::OtherGraph => f.write_str("the index was built from another graph"),
            Self::Segments(error) => error.fmt(f),
        }
    }
}

impl core::error::Error for ReadError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Seeds(error) => Some(error),
            Self::Segments(error) => Some(error),
            _ => None,
        }
    }
}

impl GraphSeedIndex {
    /// Write ordinary postings with a description of the graph, the settings of the seeds and
    /// your `metadata`. The graph itself is not saved. To replace a file safely, see
    /// [`Postings::write_to`].
    ///
    /// # Errors
    /// Returns the first error of `output`.
    pub fn write_to(&self, output: impl Write, metadata: &[u8]) -> io::Result<()> {
        let mut bytes = Vec::with_capacity(HEADER);
        bytes.extend_from_slice(MAGIC);
        bytes.extend_from_slice(&VERSION.to_le_bytes());
        let links = if self.both { STRANDS } else { FORWARD };
        bytes.extend_from_slice(&links.to_le_bytes());
        for number in [self.max_walks.into(), self.skipped, self.digest] {
            bytes.extend_from_slice(&u64::to_le_bytes(number));
        }
        bytes.extend(self.spec().encode());
        bytes.extend_from_slice(metadata);
        self.postings().write_to(output, &bytes)
    }

    /// Load one index and return the caller's metadata unchanged. Leaves any following indexes
    /// in the stream.
    ///
    /// # Errors
    /// Returns a [`ReadError`] for invalid postings, and if the description of the graph or the
    /// settings of the seeds are missing, invalid or not supported.
    pub fn read_from(mut input: impl Read) -> Result<(Self, Vec<u8>), ReadError> {
        Self::read(&mut input, None)
    }

    /// Like [`read_from`](Self::read_from), requiring exactly the settings `spec` and an index
    /// of `graph`: the same numbers, bases and links, and both strands in either or in neither.
    /// Upper or lower case, packing, and the order and repetition of links make no difference.
    /// The limit on walks is not compared. Look at [`max_walks`](Self::max_walks) if it matters.
    ///
    /// # Errors
    /// Also returns [`ReadError::Segments`] if `graph` is not sound, before reading anything.
    /// Returns [`ReadError::OtherGraph`], or [`Mismatch`](seed_index::ReadError::Mismatch) in
    /// [`ReadError::Seeds`], after reading and checking the metadata, before reading any
    /// tables. On failure the stream may be partway through the index.
    pub fn read_from_checked(
        mut input: impl Read,
        spec: &SeedSpec,
        graph: &Segments<'_>,
    ) -> Result<(Self, Vec<u8>), ReadError> {
        let graph = (graph.has_both(), graph.digest()?);
        Self::read(&mut input, Some((spec, graph)))
    }

    fn read(
        input: &mut dyn Read,
        expected: Option<(&SeedSpec, (bool, u64))>,
    ) -> Result<(Self, Vec<u8>), ReadError> {
        let (postings, (head, spec, metadata)) = Postings::read_with(input, |k, bytes| {
            let head = Head::decode(&bytes)?;
            let wanted = expected.map(|expected| expected.0);
            let (spec, metadata) = SeedSpec::split(bytes, HEADER, k, wanted)?;
            if expected.is_some_and(|expected| expected.1 != (head.both, head.digest)) {
                return Err(ReadError::OtherGraph);
            }
            if head.both && !spec.is_canonical() {
                return Err(ReadError::InvalidGraph);
            }
            Ok((head, spec, metadata))
        })?;
        let index = Self {
            seeds: SeedIndex { spec, postings },
            both: head.both,
            max_walks: head.max_walks,
            skipped: head.skipped,
            digest: head.digest,
        };
        Ok((index, metadata))
    }
}

struct Head {
    both: bool,
    max_walks: u32,
    skipped: u64,
    digest: u64,
}

impl Head {
    fn decode(bytes: &[u8]) -> Result<Self, ReadError> {
        use ReadError::InvalidGraph;
        let rest = bytes.strip_prefix(MAGIC).ok_or(ReadError::MissingGraph)?;
        let (version, _) = rest.split_first_chunk::<4>().ok_or(InvalidGraph)?;
        let version = u32::from_le_bytes(*version);
        if version != VERSION {
            return Err(ReadError::Version(version));
        }
        let header = bytes.first_chunk::<HEADER>().ok_or(InvalidGraph)?;
        let links = u32::from_le_bytes(header[12..16].try_into().unwrap());
        let number = |at: usize| u64::from_le_bytes(header[at..at + 8].try_into().unwrap());
        let max_walks = u32::try_from(number(16)).map_err(|_| InvalidGraph)?;
        if ![FORWARD, STRANDS].contains(&links) || max_walks == 0 {
            return Err(InvalidGraph);
        }
        Ok(Self {
            both: links == STRANDS,
            max_walks,
            skipped: number(24),
            digest: number(32),
        })
    }
}
