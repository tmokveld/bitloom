use super::Error;
use crate::kmer::{self, DnaKmer};
use core::fmt;
use core::str::FromStr;

/// The offsets a spaced word keeps from each window.
///
/// Write one character per position of the window: `1` keeps the base, `0`
/// or `*` skips it. A mask keeps 1 to 32 bases. Its span is unlimited and
/// includes skipped positions at either end.
///
/// ```
/// use bitloom::spaced::Mask;
/// let mask: Mask = "1101".parse()?;
/// assert_eq!((mask.span(), mask.weight()), (4, 3));
/// assert_eq!(mask.offsets(), [0, 1, 3]);
/// let word = mask.encode(b"ACNT")?;
/// assert_eq!(word.to_string(), "ACT");
/// assert_eq!(mask.decode(word).unwrap(), "AC-T");
/// # Ok::<(), bitloom::spaced::Error>(())
/// ```
#[derive(Clone, Debug, Eq, Hash, PartialEq)]
pub struct Mask {
    offsets: Box<[usize]>,
    span: usize,
}

impl Mask {
    /// Parse a mask.
    ///
    /// # Errors
    /// Returns [`Error::EmptyMask`], the first [`Error::InvalidMask`]
    /// character, [`Error::NoBases`] if every position is skipped or
    /// [`Error::TooManyBases`] if more than 32 are kept.
    pub fn new(pattern: impl AsRef<[u8]>) -> Result<Self, Error> {
        let pattern = pattern.as_ref();
        if pattern.is_empty() {
            return Err(Error::EmptyMask);
        }
        let mut offsets = Vec::new();
        for (position, &byte) in pattern.iter().enumerate() {
            match byte {
                b'1' => offsets.push(position),
                b'0' | b'*' => {}
                _ => return Err(Error::InvalidMask { position, byte }),
            }
        }
        match offsets.len() {
            0 => Err(Error::NoBases),
            1..=DnaKmer::MAX_K => Ok(Self {
                offsets: offsets.into(),
                span: pattern.len(),
            }),
            weight => Err(Error::TooManyBases { weight }),
        }
    }

    /// Length of the window, including skipped positions.
    pub fn span(&self) -> usize {
        self.span
    }

    /// Number of kept bases, the length of each spaced word.
    pub fn weight(&self) -> usize {
        self.offsets.len()
    }

    /// Kept positions in increasing order.
    pub fn offsets(&self) -> &[usize] {
        &self.offsets
    }

    /// The mask read from its other end.
    #[must_use]
    pub fn reversed(&self) -> Self {
        let mirror = |&offset: &usize| self.span - 1 - offset;
        Self {
            offsets: self.offsets.iter().rev().map(mirror).collect(),
            span: self.span,
        }
    }

    /// Whether the mask equals its reverse. Both strands of a window then
    /// keep the same input bases.
    pub fn is_symmetric(&self) -> bool {
        let ends = self.offsets.iter().zip(self.offsets.iter().rev());
        ends.into_iter().all(|(a, b)| a + b == self.span - 1)
    }

    /// The kept bases of one window. Skipped positions are not inspected.
    ///
    /// # Errors
    /// Returns [`Error::WindowLength`] unless the window has [`Self::span`]
    /// bytes, otherwise [`Error::InvalidBase`] at the first kept position
    /// that is not A, C, G or T.
    pub fn encode(&self, window: &[u8]) -> Result<DnaKmer, Error> {
        if window.len() != self.span {
            return Err(Error::WindowLength {
                len: window.len(),
                span: self.span,
            });
        }
        let kept: Vec<u8> = self.offsets.iter().map(|&i| window[i]).collect();
        DnaKmer::encode(&kept).map_err(|error| match error {
            kmer::Error::InvalidBase { position, byte } => Error::InvalidBase {
                position: self.offsets[position],
                byte,
            },
            _ => unreachable!("the weight is a valid length"),
        })
    }

    /// The word spread over the span, with `-` at skipped positions, or
    /// `None` if its length is not [`Self::weight`]. For a bare code, call
    /// [`DnaKmer::from_code`] first.
    pub fn decode(&self, word: DnaKmer) -> Option<String> {
        if word.k() != self.weight() {
            return None;
        }
        let mut text = vec!['-'; self.span];
        for (i, &offset) in self.offsets.iter().enumerate() {
            text[offset] = word.base(i)?.into();
        }
        Some(text.into_iter().collect())
    }
}

impl FromStr for Mask {
    type Err = Error;

    fn from_str(pattern: &str) -> Result<Self, Error> {
        Self::new(pattern)
    }
}

/// `1` for kept and `0` for skipped positions.
impl fmt::Display for Mask {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let mut text = vec!['0'; self.span];
        for &offset in &self.offsets {
            text[offset] = '1';
        }
        f.pad(&text.into_iter().collect::<String>())
    }
}
