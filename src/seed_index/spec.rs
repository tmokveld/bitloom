use crate::kmer::{self, CodeScanner};
use crate::minimizer;
use crate::sample::Sample;
use crate::spaced::{self, Mask, StrandPolicy};
use crate::syncmer;
use core::fmt;

/// How to rank the k-mers of a [minimizer](crate::minimizer) window.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum MinimizerRule {
    /// Rank by the hash of the whole k-mer.
    Standard,
    /// Rank by the smallest hash of the parts of the k-mer.
    Modulo,
}

/// Which smallest s-mers keep a [syncmer](crate::syncmer).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum SyncmerRule {
    /// First or last.
    Closed,
    /// Middle.
    Open,
}

/// The scanner chosen by a [`SeedSpec`], before sampling.
/// Use the constructors of [`SeedSpec`] to check the parameters.
#[derive(Clone, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum SeedMethod {
    /// All overlapping words.
    Kmers { k: usize, canonical: bool },
    /// One selection per window of `w` k-mers, with consecutive equal starts merged.
    Minimizers {
        k: usize,
        w: usize,
        rule: MinimizerRule,
        canonical: bool,
    },
    /// Selection by s-mers within each k-mer.
    Syncmers {
        k: usize,
        s: usize,
        rule: SyncmerRule,
        canonical: bool,
    },
    /// One mask. `None` reads the forward strand, `Some` selects canonical words.
    Spaced {
        mask: Mask,
        policy: Option<StrandPolicy>,
    },
}

/// Everything needed to repeat a scan. Keys use [`AcgtMsb`](crate::format::AcgtMsb).
///
/// Equality compares settings, including the rule even when two rules happen to
/// give the same words. Masks compare by their kept positions and span.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct SeedSpec {
    method: SeedMethod,
    sample: Option<Sample>,
}

impl SeedSpec {
    fn new(method: SeedMethod) -> Self {
        Self {
            method,
            sample: None,
        }
    }

    /// All forward k-mers. Returns an error unless `k` is in `1..=32`.
    pub fn kmers(k: usize) -> Result<Self, kmer::Error> {
        Self::words(k, false)
    }

    /// All canonical k-mers. Returns an error unless `k` is in `1..=32`.
    pub fn canonical_kmers(k: usize) -> Result<Self, kmer::Error> {
        Self::words(k, true)
    }

    pub(super) fn words(k: usize, canonical: bool) -> Result<Self, kmer::Error> {
        CodeScanner::new(k)?;
        Ok(Self::new(SeedMethod::Kmers { k, canonical }))
    }

    /// Forward minimizers. The lengths must be valid for [`minimizer`].
    pub fn minimizers(k: usize, w: usize, rule: MinimizerRule) -> Result<Self, minimizer::Error> {
        Self::least(k, w, rule, false)
    }

    /// Canonical minimizers. The lengths must be valid for [`minimizer`].
    pub fn canonical_minimizers(
        k: usize,
        w: usize,
        rule: MinimizerRule,
    ) -> Result<Self, minimizer::Error> {
        Self::least(k, w, rule, true)
    }

    pub(super) fn least(
        k: usize,
        w: usize,
        rule: MinimizerRule,
        canonical: bool,
    ) -> Result<Self, minimizer::Error> {
        minimizer::validate(k, w)?;
        Ok(Self::new(SeedMethod::Minimizers {
            k,
            w,
            rule,
            canonical,
        }))
    }

    /// Forward syncmers. The lengths must be valid for the rule in [`syncmer`].
    pub fn syncmers(k: usize, s: usize, rule: SyncmerRule) -> Result<Self, syncmer::Error> {
        Self::parts(k, s, rule, false)
    }

    /// Canonical syncmers. The lengths must be valid for the rule in [`syncmer`].
    pub fn canonical_syncmers(
        k: usize,
        s: usize,
        rule: SyncmerRule,
    ) -> Result<Self, syncmer::Error> {
        Self::parts(k, s, rule, true)
    }

    pub(super) fn parts(
        k: usize,
        s: usize,
        rule: SyncmerRule,
        canonical: bool,
    ) -> Result<Self, syncmer::Error> {
        syncmer::validate(k, s, rule == SyncmerRule::Open)?;
        Ok(Self::new(SeedMethod::Syncmers {
            k,
            s,
            rule,
            canonical,
        }))
    }

    /// Forward spaced words. Returns the errors of [`Mask::new`].
    pub fn spaced(pattern: impl AsRef<[u8]>) -> Result<Self, spaced::Error> {
        Ok(Self::new(SeedMethod::Spaced {
            mask: Mask::new(pattern)?,
            policy: None,
        }))
    }

    /// Canonical spaced words. Returns the errors of [`Mask::new`].
    pub fn canonical_spaced(
        pattern: impl AsRef<[u8]>,
        policy: StrandPolicy,
    ) -> Result<Self, spaced::Error> {
        Ok(Self::new(SeedMethod::Spaced {
            mask: Mask::new(pattern)?,
            policy: Some(policy),
        }))
    }

    /// Apply `sample` to the selected keys on both build and lookup. Replaces
    /// an earlier sample. Samples compare by the hash limit they impose.
    #[must_use]
    pub fn sample(mut self, sample: Sample) -> Self {
        self.sample = Some(sample);
        self
    }

    /// The scanner settings.
    pub fn method(&self) -> &SeedMethod {
        &self.method
    }

    /// The filter on selected keys, if any.
    pub fn sampling(&self) -> Option<Sample> {
        self.sample
    }

    /// Whether a sequence and its reverse complement have the same keys.
    pub(super) fn is_canonical(&self) -> bool {
        match &self.method {
            SeedMethod::Kmers { canonical, .. }
            | SeedMethod::Minimizers { canonical, .. }
            | SeedMethod::Syncmers { canonical, .. } => *canonical,
            SeedMethod::Spaced { policy, .. } => policy.is_some(),
        }
    }

    /// Number of bases in a key. Equivalent to [`weight`](Self::weight).
    pub fn k(&self) -> usize {
        self.weight()
    }

    /// Number of bases encoded in each key, counting only kept positions.
    pub fn weight(&self) -> usize {
        match &self.method {
            SeedMethod::Kmers { k, .. }
            | SeedMethod::Minimizers { k, .. }
            | SeedMethod::Syncmers { k, .. } => *k,
            SeedMethod::Spaced { mask, .. } => mask.weight(),
        }
    }

    /// Number of input positions covered by a seed, including any skipped
    /// positions at either end of a mask. For a minimizer this is the length
    /// of the selected k-mer, even when the selection window is wider.
    ///
    /// ```
    /// use bitloom::seed_index::SeedSpec;
    /// let spec = SeedSpec::spaced("1101")?;
    /// assert_eq!((spec.weight(), spec.span()), (3, 4));
    /// # Ok::<(), bitloom::spaced::Error>(())
    /// ```
    pub fn span(&self) -> usize {
        match &self.method {
            SeedMethod::Spaced { mask, .. } => mask.span(),
            _ => self.weight(),
        }
    }

    /// Number of bases that decide together which seed is selected. For a minimizer these are
    /// the `k + w - 1` of a window, for all other seeds their own [`span`](Self::span).
    ///
    /// ```
    /// use bitloom::seed_index::{MinimizerRule, SeedSpec};
    /// let spec = SeedSpec::canonical_minimizers(21, 11, MinimizerRule::Modulo)?;
    /// assert_eq!((spec.span(), spec.window()), (21, 31));
    /// # Ok::<(), bitloom::minimizer::Error>(())
    /// ```
    pub fn window(&self) -> usize {
        match self.method {
            SeedMethod::Minimizers { k, w, .. } => k + w - 1,
            _ => self.span(),
        }
    }
}

impl fmt::Display for SeedSpec {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let strand = |canonical| if canonical { "canonical" } else { "forward" };
        match &self.method {
            SeedMethod::Kmers { k, canonical } => {
                write!(f, "{} k-mers (k={k})", strand(*canonical))?
            }
            SeedMethod::Minimizers {
                k,
                w,
                rule,
                canonical,
            } => write!(
                f,
                "{} minimizers (k={k}, w={w}, {rule:?})",
                strand(*canonical)
            )?,
            SeedMethod::Syncmers {
                k,
                s,
                rule,
                canonical,
            } => write!(
                f,
                "{} syncmers (k={k}, s={s}, {rule:?})",
                strand(*canonical)
            )?,
            SeedMethod::Spaced { mask, policy: None } => write!(f, "forward mask {mask}")?,
            SeedMethod::Spaced {
                mask,
                policy: Some(policy),
            } => write!(f, "canonical mask {mask} ({policy:?})")?,
        }
        if let Some(sample) = self.sample {
            write!(f, ", sample with hash at most {}", sample.limit())?;
        }
        Ok(())
    }
}
