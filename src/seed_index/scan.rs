//! Prepare one scanner per builder or query. Both use exactly the same projection to keys.

use super::{MinimizerRule, SeedMethod, SeedSpec, SyncmerRule};
use crate::dna::Record;
use crate::kmer::{CodeScanner, Strand};
use crate::minimizer::{CanonicalMinimizerScanner, MinimizerScanner};
use crate::sample::Sample;
use crate::spaced::{SpacedScanner, StrandPolicy};
use crate::syncmer::{CanonicalSyncmerScanner, SyncmerScanner};

#[derive(Debug)]
pub(super) enum Scanner {
    Kmers(CodeScanner, bool),
    Minimizers(MinimizerScanner),
    CanonicalMinimizers(CanonicalMinimizerScanner),
    Syncmers(SyncmerScanner),
    CanonicalSyncmers(CanonicalSyncmerScanner),
    Spaced(SpacedScanner, Option<StrandPolicy>),
}

impl Scanner {
    pub(super) fn new(spec: &SeedSpec) -> Self {
        // Only the checked constructors of SeedSpec make these settings, also when reading.
        match *spec.method() {
            SeedMethod::Kmers { k, canonical } => {
                Self::Kmers(CodeScanner::new(k).unwrap(), canonical)
            }
            SeedMethod::Minimizers {
                k,
                w,
                rule,
                canonical,
            } => {
                if canonical {
                    let new = match rule {
                        MinimizerRule::Standard => CanonicalMinimizerScanner::new,
                        MinimizerRule::Modulo => CanonicalMinimizerScanner::modulo,
                    };
                    Self::CanonicalMinimizers(new(k, w).unwrap())
                } else {
                    let new = match rule {
                        MinimizerRule::Standard => MinimizerScanner::new,
                        MinimizerRule::Modulo => MinimizerScanner::modulo,
                    };
                    Self::Minimizers(new(k, w).unwrap())
                }
            }
            SeedMethod::Syncmers {
                k,
                s,
                rule,
                canonical,
            } => {
                if canonical {
                    let new = match rule {
                        SyncmerRule::Closed => CanonicalSyncmerScanner::closed,
                        SyncmerRule::Open => CanonicalSyncmerScanner::open,
                    };
                    Self::CanonicalSyncmers(new(k, s).unwrap())
                } else {
                    let new = match rule {
                        SyncmerRule::Closed => SyncmerScanner::closed,
                        SyncmerRule::Open => SyncmerScanner::open,
                    };
                    Self::Syncmers(new(k, s).unwrap())
                }
            }
            SeedMethod::Spaced { ref mask, policy } => Self::Spaced(
                SpacedScanner::from_masks(vec![mask.clone()]).unwrap(),
                policy,
            ),
        }
    }

    pub(super) fn scan(
        &mut self,
        record: Record<'_>,
        sample: Option<Sample>,
        mut visit: impl FnMut(usize, u64, Strand),
    ) {
        let mut emit = |start, key, strand| {
            if sample.is_none_or(|sample| sample.keeps(key)) {
                visit(start, key, strand);
            }
        };
        match self {
            Self::Kmers(scanner, false) => {
                scanner.scan(record, |i, key| emit(i, key, Strand::Forward))
            }
            Self::Kmers(scanner, true) => scanner.scan_canonical(record, emit),
            Self::Minimizers(scanner) => {
                scanner.scan(record, |i, word| emit(i, word.bits(), Strand::Forward))
            }
            Self::CanonicalMinimizers(scanner) => {
                scanner.scan(record, |i, key, strand| emit(i, key.bits(), strand))
            }
            Self::Syncmers(scanner) => {
                scanner.scan(record, |i, word| emit(i, word.bits(), Strand::Forward))
            }
            Self::CanonicalSyncmers(scanner) => {
                scanner.scan(record, |i, key, strand| emit(i, key.bits(), strand))
            }
            Self::Spaced(scanner, None) => {
                scanner.scan(record, |i, _, key| emit(i, key, Strand::Forward))
            }
            Self::Spaced(scanner, Some(policy)) => {
                scanner.scan_canonical(record, *policy, |i, _, key, strand| emit(i, key, strand))
            }
        }
    }
}
