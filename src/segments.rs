//! Sequences that continue into each other, as in a sequence graph.
//!
//! [`Segments`] borrows the sequences, as ASCII or packed, and keeps the links between them.
//! [`GraphSeedIndex`](crate::seed_index::graph::GraphSeedIndex) indexes the seeds of such a
//! graph.
//!
//! ```
//! use bitloom::segments::Segments;
//! // A base that differs: ACGT, then C or T, then GGA.
//! let mut graph = Segments::new();
//! for (number, text) in ["ACGT", "C", "T", "GGA"].into_iter().enumerate() {
//!     graph.add(number, text);
//! }
//! for (from, to) in [(0, 1), (0, 2), (1, 3), (2, 3)] {
//!     graph.link(from, to);
//! }
//! // From the last four starts of segment 0, two walks have five bases.
//! assert_eq!(graph.skipped(5, 2)?, []);
//! let skipped = graph.skipped(5, 1)?;
//! assert_eq!((skipped[0].segment, skipped[0].starts.clone()), (0, 0..4));
//! # Ok::<(), bitloom::segments::Error>(())
//! ```
//!
//! # Links
//!
//! A link joins the end of one segment to the begin of another or of the same one, and no
//! bases overlap there. Cycles are allowed. The order of the links and whether some are
//! repeated makes no difference.
//!
//! In a graph from [`Segments::new`], every segment is read forward. One from
//! [`Segments::both_strands`] also has links to and from the reverse complement of a segment,
//! such as `L 1 + 2 - 0M` in a GFA file. There **a number names a strand**: segments have
//! even numbers, and `n + 1` is the reverse complement of segment `n`. All else that gives or
//! takes the number of a segment means a strand as well, with starts counted on it as it is
//! read. A walk can be read from its other end too, so the link from `a` to `b` also joins the
//! other strand of `b` to that of `a`.
//!
//! ```
//! use bitloom::segments::Segments;
//! let mut graph = Segments::both_strands();
//! graph.add(2, "ACGG");
//! graph.add(4, "TTC");
//! // ACGG, then GAA. From the other end this is TTC, then CCGT.
//! graph.link(2, 5);
//! // So each strand of a segment goes on in one way or not at all.
//! assert!(graph.skipped(5, 1)?.is_empty());
//! # Ok::<(), bitloom::segments::Error>(())
//! ```
//!
//! # Walks
//!
//! A walk begins at a base and follows links until it has a certain number of bases, its
//! span, or until no link goes on. Two walks are different if they visit different segments,
//! even if they spell the same. The number of walks from one start can grow exponentially
//! with the span, so an index of a graph has a limit on it.

use crate::dna::Record;
use crate::file::Checksum;
use core::fmt;
use core::ops::Range;

/// What is wrong with a graph, or with the number of walks that is allowed.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[non_exhaustive]
pub enum Error {
    /// A segment has no bases.
    EmptySegment { segment: usize },
    /// A link names a number that no segment has.
    UnknownSegment { from: usize, to: usize },
    /// The limit on walks is zero, but every start has at least one.
    NoWalks,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::EmptySegment { segment } => write!(f, "segment {segment} is empty"),
            Self::UnknownSegment { from, to } => {
                write!(f, "the link from {from} to {to} names an unknown segment")
            }
            Self::NoWalks => f.write_str("every start has a walk, so the limit cannot be 0"),
        }
    }
}

impl core::error::Error for Error {}

/// Starts of one segment that have more walks than the limit allows.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Skipped {
    /// Number of the segment, or of a strand of it if the graph has
    /// [both](Segments::both_strands).
    pub segment: usize,
    /// These starts. There is at least one, and they reach to the end of the segment: a later
    /// start needs more bases from other segments, so it never has fewer walks.
    pub starts: Range<usize>,
}

/// Numbered sequences and the links between them. See the [module](self).
#[derive(Clone, Debug, Default)]
pub struct Segments<'a> {
    numbers: Vec<usize>,
    records: Vec<Record<'a>>,
    links: Vec<(usize, usize)>,
    both: bool,
}

/// One strand of a segment.
#[derive(Clone, Copy)]
pub(crate) struct Side<'a> {
    pub(crate) record: Record<'a>,
    /// Whether it is the reverse complement.
    turned: bool,
}

impl Side<'_> {
    pub(crate) fn len(&self) -> usize {
        self.record.len()
    }

    /// Append some of its bases as ASCII.
    pub(crate) fn append(&self, text: &mut Vec<u8>, range: Range<usize>) {
        if !self.turned {
            return append(text, self.record, range);
        }
        let (len, old) = (self.len(), text.len());
        append(text, self.record, len - range.end..len - range.start);
        text[old..].reverse();
        for base in &mut text[old..] {
            *base = match *base {
                b'A' | b'a' => b'T',
                b'C' | b'c' => b'G',
                b'G' | b'g' => b'C',
                b'T' | b't' => b'A',
                _ => b'N',
            };
        }
    }
}

impl<'a> Segments<'a> {
    /// A graph without segments, for links between segments that are read forward.
    pub fn new() -> Self {
        Self::default()
    }

    /// A graph without segments, for links between any strands of them. See
    /// [the module](self#links) for what the numbers mean.
    pub fn both_strands() -> Self {
        Self {
            both: true,
            ..Self::default()
        }
    }

    /// Add the next segment, ASCII or packed. It needs at least one base, which is checked
    /// when the graph is used.
    ///
    /// # Panics
    /// The numbers must strictly increase. Some can be missing. With
    /// [both strands](Self::both_strands) they must be even.
    pub fn add(&mut self, number: usize, sequence: impl Into<Record<'a>>) {
        assert!(
            !self.both || number.is_multiple_of(2),
            "a segment with an odd number, which is that of a reverse complement"
        );
        assert!(
            self.numbers.last().is_none_or(|&last| last < number),
            "the segments are not in order"
        );
        self.numbers.push(number);
        self.records.push(sequence.into());
    }

    /// Let the first base of segment `to` follow the last base of segment `from`. Links can
    /// come in any order, also before their segments. Whether these exist is checked when the
    /// graph is used.
    pub fn link(&mut self, from: usize, to: usize) {
        self.links.push((from, to));
    }

    /// Number of segments. Both strands of one count once.
    pub fn len(&self) -> usize {
        self.numbers.len()
    }

    /// Whether there are no segments.
    pub fn is_empty(&self) -> bool {
        self.numbers.is_empty()
    }

    /// The starts from which more than `max_walks` walks of `span` bases begin, by segment. A
    /// walk that ends early counts too.
    ///
    /// A [`GraphSeedIndex`](crate::seed_index::graph::GraphSeedIndex) with the same limit skips
    /// exactly these starts if `span` is the
    /// [window](crate::seed_index::SeedSpec::window) of its seeds.
    ///
    /// # Errors
    /// Returns an [`Error`] if a segment is empty, if a link names an unknown one or if
    /// `max_walks` is zero.
    pub fn skipped(&self, span: usize, max_walks: u32) -> Result<Vec<Skipped>, Error> {
        let mut walks = Walks::new(self, span, max_walks)?;
        let skipped = (0..self.strands()).filter_map(|i| walks.across(i, None, |_| {}));
        Ok(skipped.collect())
    }

    /// What [`Walks::digest`] gives for this graph.
    pub(crate) fn digest(&self) -> Result<u64, Error> {
        Ok(digest(self, &Links::new(self)?))
    }

    pub(crate) fn has_both(&self) -> bool {
        self.both
    }

    /// Number of strands that a walk can visit. From here on one of them is meant by an index,
    /// in the order of their numbers. Without both strands these are the segments.
    pub(crate) fn strands(&self) -> usize {
        self.len() << u32::from(self.both)
    }

    /// The number and the bases of the strand at `index`.
    pub(crate) fn get(&self, index: usize) -> (usize, Side<'a>) {
        let turned = self.both && index % 2 == 1;
        let index = index >> u32::from(self.both);
        let record = self.records[index];
        let number = self.numbers[index] + usize::from(turned);
        (number, Side { record, turned })
    }

    /// The index of a strand.
    fn index(&self, number: usize) -> Option<usize> {
        if !self.both {
            return self.numbers.binary_search(&number).ok();
        }
        let index = self.numbers.binary_search(&(number & !1)).ok()?;
        Some(2 * index + number % 2)
    }
}

/// For the index of every strand those of its successors, each once and in order.
#[derive(Clone)]
pub(crate) struct Links {
    begins: Vec<usize>,
    pub(crate) to: Vec<usize>,
}

impl Links {
    pub(crate) fn new(graph: &Segments<'_>) -> Result<Self, Error> {
        if let Some(i) = graph.records.iter().position(Record::is_empty) {
            let segment = graph.numbers[i];
            return Err(Error::EmptySegment { segment });
        }
        let pairs = graph.links.iter().map(|&(from, to)| {
            let pair = graph.index(from).zip(graph.index(to));
            pair.ok_or(Error::UnknownSegment { from, to })
        });
        let mut pairs = pairs.collect::<Result<Vec<_>, _>>()?;
        if graph.both {
            // Read from the other end.
            pairs.extend_from_within(..);
            let half = pairs.len() / 2;
            for pair in &mut pairs[half..] {
                *pair = (pair.1 ^ 1, pair.0 ^ 1);
            }
        }
        pairs.sort_unstable();
        pairs.dedup();
        let mut begins = vec![0; graph.strands() + 1];
        for &(from, _) in &pairs {
            begins[from + 1] += 1;
        }
        for i in 0..graph.strands() {
            begins[i + 1] += begins[i];
        }
        let to = pairs.into_iter().map(|(_, to)| to).collect();
        Ok(Self { begins, to })
    }

    /// Where the successors of a strand are in `to`.
    pub(crate) fn of(&self, index: usize) -> Range<usize> {
        self.begins[index]..self.begins[index + 1]
    }
}

/// Follows the walks that leave a segment, in a time that the limit bounds.
///
/// For a start that needs `n` bases from other segments, call `n` its need. Every walk for
/// one need goes on to at least one for the next, or ends early for both. So the number of
/// walks never decreases with the need, and once it is over the limit for one of them, larger
/// ones need not be followed at all.
pub(crate) struct Walks<'g, 'a> {
    graph: &'g Segments<'a>,
    links: Links,
    /// Span less one: the largest need, and the most starts in a segment that have one.
    reach: usize,
    max: u64,
    /// Walks for each need, up to one more than `max`.
    counts: Vec<u64>,
    /// The end of the first segment, then the bases behind it on the current walk.
    text: Vec<u8>,
    /// Where the current walk can go on. Not the call stack, since the span of a mask has no
    /// limit and a segment can be a single base.
    steps: Vec<Step>,
}

struct Step {
    /// Links that are still to be followed.
    next: Range<usize>,
    /// The index of the segment that the walk goes to now.
    to: usize,
    /// Bases on the walk between the first segment and that one.
    behind: usize,
    /// How many starts of the first segment have been visited with this walk.
    done: usize,
}

/// Bases of a walk, in which as many windows begin as in its first segment.
pub(crate) struct Stretch<'w> {
    /// Where it begins in the first segment.
    pub(crate) first: usize,
    pub(crate) text: &'w [u8],
    /// The first segment by its index, and its length.
    index: usize,
    len: usize,
    steps: &'w [Step],
}

impl Stretch<'_> {
    /// The index of the segment in which the base at `at` of the text lies, and its place there.
    pub(crate) fn locate(&self, at: usize) -> (usize, usize) {
        let place = self.first + at;
        let Some(behind) = place.checked_sub(self.len) else {
            return (self.index, place);
        };
        // The first step begins right behind the first segment.
        let step = self.steps.partition_point(|step| step.behind <= behind) - 1;
        let step = &self.steps[step];
        (step.to, behind - step.behind)
    }
}

impl<'g, 'a> Walks<'g, 'a> {
    pub(crate) fn new(graph: &'g Segments<'a>, span: usize, max_walks: u32) -> Result<Self, Error> {
        if max_walks == 0 {
            return Err(Error::NoWalks);
        }
        let reach = span.saturating_sub(1);
        Ok(Self {
            graph,
            links: Links::new(graph)?,
            reach,
            max: max_walks.into(),
            counts: vec![0; reach + 1],
            text: Vec::new(),
            steps: Vec::new(),
        })
    }

    /// A checksum of the numbers of the segments, their bases and the links.
    pub(crate) fn digest(&self) -> u64 {
        digest(self.graph, &self.links)
    }

    /// Call `visit` so that the windows of all texts are those of all walks that leave the
    /// strand at `index`. The same window can come again.
    ///
    /// Returns the starts that are skipped. They are noticed only on the way, so windows of
    /// them can have been visited by then. To leave these out, start again with the returned
    /// value as `known`. That returns the same again.
    pub(crate) fn across(
        &mut self,
        index: usize,
        known: Option<&Skipped>,
        mut visit: impl FnMut(Stretch<'_>),
    ) -> Option<Skipped> {
        let (segment, record) = self.graph.get(index);
        let next = self.links.of(index);
        if next.is_empty() || self.reach == 0 {
            return None;
        }
        // These starts can need bases from other segments.
        let starts = record.len().min(self.reach);
        let first = record.len() - starts;
        // Of them, so many need at most `need` bases.
        let reach = self.reach;
        let within = |need: usize| (starts + need).saturating_sub(reach);
        self.text.clear();
        record.append(&mut self.text, first..record.len());
        self.counts.fill(0);
        // The largest need without too many walks so far.
        let mut limit = known.map_or(reach, |over| over.starts.start - first + reach - starts);
        self.steps.push(Step {
            next,
            to: index,
            behind: 0,
            done: 0,
        });
        while let Some(step) = self.steps.last_mut() {
            let (behind, mut done) = (step.behind, step.done);
            let Some(link) = step.next.next().filter(|_| behind < limit) else {
                self.steps.pop();
                continue;
            };
            let to = self.links.to[link];
            step.to = to;
            let (_, record) = self.graph.get(to);
            let next = self.links.of(to);
            let more = record.len().min(limit - behind);
            self.text.truncate(starts + behind);
            record.append(&mut self.text, 0..more);
            // This step completes a walk for each of these needs.
            let last = if next.is_empty() {
                limit
            } else {
                behind + more
            };
            for need in behind + 1..=last {
                self.counts[need] += 1;
                if self.counts[need] > self.max {
                    limit = need - 1;
                    break;
                }
            }
            let behind = (behind + more).min(limit);
            let goes_on = behind < limit && !next.is_empty();
            // While there is only one way on, wait and visit more starts together.
            if !goes_on || next.len() > 1 {
                let end = within(behind);
                if done < end {
                    visit(Stretch {
                        first: first + done,
                        text: &self.text[done..end + reach],
                        index,
                        len: starts + first,
                        steps: &self.steps,
                    });
                    done = end;
                }
            }
            if goes_on {
                self.steps.push(Step {
                    next,
                    to,
                    behind,
                    done,
                });
            }
        }
        let starts = first + within(limit)..record.len();
        (!starts.is_empty()).then_some(Skipped { segment, starts })
    }
}

/// Append some bases of a record as ASCII.
fn append(text: &mut Vec<u8>, record: Record<'_>, range: Range<usize>) {
    match record {
        Record::Ascii(bases) | Record::Trusted(bases) => text.extend_from_slice(&bases[range]),
        Record::Packed(view) => {
            let len = text.len();
            text.resize(len + range.len(), 0);
            let part = view.slice(range).expect("a part of the record");
            part.decode(&mut text[len..]).expect("room for all bases");
        }
    }
}

/// Bytes that are added to a digest together.
const PART: usize = 1 << 12;

/// The checksum of these bytes, filled up with zeros to a multiple of 64: the number of
/// segments and of different links, then for each segment its number, its length and its bases
/// as uppercase ASCII with N for a break, then for each link the numbers of its segments.
/// Numbers take 8 bytes, the low one first. Segments and links are in increasing order.
///
/// With both strands the segments are the same, and the links are those between strands, each
/// in both directions unless these are equal. Whether a graph has both is not in here.
///
/// Files contain this. A change needs a new version of every format that does.
fn digest(graph: &Segments<'_>, links: &Links) -> u64 {
    let mut sum = Checksum::new();
    let mut bytes = Vec::with_capacity(2 * PART);
    let mut settle = |bytes: &mut Vec<u8>, least: usize| {
        if bytes.len() >= least {
            let whole = bytes.len() / 64 * 64;
            sum.add(&bytes[..whole]);
            bytes.drain(..whole);
        }
    };
    let number = |n: usize| (n as u64).to_le_bytes();
    bytes.extend(number(graph.len()));
    bytes.extend(number(links.to.len()));
    for (&segment, &record) in graph.numbers.iter().zip(&graph.records) {
        bytes.extend(number(segment));
        bytes.extend(number(record.len()));
        for start in (0..record.len()).step_by(PART) {
            let old = bytes.len();
            append(&mut bytes, record, start..record.len().min(start + PART));
            for base in &mut bytes[old..] {
                *base = match base.to_ascii_uppercase() {
                    base @ (b'A' | b'C' | b'G' | b'T') => base,
                    _ => b'N',
                };
            }
            settle(&mut bytes, PART);
        }
    }
    for i in 0..graph.strands() {
        for &to in &links.to[links.of(i)] {
            bytes.extend(number(graph.get(i).0));
            bytes.extend(number(graph.get(to).0));
            settle(&mut bytes, PART);
        }
    }
    bytes.resize(bytes.len().next_multiple_of(64), 0);
    settle(&mut bytes, 0);
    sum.get()
}
