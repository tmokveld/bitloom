//! The order of all suffixes of a text, by induced sorting (SA-IS), with 32-bit positions.
//!
//! A suffix that is the beginning of another one sorts first. The empty suffix is left out.
//!
//! A suffix is of type S if it is smaller than the next one, which begins one symbol later,
//! else of type L. The last one is of type L. A suffix of type S behind one of type L is an
//! LMS suffix. At most every second one is. If these are in order, two passes put all others
//! into theirs. To sort them, the same passes sort the substrings between them. Each gets
//! its rank as a name, and the text of the names, which is at most half as long, is sorted in
//! the same way.
//!
//! All suffixes that begin with one symbol are a bucket: from the left those of type L, then
//! those of type S. Counts say how far both parts are filled, so no mark is needed in the
//! array and positions can use all 32 bits. The text of the names and its order go into the
//! same array.

#[cfg(test)]
mod tests;

/// Suffixes whose symbols are read together before any of them is used. So the processor
/// waits for many reads at the same time.
const BLOCK: usize = 256;
const EMPTY: u32 = u32::MAX;
/// The longest text that can be sorted.
pub(crate) const MAX_LEN: usize = EMPTY as usize - 1;

/// Sort the suffixes of a text whose symbols are less than `symbols`. Returns where each
/// begins and the symbol in front of it, 0 for the whole text, which has none.
///
/// # Panics
/// Panics if the text is longer than [`MAX_LEN`] or has other symbols.
pub(crate) fn sort(text: &[u8], symbols: usize) -> (Vec<u32>, Vec<u8>) {
    assert!(text.len() <= MAX_LEN, "the text is too long");
    let mut suffixes = vec![0; text.len()];
    let mut fronts = Vec::new();
    sort_into(text, symbols, &mut suffixes, Some(&mut fronts));
    (suffixes, fronts)
}

trait Symbol: Copy + Ord + Default {
    /// Symbols in a head.
    const HEAD: usize;
    fn index(self) -> usize;
    /// The first symbols, the first one highest and zeros behind the end. That is enough to
    /// compare most substrings.
    fn head(text: &[Self]) -> u128;
}

impl Symbol for u8 {
    const HEAD: usize = 16;

    #[inline(always)]
    fn index(self) -> usize {
        self.into()
    }

    #[inline(always)]
    fn head(text: &[u8]) -> u128 {
        match text.first_chunk() {
            Some(bytes) => u128::from_be_bytes(*bytes),
            None => (0..).zip(text).fold(0, |head, (i, &symbol)| {
                head | u128::from(symbol) << (120 - 8 * i)
            }),
        }
    }
}

impl Symbol for u32 {
    const HEAD: usize = 4;

    #[inline(always)]
    fn index(self) -> usize {
        self as usize
    }

    #[inline(always)]
    fn head(text: &[u32]) -> u128 {
        (0..).zip(text).take(4).fold(0, |head, (i, &symbol)| {
            head | u128::from(symbol) << (96 - 32 * i)
        })
    }
}

/// Call `visit(i, symbol, l, lms)` for each position from the right: whether the suffix there
/// is of type L, and whether the next one is an LMS suffix.
#[inline(always)]
fn types<T: Symbol>(text: &[T], mut visit: impl FnMut(usize, T, bool, bool)) {
    let mut next = T::default();
    let mut next_s = false;
    for (i, &symbol) in text.iter().enumerate().rev() {
        let last = i + 1 == text.len();
        let s = !last & ((symbol < next) | ((symbol == next) & next_s));
        visit(i, symbol, !s, next_s & !s);
        (next, next_s) = (symbol, s);
    }
}

struct Buckets {
    /// Where each bucket starts, and the end of the last one.
    start: Vec<u32>,
    /// Suffixes of type L in each.
    l: Vec<u32>,
    /// LMS suffixes in each.
    lms: Vec<u32>,
}

impl Buckets {
    fn new<T: Symbol>(text: &[T], symbols: usize) -> Self {
        let mut buckets = Self {
            start: vec![0; symbols + 1],
            l: vec![0; symbols],
            lms: vec![0; symbols],
        };
        let mut next = T::default();
        types(text, |_, symbol, l, lms| {
            buckets.start[symbol.index()] += 1;
            buckets.l[symbol.index()] += u32::from(l);
            buckets.lms[next.index()] += u32::from(lms);
            next = symbol;
        });
        let mut sum = 0;
        for start in &mut buckets.start {
            sum += core::mem::replace(start, sum);
        }
        buckets
    }
}

/// `order` can hold anything before. If `fronts` is given, it must be empty.
fn sort_into<T: Symbol>(
    text: &[T],
    symbols: usize,
    order: &mut [u32],
    fronts: Option<&mut Vec<T>>,
) {
    let n = text.len();
    if n == 0 {
        return;
    }
    let buckets = Buckets::new(text, symbols);
    let count = buckets.lms.iter().map(|&count| count as usize).sum();
    if count > 0 {
        sort_lms(text, symbols, order, &buckets, count);
    }
    from_left(text, order, &buckets);
    // Only now, when the arrays for the names are gone again.
    let fronts = fronts.map(|fronts| {
        fronts.resize(n, T::default());
        &mut fronts[..]
    });
    from_right(text, order, &buckets, false, fronts);
}

/// Put the `count` LMS suffixes in order to the ends of their buckets.
fn sort_lms<T: Symbol>(
    text: &[T],
    symbols: usize,
    order: &mut [u32],
    buckets: &Buckets,
    count: usize,
) {
    let n = text.len();
    // The order of the substrings follows from LMS suffixes that are in their buckets, but
    // there in any order.
    let mut ends = buckets.start[1..].to_vec();
    let mut next = T::default();
    types(text, |i, symbol, _, lms| {
        let end = &mut ends[next.index()];
        // Others are written too, which saves a branch. The bucket has a place for this one
        // besides those of its LMS suffixes.
        if *end > 0 {
            order[*end as usize - 1] = i as u32 + 1;
        }
        *end -= u32::from(lms);
        next = symbol;
    });
    drop(ends);
    from_left(text, order, buckets);
    let first = from_right(text, order, buckets, true, None);
    assert_eq!(first, n - count);

    let distinct = name(text, order, count);
    let (left, right) = order.split_at_mut(n - count);
    if distinct < count {
        let names = left[..n / 2].iter().filter(|&&name| name != EMPTY);
        for (to, &name) in right.iter_mut().zip(names) {
            *to = name;
        }
        sort_into(right, distinct, &mut left[..count], None);
        // From numbers of LMS suffixes to their positions.
        let mut at = count;
        types(text, |i, _, _, lms| {
            if lms {
                at -= 1;
                right[at] = i as u32 + 1;
            }
        });
        for place in &mut left[..count] {
            *place = right[*place as usize];
        }
    } else {
        left[..count].copy_from_slice(right);
    }
    // From the right, so that none is overwritten before it has moved.
    let mut from = count;
    for symbol in (0..symbols).rev() {
        let many = buckets.lms[symbol] as usize;
        if many > 0 {
            let end = buckets.start[symbol + 1] as usize;
            order.copy_within(from - many..from, end - many);
        }
        from -= many;
    }
}

/// The symbols in front of `suffixes`. The whole text has none and gets the default.
#[inline(always)]
fn read_fronts<T: Symbol>(text: &[T], suffixes: &[u32], fronts: &mut [T; BLOCK]) {
    for (front, &at) in fronts.iter_mut().zip(suffixes) {
        // Position 0 wraps to one that no text has.
        let before = at.wrapping_sub(1) as usize;
        *front = text.get(before).copied().unwrap_or_default();
    }
}

/// Add all suffixes of type L to the LMS suffixes at the ends of the buckets.
fn from_left<T: Symbol>(text: &[T], order: &mut [u32], buckets: &Buckets) {
    let symbols = buckets.l.len();
    let mut next = buckets.start[..symbols].to_vec();
    let mut fronts = [T::default(); BLOCK];
    let mut found = [(0u32, T::default()); BLOCK];
    let last = text.len() - 1;
    let place = &mut next[text[last].index()];
    order[*place as usize] = last as u32;
    *place += 1;
    for bucket in 0..symbols {
        let mut i = buckets.start[bucket] as usize;
        while i < next[bucket] as usize {
            let suffixes = &order[i..(next[bucket] as usize).min(i + BLOCK)];
            read_fronts(text, suffixes, &mut fronts);
            // The suffix one symbol longer is of type L if that symbol is not less.
            let mut count = 0;
            for (&at, &front) in suffixes.iter().zip(&fronts) {
                found[count] = (at.wrapping_sub(1), front);
                count += usize::from((front.index() >= bucket) & (at > 0));
            }
            i += suffixes.len();
            for &(at, front) in &found[..count] {
                let place = &mut next[front.index()];
                order[*place as usize] = at;
                *place += 1;
            }
        }
        debug_assert_eq!(i, (buckets.start[bucket] + buckets.l[bucket]) as usize);
        // In front of an LMS suffix is always one of type L with a larger symbol.
        let end = buckets.start[bucket + 1] as usize;
        let mut i = end - buckets.lms[bucket] as usize;
        while i < end {
            let len = BLOCK.min(end - i);
            read_fronts(text, &order[i..i + len], &mut fronts);
            for (i, front) in (i..i + len).zip(fronts) {
                let place = &mut next[front.index()];
                order[*place as usize] = order[i] - 1;
                *place += 1;
            }
            i += len;
        }
    }
}

/// Add all suffixes of type S to those of type L, and write the symbols in front of all to
/// `fronts`. With `gather`, the LMS suffixes go to the end of `order` instead. The result is
/// where they begin.
fn from_right<T: Symbol>(
    text: &[T],
    order: &mut [u32],
    buckets: &Buckets,
    gather: bool,
    mut all_fronts: Option<&mut [T]>,
) -> usize {
    let mut next = buckets.start[1..].to_vec();
    let mut fronts = [T::default(); BLOCK];
    let mut found = [(0u32, T::default()); BLOCK];
    let mut out = order.len();
    for bucket in (0..buckets.l.len()).rev() {
        let mut i = buckets.start[bucket + 1] as usize;
        let start = buckets.start[bucket] as usize;
        let middle = start + buckets.l[bucket] as usize;
        while i > start {
            // Those of type S are complete down to `next`, those of type L from the start.
            let s = i > middle;
            let least = if s { next[bucket] as usize } else { start };
            let from = least.max(i.saturating_sub(BLOCK));
            assert!(from < i);
            let suffixes = &order[from..i];
            read_fronts(text, suffixes, &mut fronts);
            if let Some(all) = &mut all_fronts {
                all[from..i].copy_from_slice(&fronts[..i - from]);
            }
            // The suffix one symbol longer is of type S if that symbol is less, or equal and
            // this one is of type S.
            let limit = bucket + usize::from(s);
            let mut count = 0;
            for (&at, &front) in suffixes.iter().zip(&fronts).rev() {
                found[count] = (at.wrapping_sub(1), front);
                count += usize::from((front.index() < limit) & (at > 0));
            }
            if gather && s {
                for (q, front) in (from..i).zip(fronts).rev() {
                    // As many places as were read are free.
                    order[out - 1] = order[q];
                    out -= usize::from(front.index() > bucket);
                }
            }
            i = from;
            for &(at, front) in &found[..count] {
                let place = &mut next[front.index()];
                *place -= 1;
                order[*place as usize] = at;
            }
        }
        debug_assert_eq!(next[bucket] as usize, middle);
    }
    out
}

/// Number the `count` sorted substrings at the end of `order`, equal ones alike, and return
/// how many numbers there are. The number of the one at `at` goes to `order[at / 2]`, since
/// two LMS positions are never next to each other.
fn name<T: Symbol>(text: &[T], order: &mut [u32], count: usize) -> usize {
    let n = text.len();
    let (left, sorted) = order.split_at_mut(n - count);
    let slots = &mut left[..n / 2];
    slots.fill(EMPTY);
    // First their lengths, each with the first symbol of the next one. The last one ends with
    // the text, so it is equal to no other. It gets 0.
    let mut after = 0;
    types(text, |i, _, _, lms| {
        if lms {
            let len = if after == 0 { 0 } else { after - i };
            slots[i.div_ceil(2)] = len as u32;
            after = i + 1;
        }
    });
    let mut names = 0;
    let mut heads = [(0u32, 0u128); BLOCK];
    let mut last = (0, 0, 0);
    for block in sorted.chunks(BLOCK) {
        for (to, &at) in heads.iter_mut().zip(block) {
            let len = slots[at as usize / 2];
            let head = T::head(&text[at as usize..]);
            let unused = 128 / T::HEAD * T::HEAD.saturating_sub(len as usize);
            *to = (len, head.checked_shr(unused as u32).unwrap_or(0));
        }
        for (&(len, head), &at) in heads.iter().zip(block) {
            let (at, size) = (at as usize, len as usize);
            let mut same = (len > 0) & ((len, head) == (last.1, last.2));
            if same && size > T::HEAD {
                same = text[at..at + size] == text[last.0..last.0 + size];
            }
            names += u32::from(!same);
            slots[at / 2] = names - 1;
            last = (at, len, head);
        }
    }
    names as usize
}
