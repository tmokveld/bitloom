//! The order and the symbols in front against plain sorting.

use super::{BLOCK, EMPTY, sort, sort_into};
use crate::hash::mix64;

struct Rng(u64);

impl Rng {
    fn below(&mut self, n: usize) -> usize {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        (mix64(self.0) % n as u64) as usize
    }
}

fn check(text: &[u8], symbols: usize) {
    let n = text.len();
    let mut expected: Vec<u32> = (0..n as u32).collect();
    expected.sort_by_key(|&at| &text[at as usize..]);
    let front = |&at: &u32| at.checked_sub(1).map_or(0, |at| text[at as usize]);
    let expected_fronts: Vec<_> = expected.iter().map(front).collect();
    let (order, fronts) = sort(text, symbols);
    assert_eq!(order, expected, "{text:?}");
    assert_eq!(fronts, expected_fronts, "{text:?}");
    // What the array held before makes no difference, and neither do larger symbols.
    for fill in [1, EMPTY] {
        let mut order = vec![fill; n];
        sort_into(text, symbols, &mut order, None);
        assert_eq!(order, expected, "{text:?}");
    }
    let wide: Vec<_> = text.iter().map(|&symbol| u32::from(symbol)).collect();
    let mut order = vec![0; n];
    sort_into(&wide, symbols, &mut order, None);
    assert_eq!(order, expected, "{text:?}");
}

#[test]
fn all_short_texts() {
    for (symbols, longest) in [(1usize, 20), (2, 12), (3, 7), (5, 5)] {
        for len in 0..=longest {
            for code in 0..symbols.pow(len) {
                let digits = (0..len).map(|i| (code / symbols.pow(i) % symbols) as u8);
                check(&digits.collect::<Vec<_>>(), symbols);
            }
        }
    }
}

#[test]
fn random_texts_with_repeats() {
    let mut rng = Rng(1);
    for round in 0..600 {
        let symbols = 1 + rng.below(5);
        let len = rng.below(if round % 50 == 0 { 9 * BLOCK } else { 300 });
        let mut text = Vec::new();
        while text.len() < len {
            match rng.below(4) {
                0 => {
                    let symbol = rng.below(symbols) as u8;
                    text.extend(std::iter::repeat_n(symbol, rng.below(40)));
                }
                1 if !text.is_empty() => {
                    let from = rng.below(text.len());
                    let to = (from + rng.below(200)).min(text.len());
                    text.extend_from_within(from..to);
                }
                _ => {
                    for _ in 0..rng.below(30) {
                        text.push(rng.below(symbols) as u8);
                    }
                }
            }
        }
        check(&text, symbols);
    }
}

#[test]
fn regular_texts() {
    // Every level of a Fibonacci word is one again.
    let (mut a, mut b) = (vec![0], vec![0, 1]);
    while b.len() < 3 * BLOCK {
        let next = [&b[..], &a].concat();
        a = std::mem::replace(&mut b, next);
    }
    check(&b, 2);
    for period in 1..12 {
        for len in [BLOCK - 1, BLOCK, BLOCK + 1, 2 * BLOCK, 4 * BLOCK + 3] {
            let mut text: Vec<_> = (0..len).map(|i| (i % period % 5) as u8).collect();
            check(&text, 5);
            text.reverse();
            check(&text, 5);
        }
    }
}

#[test]
fn long_runs() {
    for runs in [[4, 0, 4], [0, 4, 0], [1, 4, 2], [4, 4, 4]] {
        for len in [BLOCK - 1, BLOCK, BLOCK + 1, 3 * BLOCK] {
            let mut text = Vec::new();
            for symbol in runs {
                text.extend(std::iter::repeat_n(symbol, len));
                text.extend([0, 1, 2, 3, 2, 1]);
            }
            check(&text, 5);
        }
    }
}
