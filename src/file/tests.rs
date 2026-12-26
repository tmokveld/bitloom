//! What the tests of all kinds of index need to change files and to make them fail.

use super::{Checksum, HEADER};
use std::io::{self, ErrorKind, Read, Write};

pub(crate) fn word(bytes: &[u8], at: usize) -> u64 {
    u64::from_le_bytes(*bytes[at..].first_chunk().unwrap())
}

pub(crate) fn set(bytes: &mut [u8], at: usize, word: u64) {
    bytes[at..at + 8].copy_from_slice(&word.to_le_bytes());
}

/// Where the checksums are, as far as the length of the metadata allows.
pub(crate) fn seals(bytes: &[u8]) -> Vec<usize> {
    let metadata = u128::from(word(bytes, 32));
    let end = HEADER as u128 + 8 + (metadata + 8).next_multiple_of(64);
    let mut ends = vec![HEADER + 8];
    ends.extend(usize::try_from(end).ok().filter(|&end| end < bytes.len()));
    ends.push(bytes.len());
    ends.into_iter().map(|end| end - 8).collect()
}

/// Correct all checksums.
pub(crate) fn seal(bytes: &mut [u8]) {
    let seals = seals(bytes);
    seals.iter().for_each(|&at| set(bytes, at, 0));
    let sum = |at: usize| {
        let mut sum = Checksum::new();
        sum.add(&bytes[..at + 8]);
        sum.get()
    };
    let sums: Vec<_> = seals.iter().map(|&at| sum(at)).collect();
    for (at, sum) in seals.into_iter().zip(sums) {
        set(bytes, at, sum);
    }
}

/// Takes and gives one byte at a time and is interrupted before every second one. After `left`
/// bytes it fails.
pub(crate) struct Slow<T> {
    pub(crate) inner: T,
    left: usize,
    ready: bool,
    pub(crate) flushed: bool,
}

impl<T> Slow<T> {
    pub(crate) fn new(inner: T, left: usize) -> Self {
        Self {
            inner,
            left,
            ready: false,
            flushed: false,
        }
    }

    fn turn(&mut self) -> io::Result<()> {
        self.ready = !self.ready;
        if !self.ready {
            return Err(ErrorKind::Interrupted.into());
        }
        self.left = self.left.checked_sub(1).ok_or(ErrorKind::StorageFull)?;
        Ok(())
    }
}

impl Read for Slow<&[u8]> {
    fn read(&mut self, buffer: &mut [u8]) -> io::Result<usize> {
        self.turn()?;
        let len = buffer.len().min(1);
        self.inner.read(&mut buffer[..len])
    }
}

impl Write for Slow<Vec<u8>> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.turn()?;
        self.inner.write(&bytes[..bytes.len().min(1)])
    }

    fn flush(&mut self) -> io::Result<()> {
        self.flushed = true;
        self.left.checked_sub(1).ok_or(ErrorKind::StorageFull)?;
        Ok(())
    }
}
