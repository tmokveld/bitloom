use super::PackedDnaView;

// Advance by a register, not by the spill byte: the next logical word
// begins in that same byte. Short tails never read a guard in the parent.
#[inline]
fn take<const N: usize>(src: &mut &[u8]) -> [u8; N] {
    if let Some((word, rest)) = src.split_first_chunk() {
        *src = rest;
        *word
    } else {
        let mut word = [0; N];
        if let [byte] = *src {
            word[0] = *byte;
        } else {
            word[..src.len()].copy_from_slice(src);
        }
        *src = &[];
        word
    }
}

impl PackedDnaView<'_> {
    /// Successive 32-base registers, zero-extended beyond the logical end.
    /// Payload at invalid positions need not be zero in external storage.
    #[inline]
    pub(crate) fn words(mut self) -> impl Iterator<Item = (u64, u32)> {
        let (dp, dv) = (self.dp, self.dv);
        let implicit = self.validity.is_empty();
        std::iter::from_fn(move || {
            let n = self.len;
            if n == 0 {
                return None;
            }
            self.len = n.saturating_sub(32);
            let mut f = u64::from_be_bytes(take(&mut self.payload));
            if dp != 0 {
                let spill = self.payload.first().copied().unwrap_or(0);
                f = (f << dp) | (u64::from(spill) >> (8 - dp));
            }
            let mut v = u32::MAX;
            if !implicit {
                v = u32::from_le_bytes(take(&mut self.validity));
                if dv != 0 {
                    let spill = self.validity.first().copied().unwrap_or(0);
                    v = (v >> dv) | (u32::from(spill) << (32 - dv));
                }
            }
            // The final byte of either plane may also belong to another view.
            if n < 32 {
                f &= u64::MAX << (64 - 2 * n);
                v &= u32::MAX >> (32 - n);
            }
            Some((f, v))
        })
    }
}
