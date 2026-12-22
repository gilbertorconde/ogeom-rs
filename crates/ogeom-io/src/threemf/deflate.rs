//! Raw DEFLATE for ZIP method 8 (RFC 1951). One fixed-code block needs
//! neither a frequency pass nor a buffer of tokens.

use crate::inflate::{DISTANCE_BASE, DISTANCE_EXTRA, LENGTH_BASE, LENGTH_EXTRA};

const WINDOW: usize = 32_768;
const MAX_MATCH: usize = 258;

pub(super) struct BitWriter<'a> {
    out: &'a mut Vec<u8>,
    held: usize,
    count: u8,
}

impl<'a> BitWriter<'a> {
    pub(super) fn new(out: &'a mut Vec<u8>) -> Self {
        Self {
            out,
            held: 0,
            count: 0,
        }
    }

    pub(super) fn put(&mut self, value: usize, bits: u8) {
        self.held |= value << self.count;
        self.count += bits;
        while self.count >= 8 {
            self.out.push(self.held.to_le_bytes()[0]);
            self.held >>= 8;
            self.count -= 8;
        }
    }

    // Only Huffman codes go most significant bit first.
    pub(super) fn code(&mut self, code: usize, bits: u8) {
        self.put(code.reverse_bits() >> (usize::BITS - u32::from(bits)), bits);
    }

    pub(super) fn finish(self) {
        if self.count > 0 {
            self.out.push(self.held.to_le_bytes()[0]);
        }
    }

    fn symbol(&mut self, symbol: usize) {
        match symbol {
            0..=143 => self.code(0x30 + symbol, 8),
            144..=255 => self.code(0x190 + symbol - 144, 9),
            256..=279 => self.code(symbol - 256, 7),
            _ => self.code(0xc0 + symbol - 280, 8),
        }
    }

    fn copy(&mut self, length: usize, distance: usize) {
        let l = LENGTH_BASE.partition_point(|&base| usize::from(base) <= length) - 1;
        self.symbol(257 + l);
        self.put(length - usize::from(LENGTH_BASE[l]), LENGTH_EXTRA[l]);
        let d = DISTANCE_BASE.partition_point(|&base| usize::from(base) <= distance) - 1;
        self.code(d, 5);
        self.put(distance - usize::from(DISTANCE_BASE[d]), DISTANCE_EXTRA[d]);
    }
}

/// Chains of positions with the same three-byte hash, newest first.
struct Window {
    heads: Vec<usize>,
    previous: Vec<usize>,
}

impl Window {
    fn new(len: usize) -> Self {
        let size = len.min(WINDOW);
        Self {
            heads: vec![usize::MAX; size.next_power_of_two()],
            previous: vec![usize::MAX; size],
        }
    }

    fn bucket(&self, data: &[u8]) -> usize {
        let key = u32::from_le_bytes([data[0], data[1], data[2], 0]);
        (key.wrapping_mul(0x9e37_79b1) >> 17) as usize & (self.heads.len() - 1)
    }

    fn insert(&mut self, data: &[u8], at: usize) {
        let bucket = self.bucket(&data[at..]);
        self.previous[at % WINDOW] = self.heads[bucket];
        self.heads[bucket] = at;
    }

    fn longest(&self, data: &[u8], at: usize) -> (usize, usize) {
        let rest = &data[at..];
        let limit = rest.len().min(MAX_MATCH);
        let mut from = self.heads[self.bucket(rest)];
        let mut best = (2, 0);
        // Bound the work even when every prefix hashes to one bucket.
        for _ in 0..32 {
            if from == usize::MAX || at - from > WINDOW {
                break;
            }
            if data[from + best.0] == rest[best.0] {
                // Comparing the input also covers overlapping copies (runs).
                let mut n = 0;
                while n < limit && data[from + n] == rest[n] {
                    n += 1;
                }
                if n > best.0 {
                    best = (n, at - from);
                    if n == limit {
                        break;
                    }
                }
            }
            from = self.previous[from % WINDOW];
        }
        best
    }
}

pub(super) fn encode(data: &[u8], out: &mut Vec<u8>) {
    let start = out.len();
    let mut bits = BitWriter::new(out);
    bits.put(0b011, 3); // final block, fixed codes
    let mut window = Window::new(data.len());
    let mut at = 0;
    while at + 3 <= data.len() {
        // Search before reusing the slot exactly one window behind.
        let (length, distance) = window.longest(data, at);
        let end = if length >= 3 {
            bits.copy(length, distance);
            at + length
        } else {
            bits.symbol(usize::from(data[at]));
            at + 1
        };
        for i in at..end.min(data.len() - 2) {
            window.insert(data, i);
        }
        at = end;
    }
    for &byte in &data[at..] {
        bits.symbol(usize::from(byte));
    }
    bits.symbol(256);
    bits.finish();

    // Already compressed textures can grow under fixed codes. Stored
    // DEFLATE blocks cost five bytes per 65535 bytes and still use method 8.
    let blocks = data.chunks(usize::from(u16::MAX));
    let count = blocks.len();
    if count > 0 && out.len() - start > data.len() + 5 * count {
        out.truncate(start);
        for (i, block) in blocks.enumerate() {
            let [lo, hi, ..] = block.len().to_le_bytes();
            out.extend_from_slice(&[u8::from(i + 1 == count), lo, hi, !lo, !hi]);
            out.extend_from_slice(block);
        }
    }
}
