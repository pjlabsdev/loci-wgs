#[cfg(test)]
use std::collections::HashMap;
use std::io;

use crate::io::BitReader;

#[cfg(test)]
type CodeBook = HashMap<i32, (i32, u32)>;

/// Decodes one symbol of a canonical Huffman code.
///
/// The codes of a length are consecutive numbers given out in the order of the symbols, so neither
/// a code book nor memory is needed.
pub struct CanonicalHuffmanDecoder<'a> {
    alphabet: &'a [i32],
    bit_lens: &'a [u32],
}

impl<'a> CanonicalHuffmanDecoder<'a> {
    pub fn new(alphabet: &'a [i32], bit_lens: &'a [u32]) -> Self {
        Self { alphabet, bit_lens }
    }

    pub fn decode(&self, reader: &mut BitReader<'_>) -> io::Result<i32> {
        let pairs = || self.alphabet.iter().zip(self.bit_lens);

        let mut prev_len = 0;
        let mut input_code = 0;
        let mut first_code = 0;
        let mut next_len = pairs().map(|(_, &len)| len).min();

        while let Some(len) = next_len {
            input_code = (input_code << (len - prev_len)) | reader.read_i32(len - prev_len)?;
            first_code <<= len - prev_len;

            let symbols = || pairs().filter(move |&(_, &n)| n == len).map(|(&symbol, _)| symbol);
            let mut count = 0;

            for symbol in symbols() {
                let rank = symbols().filter(|&other| other < symbol).count() as i32;

                if input_code == first_code + rank {
                    return Ok(symbol);
                }

                count += 1;
            }

            first_code += count;
            prev_len = len;
            next_len = pairs().map(|(_, &n)| n).filter(|&n| n > len).min();
        }

        Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "could not find symbol",
        ))
    }
}

#[cfg(test)]
fn build_canonical_code_book(alphabet: &[i32], bit_lens: &[u32]) -> CodeBook {
    let sorted_alphabet = {
        let mut pairs: Vec<_> = alphabet.iter().zip(bit_lens.iter()).collect();
        pairs.sort_by_key(|&(symbol, bit_len)| (bit_len, symbol));
        pairs
    };

    let mut code_book = CodeBook::with_capacity(sorted_alphabet.len());

    let mut code = 0;
    let mut prev_bit_len = *sorted_alphabet[0].1;

    for (&symbol, &bit_len) in sorted_alphabet {
        if bit_len > prev_bit_len {
            code <<= bit_len - prev_bit_len;
        }

        code_book.insert(symbol, (code, bit_len));

        code += 1;
        prev_bit_len = bit_len;
    }

    code_book
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_decode() -> io::Result<()> {
        let symbols = [0x4e, 0x44, 0x4c];
        let bit_lens = [1, 2, 2];
        let decoder = CanonicalHuffmanDecoder::new(&symbols, &bit_lens);

        let data = [0b01011000];
        let mut reader = BitReader::new(&data[..]);

        assert_eq!(decoder.decode(&mut reader)?, 0x4e);
        assert_eq!(decoder.decode(&mut reader)?, 0x44);
        assert_eq!(decoder.decode(&mut reader)?, 0x4c);
        assert_eq!(decoder.decode(&mut reader)?, 0x4e);

        Ok(())
    }

    #[test]
    fn test_build_canonical_code_book() {
        let symbols = [65, 66, 67, 68, 69, 70];
        let bit_lens = [1, 3, 3, 3, 4, 4];

        let code_book = build_canonical_code_book(&symbols, &bit_lens);

        assert_eq!(code_book.len(), 6);

        assert_eq!(code_book[&65], (0b0, 1));
        assert_eq!(code_book[&66], (0b100, 3));
        assert_eq!(code_book[&67], (0b101, 3));
        assert_eq!(code_book[&68], (0b110, 3));
        assert_eq!(code_book[&69], (0b1110, 4));
        assert_eq!(code_book[&70], (0b1111, 4));
    }

    #[test]
    fn test_decode_with_every_code() -> io::Result<()> {
        // symbols out of order, lengths with gaps
        let symbols = [9, -1, 70, 65, 66, 3, 8];
        let bit_lens = [2, 5, 4, 2, 4, 5, 2];

        for (&symbol, (code, len)) in symbols
            .iter()
            .zip(symbols.map(|s| build_canonical_code_book(&symbols, &bit_lens)[&s]))
        {
            let data = [(code << (8 - len)) as u8];
            let decoder = CanonicalHuffmanDecoder::new(&symbols, &bit_lens);
            assert_eq!(decoder.decode(&mut BitReader::new(&data[..]))?, symbol);
        }

        Ok(())
    }
}
