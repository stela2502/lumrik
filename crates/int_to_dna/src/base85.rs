use crate::IntToDna;

impl IntToDna {
    // RFC 1924 digit order, replacing '@' and '|' with ',' and '.' for SAM QNAMEs.
    // ':' is reserved for the sequence length separator.
    const BASE85: &'static [u8; 85] = b"0123456789ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz!#$%&()*+-;<=>?,^_`{.}~";

    /// Encode native little-endian packed DNA in blocks of at most 16 bytes.
    /// The length prefix preserves terminal A bases and partial bytes.
    pub fn to_base85(&self) -> String {
        let mut out = format!("{}:", self.size);
        for chunk in self.u8_encoded[..self.size.div_ceil(4)].chunks(16) {
            let mut bytes = [0; 16];
            bytes[..chunk.len()].copy_from_slice(chunk);
            let mut value = u128::from_le_bytes(bytes);
            let width = Self::base85_width(chunk.len());
            let mut digits = [b'0'; 20];
            for digit in digits[..width].iter_mut().rev() {
                *digit = Self::BASE85[(value % 85) as usize];
                value /= 85;
            }
            out.extend(digits[..width].iter().map(|&b| char::from(b)));
        }
        out
    }

    fn base85_width(bytes: usize) -> usize {
        if bytes == 16 { return 20; }
        let mut max = (1u128 << (8 * bytes)) - 1;
        let mut width = 0;
        while max != 0 { width += 1; max /= 85; }
        width
    }

    pub fn from_base85(encoded: &str) -> Result<Self, String> {
        let (size, payload) = encoded.split_once(':').ok_or("missing DNA length prefix")?;
        let size = size.parse::<usize>().map_err(|_| "invalid DNA length")?;
        let count = size.div_ceil(4);
        let expected = (count / 16) * 20 + Self::base85_width(count % 16);
        if payload.len() != expected { return Err("incorrect Base85 payload length".into()); }
        let mut bytes = Vec::with_capacity(count);
        for block in payload.as_bytes().chunks(20) {
            let mut value = 0u128;
            for digit in block {
                let digit = Self::BASE85.iter().position(|b| b == digit).ok_or("invalid Base85 digit")?;
                value = value.checked_mul(85).and_then(|v| v.checked_add(digit as u128)).ok_or("Base85 integer overflow")?;
            }
            let n = (count - bytes.len()).min(16);
            let decoded = value.to_le_bytes();
            if decoded[n..].iter().any(|&b| b != 0) { return Err("Base85 block overflow".into()); }
            bytes.extend_from_slice(&decoded[..n]);
        }
        if size % 4 != 0 && bytes.last().is_some_and(|b| *b >> (2 * (size % 4)) != 0) {
            return Err("nonzero DNA padding".into());
        }
        Ok(Self::from_packed_2bit(bytes, size))
    }

    /// Construct a packed integer with explicit nucleotide length (0..=64).
    pub fn from_sized_u128(value: u128, size: usize) -> Result<Self, String> {
        if size > 64 || (size < 64 && value >> (2 * size) != 0) {
            return Err("integer does not fit requested DNA length".into());
        }
        Ok(Self::from_packed_2bit(value.to_le_bytes()[..size.div_ceil(4)].to_vec(), size))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn mapper_safe_alphabet() {
        for value in 0..=255 {
            let dna = IntToDna::from_sized_u128(value, 4).unwrap();
            let encoded = dna.to_base85();
            assert!(!encoded.contains('@') && !encoded.contains('|'));
            assert_eq!(IntToDna::from_base85(&encoded).unwrap(), dna);
        }
        assert!(IntToDna::from_base85("4:0@").is_err());
        assert!(IntToDna::from_base85("4:0|").is_err());
        assert!(IntToDna::from_base85("4:0,").is_ok());
        assert!(IntToDna::from_base85("4:0.").is_ok());
    }

    #[test]
    fn roundtrip() {
        for size in 0..=257 {
            let dna = IntToDna::new("TGCA".repeat(65).as_bytes()[..size].to_vec());
            assert_eq!(IntToDna::from_base85(&dna.to_base85()).unwrap(), dna);
        }
        let dna = IntToDna::from_sized_u128(u128::MAX, 64).unwrap();
        assert_eq!(dna.to_base85().len(), 23);
        assert_eq!(IntToDna::from_base85(&dna.to_base85()).unwrap(), dna);
        assert!(IntToDna::from_base85("4:~~").is_err());
        assert!(IntToDna::from_base85("1:04").is_err());
        assert!(IntToDna::from_sized_u128(4, 1).is_err());
    }
}
