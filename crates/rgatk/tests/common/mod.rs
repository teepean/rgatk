//! Helpers shared by the integration tests that compare rgatk output with GATK goldens.
use std::path::Path;

/// Every record of a BAM as its raw decompressed block: `block_size` followed by the record bytes.
pub fn raw_blocks(path: &Path) -> Vec<Vec<u8>> {
    use std::io::Read;
    let mut r = noodles::bgzf::io::Reader::new(std::fs::File::open(path).unwrap());
    let mut all = Vec::new();
    r.read_to_end(&mut all).unwrap();
    let u32_at = |p: usize| u32::from_le_bytes(all[p..p + 4].try_into().unwrap()) as usize;
    assert_eq!(&all[..4], b"BAM\x01", "{}", path.display());
    let mut p = 8 + u32_at(4); // magic, l_text, text
    let n_ref = u32_at(p);
    p += 4;
    for _ in 0..n_ref {
        p += 4 + u32_at(p) + 4; // l_name, name, l_ref
    }
    let mut blocks = Vec::new();
    while p < all.len() {
        let n = 4 + u32_at(p);
        blocks.push(all[p..p + n].to_vec());
        p += n;
    }
    blocks
}

/// The first record whose raw block differs (index, name and first differing byte offset).
pub fn first_block_difference(expected: &Path, actual: &Path) -> Option<String> {
    let (e, a) = (raw_blocks(expected), raw_blocks(actual));
    if e.len() != a.len() {
        return Some(format!("record count {} vs {}", e.len(), a.len()));
    }
    for (i, (x, y)) in e.iter().zip(&a).enumerate() {
        if x != y {
            let off = x
                .iter()
                .zip(y)
                .position(|(p, q)| p != q)
                .unwrap_or(x.len().min(y.len()));
            let name_len = x[12] as usize;
            let name = String::from_utf8_lossy(&x[36..36 + name_len.saturating_sub(1)]);
            return Some(format!(
                "record {i} ({name}) differs at byte {off} of {}/{} (expected {:02x?}, actual {:02x?})",
                x.len(),
                y.len(),
                x.get(off..(off + 8).min(x.len())),
                y.get(off..(off + 8).min(y.len()))
            ));
        }
    }
    None
}
