//! Genome build (GRCh37 / GRCh38) detection from VCF headers and positions.

use crate::util::norm_chrom;
use crate::vcf::VcfHeader;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Build {
    GRCh37,
    GRCh38,
}

impl std::fmt::Display for Build {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(match self {
            Build::GRCh37 => "GRCh37",
            Build::GRCh38 => "GRCh38",
        })
    }
}

impl std::str::FromStr for Build {
    type Err = anyhow::Error;
    fn from_str(s: &str) -> anyhow::Result<Build> {
        match s.to_ascii_lowercase().as_str() {
            "grch37" | "hg19" | "b37" | "37" => Ok(Build::GRCh37),
            "grch38" | "hg38" | "b38" | "38" => Ok(Build::GRCh38),
            _ => anyhow::bail!("unknown build '{s}' (use GRCh37 or GRCh38)"),
        }
    }
}

/// (chrom, GRCh37 length, GRCh38 length)
const LENGTHS: &[(&str, u64, u64)] = &[
    ("1", 249250621, 248956422),
    ("2", 243199373, 242193529),
    ("3", 198022430, 198295559),
    ("4", 191154276, 190214555),
    ("5", 180915260, 181538259),
    ("6", 171115067, 170805979),
    ("7", 159138663, 159345973),
    ("8", 146364022, 145138636),
    ("9", 141213431, 138394717),
    ("10", 135534747, 133797422),
    ("11", 135006516, 135086622),
    ("12", 133851895, 133275309),
    ("13", 115169878, 114364328),
    ("14", 107349540, 107043718),
    ("15", 102531392, 101991189),
    ("16", 90354753, 90338345),
    ("17", 81195210, 83257441),
    ("18", 78077248, 80373285),
    ("19", 59128983, 58617616),
    ("20", 63025520, 64444167),
    ("21", 48129895, 46709983),
    ("22", 51304566, 50818468),
    ("X", 155270560, 156040895),
    ("Y", 59373566, 57227415),
];

pub fn chrom_length(chrom: &str, b: Build) -> Option<u64> {
    let c = norm_chrom(chrom);
    LENGTHS.iter().find(|x| x.0 == c).map(|x| if b == Build::GRCh37 { x.1 } else { x.2 })
}

/// Evidence for a build found in a header, with the reason.
pub fn from_header(h: &VcfHeader) -> Option<(Build, String)> {
    for c in &h.contigs {
        if let Some(len) = c.length {
            let n = norm_chrom(&c.id);
            if let Some(x) = LENGTHS.iter().find(|x| x.0 == n) {
                if len == x.1 && len != x.2 {
                    return Some((Build::GRCh37, format!("contig {} length {}", c.id, len)));
                }
                if len == x.2 && len != x.1 {
                    return Some((Build::GRCh38, format!("contig {} length {}", c.id, len)));
                }
            }
        }
        if let Some(a) = &c.assembly {
            if let Ok(b) = a.parse::<Build>() {
                return Some((b, format!("contig assembly={a}")));
            }
        }
    }
    let r = h.reference_line()?.to_ascii_lowercase();
    for (pat, b) in [
        ("grch38", Build::GRCh38),
        ("hg38", Build::GRCh38),
        ("hs38", Build::GRCh38),
        ("grch37", Build::GRCh37),
        ("hg19", Build::GRCh37),
        ("hs37", Build::GRCh37),
        ("human_g1k_v37", Build::GRCh37),
        ("b37", Build::GRCh37),
    ] {
        if r.contains(pat) {
            return Some((b, format!("##reference mentions {pat}")));
        }
    }
    None
}

/// Rule out a build when a position lies past the end of the chromosome in that build.
pub fn excluded_by_position(chrom: &str, max_pos: u32) -> Option<Build> {
    for b in [Build::GRCh37, Build::GRCh38] {
        if let Some(len) = chrom_length(chrom, b) {
            if max_pos as u64 > len {
                return Some(b);
            }
        }
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn detect() {
        let h = VcfHeader::parse("##contig=<ID=chr22,length=50818468>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n").unwrap();
        assert_eq!(from_header(&h).unwrap().0, Build::GRCh38);
        let h = VcfHeader::parse("##reference=file:///x/hs37d5.fa\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n").unwrap();
        assert_eq!(from_header(&h).unwrap().0, Build::GRCh37);
        assert_eq!(excluded_by_position("22", 51_000_000), Some(Build::GRCh38));
        assert_eq!("hg19".parse::<Build>().unwrap(), Build::GRCh37);
    }
}
