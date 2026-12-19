//! Workstream C: Composition-aware elemental formulas and isotope envelope convolution.
//!
//! Glycans are carbon-poor and oxygen-rich per dalton compared to averagine
//! (Senko, Beu & McLafferty 1995, DOI 10.1016/1044-0305(95)00017-8), so computing
//! the exact elemental formula (`peptide + glycan`) yields accurate M..M+4 envelopes.

use super::GlycanComposition;

/// Elemental formula for intact glycopeptide isotope envelope calculation.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq, Hash)]
pub struct ElementalFormula {
    pub c: u16,
    pub h: u16,
    pub n: u16,
    pub o: u16,
    pub s: u16,
    pub p: u16,
}

impl ElementalFormula {
    /// Add another formula into `self`.
    pub fn add(&mut self, other: &Self) {
        self.c = self.c.saturating_add(other.c);
        self.h = self.h.saturating_add(other.h);
        self.n = self.n.saturating_add(other.n);
        self.o = self.o.saturating_add(other.o);
        self.s = self.s.saturating_add(other.s);
        self.p = self.p.saturating_add(other.p);
    }

    /// Elemental formula of a glycan composition (neutral residue increments).
    pub fn from_glycan(g: &GlycanComposition) -> Self {
        Self {
            c: (g.hex as u16) * 6
                + (g.hexnac as u16) * 8
                + (g.dhex as u16) * 6
                + (g.neuac as u16) * 11
                + (g.neugc as u16) * 11
                + (g.xyl as u16) * 5,
            h: (g.hex as u16) * 10
                + (g.hexnac as u16) * 13
                + (g.dhex as u16) * 10
                + (g.neuac as u16) * 17
                + (g.neugc as u16) * 17
                + (g.xyl as u16) * 8
                + (g.pho as u16),
            n: (g.hexnac as u16) + (g.neuac as u16) + (g.neugc as u16),
            o: (g.hex as u16) * 5
                + (g.hexnac as u16) * 5
                + (g.dhex as u16) * 4
                + (g.neuac as u16) * 8
                + (g.neugc as u16) * 9
                + (g.xyl as u16) * 4
                + (g.pho as u16) * 3
                + (g.sulf as u16) * 3,
            s: g.sulf as u16,
            p: g.pho as u16,
        }
    }

    /// Elemental formula of an unmodified peptide sequence (including terminal H2O).
    pub fn from_peptide(seq: &str) -> Self {
        let mut f = Self {
            c: 0,
            h: 2,
            n: 0,
            o: 1,
            s: 0,
            p: 0,
        };
        for b in seq.bytes() {
            let (c, h, n, o, s) = match b {
                b'A' => (3, 5, 1, 1, 0),
                b'R' => (6, 12, 4, 1, 0),
                b'N' => (4, 6, 2, 2, 0),
                b'D' => (4, 5, 1, 3, 0),
                b'C' => (3, 5, 1, 1, 1),
                b'E' => (5, 7, 1, 3, 0),
                b'Q' => (5, 8, 2, 2, 0),
                b'G' => (2, 3, 1, 1, 0),
                b'H' => (6, 7, 3, 1, 0),
                b'I' => (6, 11, 1, 1, 0),
                b'L' => (6, 11, 1, 1, 0),
                b'K' => (6, 12, 2, 1, 0),
                b'M' => (5, 9, 1, 1, 1),
                b'F' => (9, 9, 1, 1, 0),
                b'P' => (5, 7, 1, 1, 0),
                b'S' => (3, 5, 1, 2, 0),
                b'T' => (4, 7, 1, 2, 0),
                b'W' => (11, 10, 2, 1, 0),
                b'Y' => (9, 9, 1, 2, 0),
                b'V' => (5, 9, 1, 1, 0),
                _ => (0, 0, 0, 0, 0),
            };
            f.c += c;
            f.h += h;
            f.n += n;
            f.o += o;
            f.s += s;
        }
        f
    }

    /// Compute normalized `M..=M+4` isotope envelope (base peak = 100.0) via binomial/polynomial convolution.
    pub fn isotope_envelope(&self) -> [f64; 5] {
        let mut dist = [1.0_f64, 0.0, 0.0, 0.0, 0.0];
        // Natural abundances (IUPAC 2021): 13C=0.0107, 2H=0.000115, 15N=0.00368, 17O=0.00038, 18O=0.00205, 33S=0.0075, 34S=0.0425
        dist = convolve_binary(dist, self.c, 0.0107);
        dist = convolve_binary(dist, self.h, 0.000115);
        dist = convolve_binary(dist, self.n, 0.00368);
        dist = convolve_oxygen(dist, self.o);
        dist = convolve_sulfur(dist, self.s);

        let max_p = dist.iter().copied().fold(0.0_f64, f64::max).max(1e-12);
        for v in &mut dist {
            *v = (*v / max_p) * 100.0;
        }
        dist
    }
}

fn convolve_binary(mut dist: [f64; 5], count: u16, p1: f64) -> [f64; 5] {
    if count == 0 {
        return dist;
    }
    let p0 = 1.0 - p1;
    // Fast exponentiation-by-squaring for a 5-rung polynomial
    let mut base = [p0, p1, 0.0, 0.0, 0.0];
    let mut acc = [1.0, 0.0, 0.0, 0.0, 0.0];
    let mut n = count;
    while n > 0 {
        if (n & 1) == 1 {
            acc = poly_mul5(acc, base);
        }
        n >>= 1;
        if n > 0 {
            base = poly_mul5(base, base);
        }
    }
    dist = poly_mul5(dist, acc);
    dist
}

fn convolve_oxygen(dist: [f64; 5], count: u16) -> [f64; 5] {
    if count == 0 {
        return dist;
    }
    let p1 = 0.00038;
    let p2 = 0.00205;
    let p0 = 1.0 - p1 - p2;
    let mut base = [p0, p1, p2, 0.0, 0.0];
    let mut acc = [1.0, 0.0, 0.0, 0.0, 0.0];
    let mut n = count;
    while n > 0 {
        if (n & 1) == 1 {
            acc = poly_mul5(acc, base);
        }
        n >>= 1;
        if n > 0 {
            base = poly_mul5(base, base);
        }
    }
    poly_mul5(dist, acc)
}

fn convolve_sulfur(dist: [f64; 5], count: u16) -> [f64; 5] {
    if count == 0 {
        return dist;
    }
    let p1 = 0.0075;
    let p2 = 0.0425;
    let p0 = 1.0 - p1 - p2;
    let mut base = [p0, p1, p2, 0.0, 0.0];
    let mut acc = [1.0, 0.0, 0.0, 0.0, 0.0];
    let mut n = count;
    while n > 0 {
        if (n & 1) == 1 {
            acc = poly_mul5(acc, base);
        }
        n >>= 1;
        if n > 0 {
            base = poly_mul5(base, base);
        }
    }
    poly_mul5(dist, acc)
}

#[inline]
fn poly_mul5(a: [f64; 5], b: [f64; 5]) -> [f64; 5] {
    let mut out = [0.0_f64; 5];
    for i in 0..5 {
        for j in 0..(5 - i) {
            out[i + j] += a[i] * b[j];
        }
    }
    out
}

/// Cosine similarity between two 5-rung isotope envelopes in `[0.0, 1.0]`.
pub fn envelope_cosine_similarity(a: &[f64; 5], b: &[f64; 5]) -> f64 {
    let mut dot = 0.0;
    let mut na = 0.0;
    let mut nb = 0.0;
    for i in 0..5 {
        dot += a[i] * b[i];
        na += a[i] * a[i];
        nb += b[i] * b[i];
    }
    if na <= 0.0 || nb <= 0.0 {
        0.0
    } else {
        (dot / (na.sqrt() * nb.sqrt())).clamp(0.0, 1.0)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_igg_fc_glycopeptide_isotope_envelope() {
        // Worked example from §7.2: EEQYNSTYR + Hex(4)HexNAc(4)
        let mut f = ElementalFormula::from_peptide("EEQYNSTYR");
        let g = GlycanComposition::new(4, 4, 0, 0);
        f.add(&ElementalFormula::from_glycan(&g));
        assert_eq!((f.c, f.h, f.n, f.o), (106, 164, 18, 60));

        let env = f.isotope_envelope();
        // M+1 is base peak (100.0), M is ~79.7, M+2 is ~72.0, M+3 is ~37.9
        assert!((env[1] - 100.0).abs() < 1e-6);
        assert!((env[0] - 79.7).abs() < 2.0, "M={}", env[0]);
        assert!((env[2] - 72.0).abs() < 2.5, "M+2={}", env[2]);
        assert!((env[3] - 37.9).abs() < 2.5, "M+3={}", env[3]);
    }
}
