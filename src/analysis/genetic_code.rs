/// Código genético NCBI. Los 64 símbolos siguen el orden de codones TTT, TTC, TTA, TTG, TCT…
/// (base 1, base 2 y base 3 recorriendo T, C, A, G), con índice = 16*b1 + 4*b2 + b3.
pub struct GeneticCode {
    pub id: u8,
    pub name: &'static str,
    aas: &'static str,
    starts: &'static str,
}

/// Posición en `CODES` del código que nombra un qualifier `transl_table`.
pub fn position_of_table(value: &str) -> Option<usize> {
    let id = value.trim().parse::<u8>().ok()?;
    CODES.iter().position(|code| code.id == id)
}

impl GeneticCode {
    /// Nombre para mostrar; `name` es el nombre NCBI.
    pub fn label(&self) -> &'static str {
        match crate::i18n::lang() {
            crate::i18n::Lang::En => self.name,
            crate::i18n::Lang::Es => self.spanish_name(),
        }
    }

    fn spanish_name(&self) -> &'static str {
        match self.id {
            1 => "Estándar",
            2 => "Mitocondrial de vertebrados",
            3 => "Mitocondrial de levaduras",
            4 => "Mitocondrial de mohos, protozoos y celentéreos; Mycoplasma/Spiroplasma",
            5 => "Mitocondrial de invertebrados",
            6 => "Nuclear de ciliados, dasicladáceas y Hexamita",
            9 => "Mitocondrial de equinodermos y platelmintos",
            10 => "Nuclear de Euplotes",
            11 => "Bacterias, arqueas y plastos de plantas",
            12 => "Nuclear alternativo de levaduras",
            13 => "Mitocondrial de ascidias",
            14 => "Mitocondrial alternativo de platelmintos",
            15 => "Nuclear de Blepharisma",
            16 => "Mitocondrial de clorofíceas",
            21 => "Mitocondrial de trematodos",
            22 => "Mitocondrial de Scenedesmus obliquus",
            23 => "Mitocondrial de Thraustochytrium",
            24 => "Mitocondrial de Rhabdopleuridae",
            25 => "SR1 y Gracilibacteria",
            26 => "Nuclear de Pachysolen tannophilus",
            29 => "Nuclear de Mesodinium",
            30 => "Nuclear de peritricos",
            32 => "Plastos de Balanophoraceae",
            33 => "Mitocondrial de Cephalodiscidae UAA-Tyr",
            _ => self.name,
        }
    }

    pub fn aa(&self, idx: usize) -> char {
        self.aas.as_bytes()[idx] as char
    }

    /// Codones (con T) que codifican `amino_acid`, en orden NCBI.
    pub fn codons_for(&self, amino_acid: char) -> Vec<String> {
        (0..64)
            .filter(|&index| self.aa(index) == amino_acid)
            .map(crate::analysis::codon_usage::codon_text)
            .collect()
    }

    pub fn is_stop(&self, idx: usize) -> bool {
        self.aas.as_bytes()[idx] == b'*'
    }

    /// Codones de inicio que admite la tabla (marcados con M).
    pub fn is_start(&self, idx: usize) -> bool {
        self.starts.as_bytes()[idx] == b'M'
    }
}

pub static CODES: [GeneticCode; 24] = [
    GeneticCode {
        id: 1,
        name: "Standard",
        aas: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "---M------**--*----M---------------M----------------------------",
    },
    GeneticCode {
        id: 2,
        name: "Vertebrate Mitochondrial",
        aas: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        starts: "----------**--------------------MMMM----------**---M------------",
    },
    GeneticCode {
        id: 3,
        name: "Yeast Mitochondrial",
        aas: "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "----------**----------------------MM---------------M------------",
    },
    GeneticCode {
        id: 4,
        name: "Mold/Protozoan/Coelenterate Mito. & Mycoplasma/Spiroplasma",
        aas: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "--MM------**-------M------------MMMM---------------M------------",
    },
    GeneticCode {
        id: 5,
        name: "Invertebrate Mitochondrial",
        aas: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        starts: "---M------**--------------------MMMM---------------M------------",
    },
    GeneticCode {
        id: 6,
        name: "Ciliate, Dasycladacean & Hexamita Nuclear",
        aas: "FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "--------------*--------------------M----------------------------",
    },
    GeneticCode {
        id: 9,
        name: "Echinoderm & Flatworm Mitochondrial",
        aas: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        starts: "----------**-----------------------M---------------M------------",
    },
    GeneticCode {
        id: 10,
        name: "Euplotid Nuclear",
        aas: "FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "----------**-----------------------M----------------------------",
    },
    GeneticCode {
        id: 11,
        name: "Bacterial, Archaeal & Plant Plastid",
        aas: "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "---M------**--*----M------------MMMM---------------M------------",
    },
    GeneticCode {
        id: 12,
        name: "Alternative Yeast Nuclear",
        aas: "FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "----------**--*----M---------------M----------------------------",
    },
    GeneticCode {
        id: 13,
        name: "Ascidian Mitochondrial",
        aas: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
        starts: "---M------**----------------------MM---------------M------------",
    },
    GeneticCode {
        id: 14,
        name: "Alternative Flatworm Mitochondrial",
        aas: "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        starts: "-----------*-----------------------M----------------------------",
    },
    GeneticCode {
        id: 15,
        name: "Blepharisma Nuclear",
        aas: "FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "----------*---*--------------------M----------------------------",
    },
    GeneticCode {
        id: 16,
        name: "Chlorophycean Mitochondrial",
        aas: "FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "----------*---*--------------------M----------------------------",
    },
    GeneticCode {
        id: 21,
        name: "Trematode Mitochondrial",
        aas: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        starts: "----------**-----------------------M---------------M------------",
    },
    GeneticCode {
        id: 22,
        name: "Scenedesmus obliquus Mitochondrial",
        aas: "FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "------*---*---*--------------------M----------------------------",
    },
    GeneticCode {
        id: 23,
        name: "Thraustochytrium Mitochondrial",
        aas: "FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "--*-------**--*-----------------M--M---------------M------------",
    },
    GeneticCode {
        id: 24,
        name: "Rhabdopleuridae Mitochondrial",
        aas: "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        starts: "---M------**-------M---------------M---------------M------------",
    },
    GeneticCode {
        id: 25,
        name: "SR1 & Gracilibacteria",
        aas: "FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "---M------**-----------------------M---------------M------------",
    },
    GeneticCode {
        id: 26,
        name: "Pachysolen tannophilus Nuclear",
        aas: "FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "----------**--*----M---------------M----------------------------",
    },
    GeneticCode {
        id: 29,
        name: "Mesodinium Nuclear",
        aas: "FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "--------------*--------------------M----------------------------",
    },
    GeneticCode {
        id: 30,
        name: "Peritrich Nuclear",
        aas: "FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "--------------*--------------------M----------------------------",
    },
    GeneticCode {
        id: 32,
        name: "Balanophoraceae Plastid",
        aas: "FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        starts: "---M------*---*----M------------MMMM---------------M------------",
    },
    GeneticCode {
        id: 33,
        name: "Cephalodiscidae Mitochondrial UAA-Tyr",
        aas: "FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        starts: "---M-------*-------M---------------M---------------M------------",
    },
];

#[cfg(test)]
mod tests {
    use super::*;

    const ATG: usize = 35; // A=2, T=0, G=3 -> 2*16 + 0*4 + 3

    #[test]
    fn tables_are_well_formed() {
        for c in CODES.iter() {
            assert_eq!(c.aas.len(), 64, "tabla {}", c.id);
            assert_eq!(c.starts.len(), 64, "tabla {}", c.id);
            assert!(c.is_start(ATG), "tabla {} sin ATG como inicio", c.id);
            assert!(
                (0..64).any(|i| c.is_stop(i)),
                "tabla {} sin codones de parada",
                c.id
            );
        }
    }

    #[test]
    fn codons_for_lists_synonyms_in_ncbi_order() {
        assert_eq!(CODES[0].codons_for('M'), ["ATG"]);
        assert_eq!(CODES[0].codons_for('F'), ["TTT", "TTC"]);
        assert_eq!(CODES[1].codons_for('W'), ["TGA", "TGG"]);
    }

    #[test]
    fn differences_from_standard() {
        let std = &CODES[0];
        let vmt = CODES.iter().find(|c| c.id == 2).unwrap();
        // TGA: parada en la estándar, Trp en la mitocondrial de vertebrados
        let tga = 3 * 4 + 2; // T=0, G=3, A=2
        assert!(std.is_stop(tga));
        assert_eq!(vmt.aa(tga), 'W');
        // AGA: Arg en la estándar, parada en la mitocondrial de vertebrados
        let aga = 2 * 16 + 3 * 4 + 2;
        assert_eq!(std.aa(aga), 'R');
        assert!(vmt.is_stop(aga));
    }
}
