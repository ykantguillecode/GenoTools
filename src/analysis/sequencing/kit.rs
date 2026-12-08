//! Secuencias del kit de ONT en los extremos del consenso (códigos de barras y colas PCR).

use crate::analysis::alignment;
use crate::analysis::iupac::reverse_complement;
use crate::analysis::sequencing::consensus::CONFIG;
use crate::analysis::sequencing::report::KitTrim;

// Porechop adapters.py @109e437 (GPL-3); coinciden con Dorado barcode_kits.cpp @651980f.
const BARCODES: [&str; 96] = [
    "AAGAAAGTTGTCGGTGTCTTTGTG",
    "TCGATTCCGTTTGTAGTCGTCTGT",
    "GAGTCTTGTGTCCCAGTTACCAGG", // BC01-BC03
    "TTCGGATTCTATCGTGTTTCCCTA",
    "CTTGTCCAGGGTTTGTGTAACCTT",
    "TTCTCGCAAAGGCAGAAAGTAGTC", // BC04-BC06
    "GTGTTACCGTGGGAATGAATCCTT",
    "TTCAGGGAACAAACCAAGTTACGT",
    "AACTAGGCACAGCGAGTCTTGGTT", // BC07-BC09
    "AAGCGTTGAAACCTTTGTCCTCTC",
    "GTTTCATCTATCGGAGGGAATGGA",
    "CAGGTAGAAAGAAGCAGAATCGGA", // BC10-BC12
    "AGAACGACTTCCATACTCGTGTGA",
    "AACGAGTCTCTTGGGACCCATAGA",
    "AGGTCTACCTCGCTAACACCACTG", // BC13-BC15
    "CGTCAACTGACAGTGGTTCGTACT",
    "ACCCTCCAGGAAAGTACCTCTGAT",
    "CCAAACCCAACAACCTAGATAGGC", // BC16-BC18
    "GTTCCTCGTGCAGTGTCAAGAGAT",
    "TTGCGTCCTGTTACGAGAACTCAT",
    "GAGCCTCTCATTGTCCGTTCTCTA", // BC19-BC21
    "ACCACTGCCATGTATCAAAGTACG",
    "CTTACTACCCAGTGAACCTCCTCG",
    "GCATAGTTCTGCATGATGGGTTAG", // BC22-BC24
    "GTAAGTTGGGTATGCAACGCAATG",
    "CATACAGCGACTACGCATTCTCAT",
    "CGACGGTTAGATTCACCTCTTACA", // BC25-BC27
    "TGAAACCTAAGAAGGCACCGTATC",
    "CTAGACACCTTGGGTTGACAGACC",
    "TCAGTGAGGATCTACTTCGACCCA", // BC28-BC30
    "TGCGTACAGCAATCAGTTACATTG",
    "CCAGTAGAAGTCCGACAACGTCAT",
    "CAGACTTGGTACGGTTGGGTAACT", // BC31-BC33
    "GGACGAAGAACTCAAGTCAAAGGC",
    "CTACTTACGAAGCTGAGGGACTGC",
    "ATGTCCCAGTTAGAGGAGGAAACA", // BC34-BC36
    "GCTTGCGATTGATGCTTAGTATCA",
    "ACCACAGGAGGACGATACAGAGAA",
    "CCACAGTGTCAACTAGAGCCTCTC", // BC37-BC39
    "TAGTTTGGATGACCAAGGATAGCC",
    "GGAGTTCGTCCAGAGAAGTACACG",
    "CTACGTGTAAGGCATACCTGCCAG", // BC40-BC42
    "CTTTCGTTGTTGACTCGACGGTAG",
    "AGTAGAAAGGGTTCCTTCCCACTC",
    "GATCCAACAGAGATGCCTTCAGTG", // BC43-BC45
    "GCTGTGTTCCACTTCATTCTCCTG",
    "GTGCAACTTTCCCACAGGTAGTTC",
    "CATCTGGAACGTGGTACACCTGTA", // BC46-BC48
    "ACTGGTGCAGCTTTGAACATCTAG",
    "ATGGACTTTGGTAACTTCCTGCGT",
    "GTTGAATGAGCCTACTGGGTCCTC", // BC49-BC51
    "TGAGAGACAAGATTGTTCGTGGAC",
    "AGATTCAGACCGTCTCATGCAAAG",
    "CAAGAGCTTTGACTAAGGAGCATG", // BC52-BC54
    "TGGAAGATGAGACCCTGATCTACG",
    "TCACTACTCAACAGGTGGCATGAA",
    "GCTAGGTCAATCTCCTTCGGAAGT", // BC55-BC57
    "CAGGTTACTCCTCCGTGAGTCTGA",
    "TCAATCAAGAAGGGAAAGCAAGGT",
    "CATGTTCAACCAAGGCTTCTATGG", // BC58-BC60
    "AGAGGGTACTATGTGCCTCAGCAC",
    "CACCCACACTTACTTCAGGACGTA",
    "TTCTGAAGTTCCTGGGTCTTGAAC", // BC61-BC63
    "GACAGACACCGTTCATCGACTTTC",
    "TTCTCAGTCTTCCTCCAGACAAGG",
    "CCGATCCTTGTGGCTTCTAACTTC", // BC64-BC66
    "GTTTGTCATACTCGTGTGCTCACC",
    "GAATCTAAGCAAACACGAAGGTGG",
    "TACAGTCCGAGCCTCATGTGATCT", // BC67-BC69
    "ACCGAGATCCTACGAATGGAGTGT",
    "CCTGGGAGCATCAGGTAGTAACAG",
    "TAGCTGACTGTCTTCCATACCGAC", // BC70-BC72
    "AAGAAACAGGATGACAGAACCCTC",
    "TACAAGCATCCCAACACTTCCACT",
    "GACCATTGTGATGAACCCTGTTGT", // BC73-BC75
    "ATGCTTGTTACATCAACCCTGGAC",
    "CGACCTGTTTCTCAGGGATACAAC",
    "AACAACCGAACCTTTGAATCAGAA", // BC76-BC78
    "TCTCGGAGATAGTTCTCACTGCTG",
    "CGGATGAACATAGGATAGCGATTC",
    "CCTCATCTTGTGAAGTTGTTTCGG", // BC79-BC81
    "ACGGTATGTCGAGTTCCAGGACTA",
    "TGGCTTGATCTAGGTAAGGTCGAA",
    "GTAGTGGACCTAGAACCTGTGCCA", // BC82-BC84
    "AACGGAGGAGTTAGTTGGATGATC",
    "AGGTGATCCCAACAAGCGTAAGTA",
    "TACATGCTCCTGTTGTTAGGGAGG", // BC85-BC87
    "TCTTCTACTACCGATCCGAAGCAG",
    "ACAGCATCAATGTTTGGCTAGTTG",
    "GATGTAGAGGGTACGGTTTGAGGC", // BC88-BC90
    "GGCTCCATAGGAACTCACGCTACT",
    "TTGTGAGTGGAAAGATACAGGACC",
    "AGTTTCCATCACTTCAGACTTGGG", // BC91-BC93
    "GATTGTCCTCAAACTGCCACCTAC",
    "CCTGTCTGGAAGAAGAATGGACTT",
    "CTGAACGGTCATAGAGTCCACCAT", // BC94-BC96
];
const TAIL_F: &str = "TTTCTGTTGGTGCTGATATTGC";
const TAIL_R: &str = "ACTTGCCTGTCGCTCTATCTTC";
// Flanco interior de los códigos nativos (Dorado `NB_1st_REAR`); demasiado corto para buscarlo solo.
const NATIVE_FLANK: &str = "CAGCACCT";
/// Bases allowed before each element.
const MAX_LEAD: usize = 16;
const MIN_IDENTITY: f32 = 85.0;
const MIN_INSERT: usize = 20;

/// `(name, sequence)` of every kit element, in both orientations.
fn elements() -> Vec<(String, String)> {
    BARCODES
        .iter()
        .enumerate()
        .map(|(i, &sequence)| (format!("BC{:02}", i + 1), sequence))
        .chain([
            (tr!("forward tail", "cola directa").to_owned(), TAIL_F),
            (tr!("reverse tail", "cola inversa").to_owned(), TAIL_R),
        ])
        .flat_map(|(name, sequence)| {
            let reverse = reverse_complement(sequence, false);
            [(name.clone(), sequence.to_owned()), (name, reverse)]
        })
        .collect()
}

/// Length of the chain of kit elements at the 5′ end, with their names.
// Encadenado desde fuera: con insertos cortos, una ventana fija alcanzaría la cola del extremo opuesto.
fn trim_start(sequence: &str, elements: &[(String, String)]) -> (usize, Vec<String>) {
    let mut pos = 0;
    let mut names = Vec::new();
    for _ in 0..4 {
        let hit = elements
            .iter()
            .filter_map(|(name, element)| {
                let end = (pos + MAX_LEAD + element.len() + 4).min(sequence.len());
                let a = alignment::align_pairwise(element, &sequence[pos..end], &CONFIG);
                (a.score > 0
                    && a.identity >= MIN_IDENTITY
                    && a.query_end - a.query_start + 2 >= element.len()
                    && a.target_start <= MAX_LEAD)
                    .then_some((name, a))
            })
            .min_by_key(|(_, a)| (a.target_start, -a.score));
        let Some((name, a)) = hit else {
            break;
        };
        pos += a.target_end;
        names.push(name.clone());
    }
    if pos > 0 && sequence[pos..].starts_with(NATIVE_FLANK) {
        pos += NATIVE_FLANK.len();
    }
    (pos, names)
}

/// `None` when no end carries kit sequences, or when almost nothing would be left.
pub(super) fn find(sequence: &str) -> Option<KitTrim> {
    let elements = elements();
    let (start, start_names) = trim_start(sequence, &elements);
    let (end, end_names) = trim_start(&reverse_complement(sequence, false), &elements);
    if (start == 0 && end == 0) || start + end + MIN_INSERT > sequence.len() {
        return None;
    }
    Some(KitTrim {
        start,
        end,
        start_names: start_names.join(" + "),
        end_names: end_names.join(" + "),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn random_dna(state: &mut u64, len: usize) -> String {
        (0..len)
            .map(|_| {
                *state ^= *state << 13;
                *state ^= *state >> 7;
                *state ^= *state << 17;
                char::from(b"ACGT"[(*state % 4) as usize])
            })
            .collect()
    }

    fn rc(sequence: &str) -> String {
        reverse_complement(sequence, false)
    }

    fn pcr_construct(insert: &str) -> String {
        let bc = BARCODES[6];
        format!("GAC{bc}{TAIL_F}{insert}{}{}GTC", rc(TAIL_R), rc(bc))
    }

    #[test]
    fn finds_pcr_barcodes_and_tails_on_both_ends() {
        let insert = random_dna(&mut 0x9E37_79B9_7F4A_7C15, 60);

        assert_eq!(
            find(&pcr_construct(&insert)),
            Some(KitTrim {
                start: 49,
                end: 49,
                start_names: "BC07 + forward tail".to_owned(),
                end_names: "BC07 + reverse tail".to_owned(),
            })
        );
    }

    #[test]
    fn tolerates_two_errors_in_a_barcode() {
        let insert = random_dna(&mut 0x9E37_79B9_7F4A_7C15, 60);
        let mut sequence = pcr_construct(&insert).into_bytes();
        for i in [3 + 6, 3 + 15] {
            sequence[i] = if sequence[i] == b'A' { b'C' } else { b'A' };
        }

        let kit = find(&String::from_utf8(sequence).expect("ascii")).expect("kit");

        assert_eq!(kit.start, 49);
    }

    #[test]
    fn native_flank_is_included() {
        let insert = random_dna(&mut 0x9E37_79B9_7F4A_7C15, 60);
        let bc = BARCODES[0];
        let sequence = format!("AAGGTTAA{}CAGCACCT{insert}AGGTGCTG{bc}TTAACCTT", rc(bc));

        let kit = find(&sequence).expect("kit");

        assert_eq!((kit.start, kit.end), (8 + 24 + 8, 8 + 24 + 8));
    }

    #[test]
    fn random_sequences_have_no_kit() {
        let mut state = 0x9E37_79B9_7F4A_7C15;
        for _ in 0..50 {
            assert_eq!(find(&random_dna(&mut state, 200)), None);
        }
    }

    #[test]
    fn a_partial_barcode_at_the_edge_is_ignored() {
        let insert = random_dna(&mut 0x9E37_79B9_7F4A_7C15, 100);

        assert_eq!(find(&format!("{}{insert}", &BARCODES[0][12..])), None);
    }

    #[test]
    fn short_insert_is_kept_whole() {
        let insert = random_dna(&mut 0x9E37_79B9_7F4A_7C15, 10);

        assert_eq!(find(&pcr_construct(&insert)), None);
    }
}
