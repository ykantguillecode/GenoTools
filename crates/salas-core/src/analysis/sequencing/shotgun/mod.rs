//! Shotgun sequencing (plasmid or genome): QC and read filtering.

mod debruijn;
mod mapper;
mod reads;
pub(in crate::analysis::sequencing) mod variants;

use std::path::PathBuf;
use std::sync::atomic::AtomicBool;

use crate::analysis::sequencing::accumulator::analyze_paths;
use crate::analysis::sequencing::report::{
    AssembledContig, LibraryKind, MappingReport, ReadTech, SequencingFilePair, SequencingOptions,
    SequencingReport, SequencingWarning, ShotgunReport, Variant,
};
use crate::formats::{ABI_EXTENSIONS, lowercase_extension};
use crate::model::{SeqKind, Sequence, Topology, edit::replaced_many};
use debruijn::{KmerCounter, MAX_ERROR};
use mapper::RefIndex;
use variants::{MAX_VARIANTS, Pileup};

/// DNA document used as mapping reference.
pub struct ShotgunReference {
    pub name: String,
    pub residues: String,
    pub circular: bool,
}

/// QC share of the 0-100 progress.
const QC_SHARE: u32 = 20;
/// Progress reached when the read pass ends (the rest is the final summary).
const PASS_END: u32 = 95;
/// With mapping and assembly the two read passes share the range up to `PASS_END`.
const MAP_PASS_END: u32 = 60;
const ASSEMBLY_PASS_END: u32 = 90;

fn complement(b: u8) -> u8 {
    match b {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' => b'A',
        _ => b'N',
    }
}

/// Reference with `N` in the low-coverage regions and the variants above 50 % applied.
///
/// Topology and features are kept (features are remapped by `replaced_many`). Overlapping
/// variants: the most frequent wins, then the lowest position.
// shortcut: variantes que cruzan el origen de una referencia circular no se aplican; mejorar partiéndolas en dos ediciones
pub fn consensus_sequence(reference: &Sequence, mapping: &MappingReport) -> Sequence {
    let n = reference.residues.len();
    let mut out = reference.clone();
    let mut bases = std::mem::take(&mut out.residues).into_bytes();
    for r in mapping.low.iter().chain(&mapping.uncallable) {
        bases[r.start.min(n)..r.end.min(n)].fill(b'N');
    }
    out.residues = String::from_utf8(bases).unwrap_or_default();

    let mut chosen: Vec<&Variant> = Vec::new();
    let mut candidates: Vec<&Variant> = mapping
        .variants
        .iter()
        .filter(|v| v.frequency > 0.5 && n > 0)
        .collect();
    candidates.sort_by(|a, b| b.frequency.total_cmp(&a.frequency).then(a.pos.cmp(&b.pos)));
    for v in candidates {
        let (s, e) = (v.pos % n, v.pos % n + v.reference.len());
        let clash = |o: &&Variant| {
            let (os, oe) = (o.pos % n, o.pos % n + o.reference.len());
            if s == e && os == oe {
                s == os
            } else {
                s < oe && os < e
            }
        };
        if e <= n && !chosen.iter().any(clash) {
            chosen.push(v);
        }
    }
    chosen.sort_by_key(|v| v.pos % n.max(1));
    let edits: Vec<(std::ops::Range<usize>, String)> = chosen
        .iter()
        .map(|v| (v.pos % n..v.pos % n + v.reference.len(), v.alt.clone()))
        .collect();
    let (residues, features) = replaced_many(&out, &edits);
    out.residues = residues;
    out.features = features;
    out.name = trf!("{} (consensus)", "{} (consenso)", reference.name);
    out.description = trf!(
        "Consensus of shotgun reads mapped to {}: bases without enough coverage are N and variants above 50% are applied.",
        "Consenso de lecturas shotgun mapeadas a {}: las bases sin cobertura suficiente son N y se aplican las variantes de más del 50 %.",
        mapping.reference_name
    );
    out
}

/// DNA document of an assembled contig (`number` is 1-based); circular contigs open as circular.
pub fn contig_sequence(contig: &AssembledContig, number: usize) -> Sequence {
    let mut seq = Sequence::new_empty(SeqKind::Dna);
    seq.name = format!("contig_{number}");
    seq.residues = contig.sequence.clone();
    seq.topology = if contig.circular {
        Topology::Circular
    } else {
        Topology::Linear
    };
    seq.description = trf!(
        "De novo contig from shotgun reads (depth {:.1}x).",
        "Contig de novo de lecturas shotgun (profundidad {:.1}x).",
        contig.depth
    );
    seq
}

fn cancelled() -> String {
    tr!("Cancelled", "Cancelado").to_string()
}

/// Runs QC, detects the read technology and filters the reads.
///
/// `progress` goes from 0 to 100. A Sanger (`.ab1`/`.abi`) file is an error.
pub fn analyze_shotgun(
    pairs: &[SequencingFilePair],
    options: &SequencingOptions,
    reference: Option<&ShotgunReference>,
    cancel: &AtomicBool,
    progress: &mut dyn FnMut(u32),
) -> Result<SequencingReport, String> {
    let paths: Vec<PathBuf> = pairs
        .iter()
        .flat_map(|p| std::iter::once(&p.forward).chain(p.reverse.as_ref()))
        .cloned()
        .collect();
    if let Some(abi) = paths
        .iter()
        .find(|p| ABI_EXTENSIONS.contains(&lowercase_extension(p).as_str()))
    {
        return Err(trf!(
            "Shotgun mode only reads FASTQ files; remove {} or use Amplicon or Sanger mode.",
            "El modo Shotgun solo lee archivos FASTQ; quita {} o usa el modo Amplicón o Sanger.",
            abi.file_name().unwrap_or_default().to_string_lossy()
        ));
    }

    let options = SequencingOptions {
        library: LibraryKind::Shotgun,
        ..options.clone()
    };
    let mut report = analyze_paths(&paths, &options, cancel, &mut |p| {
        let done = p.bytes_processed * u64::from(QC_SHARE) / p.total_bytes.max(1);
        progress(done as u32);
    })?;

    let mixed = reads::mixed_technologies(&report.files);
    // A mixed run calls variants with the long-read rules; each file is still filtered with its own.
    let tech = match mixed {
        Some(_) => ReadTech::Long,
        None => reads::detect_tech(&report.totals),
    };
    let is_mixed = mixed.is_some();
    report.warnings.extend(mixed);
    let skipped = |path: &PathBuf| {
        report.warnings.iter().any(
            |w| matches!(w, SequencingWarning::FileSkipped { path: skipped, .. } if skipped == path),
        )
    };
    let kept: Vec<(PathBuf, ReadTech)> = paths
        .iter()
        .filter(|p| !skipped(p))
        .map(|p| {
            let summary = report.files.iter().find(|f| f.path == *p);
            let own = summary.filter(|_| is_mixed).map(reads::file_tech);
            (p.clone(), own.unwrap_or(tech))
        })
        .collect();

    let total_reads = report.totals.reads.max(1);
    let mut map = match reference {
        Some(r) => Some((
            RefIndex::new(&r.residues, r.circular)?,
            Pileup::new(r.residues.len()),
        )),
        None => None,
    };
    // Too noisy for the assembler: say so instead of producing broken contigs.
    let error = 1.0 - report.totals.mean_fidelity;
    let assemble = options.assemble && error <= MAX_ERROR;
    if options.assemble && !assemble {
        report.warnings.push(SequencingWarning::Shotgun {
            message: trf!(
                "The reads were not assembled: their mean error is {:.1}%, above the {:.0}% the assembler accepts. Use Flye or Canu for noisy long reads.",
                "No se ensamblaron las lecturas: su error medio es {:.1} %, por encima del {:.0} % que admite el ensamblador. Usa Flye o Canu para lecturas largas ruidosas.",
                error * 100.0,
                MAX_ERROR * 100.0
            ),
        });
    }
    // With a reference the k-mers are counted in a second pass, after the pileup is freed.
    let two_passes = assemble && reference.is_some();
    let pass_end = if two_passes { MAP_PASS_END } else { PASS_END };
    let mut counter = (assemble && !two_passes).then(KmerCounter::default);
    let (mut mapped, mut ambiguous) = (0u64, 0u64);
    let (mut fwd, mut rev, mut qual) = (Vec::new(), Vec::new(), Vec::new());
    let mut seen = 0u64;
    let filter = reads::for_each_read(
        &kept,
        options.quality_encoding,
        cancel,
        &mut |seq, quality, read_tech| {
            seen += 1;
            if seen.is_multiple_of(10_000) {
                // Aproximado: cuenta las lecturas conservadas, no las leídas.
                let span = u64::from(pass_end - QC_SHARE);
                let share = (seen * span / total_reads).min(span);
                progress(QC_SHARE + share as u32);
            }
            if let Some(c) = counter.as_mut() {
                c.add(seq)?;
            }
            let Some((index, pileup)) = map.as_mut() else {
                return Ok(());
            };
            fwd.clear();
            fwd.extend(seq.iter().map(u8::to_ascii_uppercase));
            rev.clear();
            rev.extend(fwd.iter().rev().map(|&b| complement(b)));
            let placed = index.place(&fwd, &rev, cancel).ok_or_else(cancelled)?;
            if let Some(p) = placed {
                mapped += 1;
                ambiguous += u64::from(p.ambiguous);
                if p.reverse {
                    qual.clear();
                    qual.extend(quality.iter().rev());
                    pileup.add(index, &p, &rev, &qual, read_tech);
                } else {
                    pileup.add(index, &p, &fwd, quality, read_tech);
                }
            }
            Ok(())
        },
    )?;

    let mapping = match (reference, map) {
        (Some(r), Some((index, pileup))) => {
            let s = pileup.finish(&index, tech);
            if mapped * 2 < filter.reads_kept {
                report.warnings.push(SequencingWarning::Shotgun {
                    message: tr!(
                        "Fewer than half of the reads map to the reference; it may not correspond to this sample.",
                        "Menos de la mitad de las lecturas mapea a la referencia; puede que no corresponda a esta muestra."
                    )
                    .to_string(),
                });
            }
            if s.variants_truncated {
                report.warnings.push(SequencingWarning::Shotgun {
                    message: trf!(
                        "Only the {} most frequent variants are listed; the rest were left out.",
                        "Solo se listan las {} variantes más frecuentes; el resto se omitió.",
                        MAX_VARIANTS
                    ),
                });
            }
            Some(MappingReport {
                reference_name: r.name.clone(),
                reference_len: r.residues.len(),
                circular: r.circular,
                mapped,
                ambiguous,
                mean_depth: s.mean_depth,
                breadth: s.breadth,
                callable: s.callable,
                bin: s.bin,
                depth_mean: s.depth_mean,
                depth_min: s.depth_min,
                low: s.low,
                uncallable: s.uncallable,
                variants: s.variants,
                variants_truncated: s.variants_truncated,
            })
        }
        _ => None,
    };

    if two_passes {
        let mut c = KmerCounter::default();
        let mut seen = 0u64;
        let span = u64::from(ASSEMBLY_PASS_END - MAP_PASS_END);
        reads::for_each_read(&kept, options.quality_encoding, cancel, &mut |seq, _, _| {
            seen += 1;
            if seen.is_multiple_of(10_000) {
                let share = (seen * span / total_reads).min(span);
                progress(MAP_PASS_END + share as u32);
            }
            c.add(seq)
        })?;
        counter = Some(c);
    }
    let mut assembly = None;
    if let Some(c) = counter {
        progress(ASSEMBLY_PASS_END);
        match c.assemble(cancel).ok_or_else(cancelled)? {
            Ok(a) => assembly = Some(a),
            Err(message) => report.warnings.push(SequencingWarning::Shotgun { message }),
        }
    }
    progress(100);

    report.shotgun = Some(ShotgunReport {
        tech,
        filter,
        mapping,
        assembly,
    });
    Ok(report)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::sequencing::report::LowRegion;
    use flate2::{Compression, write::GzEncoder};
    use std::io::Write;
    use std::path::Path;

    fn temp(name: &str) -> PathBuf {
        std::env::temp_dir().join(format!("salas-shotgun-{}-{name}", std::process::id()))
    }

    fn fastq(reads: &[(&str, char)]) -> String {
        reads
            .iter()
            .enumerate()
            .map(|(i, (seq, q))| format!("@r{i}\n{seq}\n+\n{}\n", q.to_string().repeat(seq.len())))
            .collect()
    }

    fn run(pairs: &[SequencingFilePair]) -> Result<SequencingReport, String> {
        analyze_shotgun(
            pairs,
            &SequencingOptions::default(),
            None,
            &AtomicBool::new(false),
            &mut |_| {},
        )
    }

    const SEQ: &str = "ACGTACGTAGCTAGCTAGGATCGATCGGCTAGCTAGGCTAAT";

    #[test]
    fn shotgun_skips_the_amplicon_consensus_and_pair_warnings() {
        let (r1, r2) = (temp("pair_R1.fastq"), temp("pair_R2.fastq"));
        let text = fastq(&[(SEQ, 'I'), (SEQ, 'I'), (&SEQ[..20], 'I')]);
        std::fs::write(&r1, &text).unwrap();
        std::fs::write(&r2, &text).unwrap();

        let report = run(&[SequencingFilePair::paired(r1.clone(), r2.clone())]);
        let _ = (std::fs::remove_file(&r1), std::fs::remove_file(&r2));
        let report = report.unwrap();

        assert!(report.consensus.is_none());
        assert!(report.paired_consensuses.is_empty());
        assert!(report.warnings.is_empty(), "{:?}", report.warnings);
        let shotgun = report.shotgun.expect("shotgun block");
        assert_eq!(shotgun.tech, ReadTech::Short);
        assert_eq!(shotgun.filter.reads_in, 6);
        assert_eq!(shotgun.filter.reads_kept, 4);
        assert_eq!(shotgun.filter.bases_kept, 4 * SEQ.len() as u64);
    }

    #[test]
    fn shotgun_rejects_abi_files() {
        let abi =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../tests/fixtures/ab1/A_forward.ab1");
        let error = run(&[SequencingFilePair::single(abi)]).unwrap_err();
        assert!(error.contains("A_forward.ab1"), "{error}");
    }

    #[test]
    fn shotgun_reads_gzip() {
        let path = temp("reads.fastq.gz");
        let mut encoder = GzEncoder::new(Vec::new(), Compression::fast());
        encoder
            .write_all(fastq(&[(SEQ, 'I'), (SEQ, 'I')]).as_bytes())
            .unwrap();
        std::fs::write(&path, encoder.finish().unwrap()).unwrap();

        let report = run(&[SequencingFilePair::single(path.clone())]);
        let _ = std::fs::remove_file(&path);

        assert_eq!(report.unwrap().shotgun.unwrap().filter.reads_kept, 2);
    }

    #[test]
    fn old_report_json_loads_without_shotgun() {
        let path = temp("old.fastq");
        std::fs::write(&path, fastq(&[(SEQ, 'I')])).unwrap();
        let report = run(&[SequencingFilePair::single(path.clone())]).unwrap();
        let _ = std::fs::remove_file(&path);

        let mut json = serde_json::to_value(&report).unwrap();
        json.as_object_mut().unwrap().remove("shotgun");
        let old: SequencingReport = serde_json::from_value(json).unwrap();
        assert!(old.shotgun.is_none());

        let mut options = serde_json::to_value(SequencingOptions::default()).unwrap();
        options.as_object_mut().unwrap().remove("library");
        let old: SequencingOptions = serde_json::from_value(options).unwrap();
        assert_eq!(old.library, LibraryKind::Amplicon);
    }

    fn plain_mapping(low: Vec<LowRegion>, variants: Vec<Variant>) -> MappingReport {
        MappingReport {
            reference_name: "ref".into(),
            reference_len: 0,
            circular: false,
            mapped: 0,
            ambiguous: 0,
            mean_depth: 0.0,
            breadth: 0.0,
            callable: 0.0,
            bin: 1,
            depth_mean: Vec::new(),
            depth_min: Vec::new(),
            low,
            uncallable: Vec::new(),
            variants,
            variants_truncated: false,
        }
    }

    fn var(pos: usize, reference: &str, alt: &str, frequency: f32) -> Variant {
        Variant {
            pos,
            reference: reference.into(),
            alt: alt.into(),
            depth: 20,
            forward: 5,
            reverse: 5,
            frequency,
            strand_bias: false,
            homopolymer: false,
        }
    }

    fn dna(residues: &str) -> Sequence {
        let mut s = Sequence::new_empty(crate::model::SeqKind::Dna);
        s.name = "ref".into();
        s.residues = residues.into();
        s
    }

    #[test]
    fn consensus_masks_low_coverage_with_n() {
        let low = vec![LowRegion {
            start: 2,
            end: 5,
            empty: true,
        }];
        let c = consensus_sequence(&dna("AAAAAAAAAA"), &plain_mapping(low, vec![]));
        assert_eq!(c.residues, "AANNNAAAAA");
    }

    #[test]
    fn ambiguous_only_region_is_masked() {
        let mut m = plain_mapping(vec![], vec![]);
        m.uncallable = vec![LowRegion {
            start: 2,
            end: 5,
            empty: false,
        }];
        let c = consensus_sequence(&dna("AAAAAAAAAA"), &m);
        assert_eq!(c.residues, "AANNNAAAAA");
    }

    #[test]
    fn consensus_applies_only_majority_variants() {
        let variants = vec![
            var(1, "A", "G", 0.9),
            var(4, "A", "C", 0.3),
            var(6, "A", "", 0.8),
            var(8, "", "TT", 0.7),
        ];
        let c = consensus_sequence(&dna("AAAAAAAAAA"), &plain_mapping(vec![], variants));
        // SNV en 1, deleción en 6 e inserción de TT antes de la base 8.
        assert_eq!(c.residues, "AGAAAAATTAA");
    }

    #[test]
    fn consensus_keeps_features_and_topology() {
        use crate::model::{Feature, Strand, Topology};
        let mut r = dna("AAAAAAAAAA");
        r.topology = Topology::Circular;
        r.features.push(Feature {
            name: "f".into(),
            kind: "misc".into(),
            strand: Strand::Forward,
            ranges: vec![5..9],
            qualifiers: Vec::new(),
        });
        let c = consensus_sequence(&r, &plain_mapping(vec![], vec![var(1, "A", "", 0.9)]));
        assert_eq!(c.topology, Topology::Circular);
        assert_eq!(c.residues.len(), 9);
        assert_eq!(c.features[0].ranges, vec![4..8]);
        assert_eq!(r.residues.len(), 10);
    }

    #[test]
    fn overlapping_variants_apply_once() {
        // Gana la de más frecuencia; con frecuencia igual, la de menor posición.
        let c = consensus_sequence(
            &dna("ACGTACGT"),
            &plain_mapping(vec![], vec![var(1, "CG", "", 0.6), var(2, "G", "A", 0.9)]),
        );
        assert_eq!(c.residues, "ACATACGT");
        let c = consensus_sequence(
            &dna("ACGTACGT"),
            &plain_mapping(vec![], vec![var(2, "GT", "", 0.6), var(1, "CG", "", 0.6)]),
        );
        assert_eq!(c.residues, "ATACGT");
    }

    fn genome(seed: u64, n: usize) -> String {
        let mut x = seed;
        (0..n)
            .map(|_| {
                x = x
                    .wrapping_mul(6364136223846793005)
                    .wrapping_add(1442695040888963407);
                b"ACGT"[((x >> 33) % 4) as usize] as char
            })
            .collect()
    }

    /// 100 bp reads every 5 bases, every other one reverse-complemented.
    fn tiled_fastq(g: &str) -> String {
        let reads: Vec<String> = (0..=g.len() - 100)
            .step_by(5)
            .enumerate()
            .map(|(i, s)| {
                let r = &g[s..s + 100];
                if i % 2 == 1 {
                    crate::analysis::iupac::revcomp(r)
                } else {
                    r.to_string()
                }
            })
            .collect();
        fastq(&reads.iter().map(|r| (r.as_str(), 'I')).collect::<Vec<_>>())
    }

    fn reference(g: &str, circular: bool) -> ShotgunReference {
        ShotgunReference {
            name: "ref".into(),
            residues: g.into(),
            circular,
        }
    }

    fn run_with(
        name: &str,
        reads: &str,
        reference: &ShotgunReference,
        cancel: &AtomicBool,
        progress: &mut dyn FnMut(u32),
    ) -> Result<SequencingReport, String> {
        let path = temp(name);
        std::fs::write(&path, reads).unwrap();
        let report = analyze_shotgun(
            &[SequencingFilePair::single(path.clone())],
            &SequencingOptions::default(),
            Some(reference),
            cancel,
            progress,
        );
        let _ = std::fs::remove_file(&path);
        report
    }

    #[test]
    fn identical_reference_gives_no_variants() {
        let g = genome(21, 3000);
        let mut last = 0;
        let report = run_with(
            "same.fastq",
            &tiled_fastq(&g),
            &reference(&g, true),
            &AtomicBool::new(false),
            &mut |p| {
                assert!(p >= last, "progress goes backwards");
                last = p;
            },
        )
        .unwrap();
        assert_eq!(last, 100);
        let shotgun = report.shotgun.unwrap();
        let m = shotgun.mapping.expect("mapping");
        assert_eq!(m.mapped, shotgun.filter.reads_kept);
        assert_eq!(m.ambiguous, 0);
        assert!(m.variants.is_empty(), "{:?}", m.variants);
        assert!(m.mean_depth > 15.0 && m.breadth > 0.99, "{m:?}");
        assert!(report.warnings.is_empty(), "{:?}", report.warnings);
        assert_eq!((m.reference_len, m.circular), (3000, true));
    }

    /// A long noisy (Q10) read file that is not on the reference region under test.
    fn long_fastq(g: &str) -> String {
        fastq(&[(&g[1500..3000], '+')])
    }

    fn run_files(
        name: &str,
        files: &[String],
        reference: Option<&ShotgunReference>,
    ) -> SequencingReport {
        let paths: Vec<PathBuf> = files
            .iter()
            .enumerate()
            .map(|(i, text)| {
                let path = temp(&format!("{name}_{i}.fastq"));
                std::fs::write(&path, text).unwrap();
                path
            })
            .collect();
        let pairs: Vec<_> = paths
            .iter()
            .map(|p| SequencingFilePair::single(p.clone()))
            .collect();
        let report = analyze_shotgun(
            &pairs,
            &SequencingOptions::default(),
            reference,
            &AtomicBool::new(false),
            &mut |_| {},
        );
        for path in &paths {
            let _ = std::fs::remove_file(path);
        }
        report.unwrap()
    }

    #[test]
    fn each_file_is_filtered_with_its_own_rules() {
        let g = genome(31, 3000);
        // 90 good bases and a two-base Q2 tail that only the short-read trimming removes.
        let short = format!("@s\n{}\n+\n{}##\n", &g[..92], "I".repeat(90));
        let report = run_files("own_rules", &[short, long_fastq(&g)], None);
        let filter = report.shotgun.unwrap().filter;
        assert_eq!(filter.reads_kept, 2);
        assert_eq!(filter.bases_kept, 90 + 1500);
    }

    #[test]
    fn mixed_run_calls_variants_as_long() {
        let g = genome(33, 3000);
        // A minority (about 30 %) SNV at position 500.
        let alt = if &g[500..501] == "A" { "C" } else { "A" };
        let mutated = format!("{}{alt}{}", &g[..500], &g[501..1000]);
        let reads: Vec<String> = (0..30)
            .map(|i| {
                let source = if i % 3 == 0 { &mutated } else { &g[..1000] };
                source[450..550].to_string()
            })
            .collect();
        let short = fastq(&reads.iter().map(|r| (r.as_str(), 'I')).collect::<Vec<_>>());
        let reference = reference(&g, false);
        let variants = |report: SequencingReport| {
            let shotgun = report.shotgun.unwrap();
            (shotgun.tech, shotgun.mapping.unwrap().variants.len())
        };

        let alone = run_files("short_only", std::slice::from_ref(&short), Some(&reference));
        assert_eq!(variants(alone), (ReadTech::Short, 1));
        let mixed = run_files("mixed", &[short, long_fastq(&g)], Some(&reference));
        assert_eq!(variants(mixed), (ReadTech::Long, 0));
    }

    #[test]
    fn unrelated_reference_warns() {
        let reads = tiled_fastq(&genome(22, 1500));
        let report = run_with(
            "other.fastq",
            &reads,
            &reference(&genome(23, 3000), false),
            &AtomicBool::new(false),
            &mut |_| {},
        )
        .unwrap();
        let m = report.shotgun.unwrap().mapping.unwrap();
        assert!(m.mapped * 2 < 290, "{}", m.mapped);
        assert!(m.breadth < 0.05);
        assert!(
            report
                .warnings
                .iter()
                .any(|w| matches!(w, SequencingWarning::Shotgun { .. }))
        );
    }

    #[test]
    fn cancelled_mapping_returns_an_error() {
        let g = genome(24, 1500);
        let cancel = AtomicBool::new(false);
        // Cancels once the QC pass is over, so the mapping pass is the one that stops.
        let result = run_with(
            "cancel.fastq",
            &tiled_fastq(&g),
            &reference(&g, false),
            &cancel,
            &mut |p| {
                if p >= QC_SHARE {
                    cancel.store(true, std::sync::atomic::Ordering::Relaxed);
                }
            },
        );
        assert!(result.is_err());
    }

    fn assembling(
        name: &str,
        reads: &str,
        reference: Option<&ShotgunReference>,
    ) -> Result<SequencingReport, String> {
        let path = temp(name);
        std::fs::write(&path, reads).unwrap();
        let report = analyze_shotgun(
            &[SequencingFilePair::single(path.clone())],
            &SequencingOptions {
                assemble: true,
                ..SequencingOptions::default()
            },
            reference,
            &AtomicBool::new(false),
            &mut |_| {},
        );
        let _ = std::fs::remove_file(&path);
        report
    }

    #[test]
    fn noisy_reads_skip_the_assembly_with_a_warning() {
        // Q5 everywhere: mean error ~ 32 %.
        let reads = fastq(&[(SEQ, '&'), (SEQ, '&')]);
        let report = assembling("noisy.fastq", &reads, None).unwrap();
        assert!(report.shotgun.unwrap().assembly.is_none());
        assert!(report.warnings.iter().any(|w| matches!(
            w,
            SequencingWarning::Shotgun { message } if message.contains("Flye")
        )));
    }

    #[test]
    fn assembly_and_mapping_run_together() {
        let g = genome(31, 1500);
        let report =
            assembling("both.fastq", &tiled_fastq(&g), Some(&reference(&g, false))).unwrap();
        let shotgun = report.shotgun.unwrap();
        assert!(shotgun.mapping.is_some());
        let a = shotgun.assembly.expect("assembly");
        assert_eq!(a.contig_count, 1, "{:?}", report.warnings);
        let seq = &a.contigs[0].sequence;
        // The ends, covered once, may lose a few bases to the k-mer threshold.
        let rc = crate::analysis::iupac::revcomp(&g);
        assert!(
            seq.len() > 1400 && (g.contains(seq.as_str()) || rc.contains(seq.as_str())),
            "len {}",
            seq.len()
        );
        // Without a reference the single pass gives the same contig.
        let alone = assembling("alone.fastq", &tiled_fastq(&g), None).unwrap();
        let b = alone.shotgun.unwrap();
        assert!(b.mapping.is_none());
        assert_eq!(b.assembly.unwrap().contigs[0].sequence, *seq);
    }

    // Phase 15 task 8: measurements on the real samples (`cargo test --release -- --ignored`).
    // `muestras/` is git-ignored, so a missing file prints a notice and the test ends.

    fn sample(path: &str) -> Option<PathBuf> {
        let p = Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../muestras")
            .join(path);
        if p.exists() {
            Some(p)
        } else {
            eprintln!("SKIP: missing {}", p.display());
            None
        }
    }

    fn fasta_residues(path: &Path) -> String {
        std::fs::read_to_string(path)
            .unwrap()
            .lines()
            .filter(|l| !l.starts_with('>'))
            .collect::<String>()
            .to_ascii_uppercase()
    }

    fn timed<T>(label: &str, f: impl FnOnce() -> T) -> T {
        let t = std::time::Instant::now();
        let out = f();
        eprintln!("[time] {label}: {:.2?}", t.elapsed());
        out
    }

    fn shotgun(
        pairs: &[SequencingFilePair],
        assemble: bool,
        reference: Option<&ShotgunReference>,
    ) -> SequencingReport {
        let options = SequencingOptions {
            assemble,
            ..SequencingOptions::default()
        };
        analyze_shotgun(
            pairs,
            &options,
            reference,
            &AtomicBool::new(false),
            &mut |_| {},
        )
        .unwrap()
    }

    #[test]
    #[ignore = "needs muestras/"]
    fn shotgun_sample_ebola() {
        let (Some(r1), Some(r2)) = (
            sample("fastq/illumina_ebola_R1.fastq"),
            sample("fastq/illumina_ebola_R2.fastq"),
        ) else {
            return;
        };
        let pairs = [SequencingFilePair::paired(r1, r2)];
        let report = timed("ebola assembly", || shotgun(&pairs, true, None));
        let a = report.shotgun.unwrap().assembly.expect("assembly");
        let sizes: Vec<usize> = a.contigs.iter().map(|c| c.sequence.len()).collect();
        eprintln!("contigs {} n50 {} sizes {:?}", a.contig_count, a.n50, sizes);
        let contig = &a.contigs[0];
        assert!(contig.sequence.len() > 18_000, "{}", contig.sequence.len());

        let reference = ShotgunReference {
            name: "ebola contig".into(),
            residues: contig.sequence.clone(),
            circular: false,
        };
        let report = timed("ebola mapping", || shotgun(&pairs, false, Some(&reference)));
        let s = report.shotgun.unwrap();
        let m = s.mapping.unwrap();
        let share = m.mapped as f64 / s.filter.reads_kept as f64;
        let over = m.variants.iter().filter(|v| v.frequency > 0.5).count();
        eprintln!(
            "mapped {}/{} ({:.1}%) depth {:.1} breadth {:.3} variants {} (>50%: {over})",
            m.mapped,
            s.filter.reads_kept,
            share * 100.0,
            m.mean_depth,
            m.breadth,
            m.variants.len()
        );
        assert!(share > 0.97, "{share}");
        assert_eq!(over, 0);
    }

    #[test]
    #[ignore = "needs muestras/"]
    fn shotgun_sample_wrong_reference() {
        let (Some(reads), Some(fa)) = (
            sample("fastq/nanopore_amplicon_DRR270762.fastq"),
            sample("fasta/pBR322.fasta"),
        ) else {
            return;
        };
        let reference = ShotgunReference {
            name: "pBR322".into(),
            residues: fasta_residues(&fa),
            circular: true,
        };
        let pairs = [SequencingFilePair::single(reads)];
        let report = timed("wrong reference", || {
            shotgun(&pairs, false, Some(&reference))
        });
        let s = report.shotgun.unwrap();
        let m = s.mapping.unwrap();
        eprintln!(
            "mapped {}/{} breadth {:.4} variants {} warnings {:?}",
            m.mapped,
            s.filter.reads_kept,
            m.breadth,
            m.variants.len(),
            report.warnings
        );
        assert!(report.warnings.iter().any(|w| matches!(
            w,
            SequencingWarning::Shotgun { message } if message.contains("reference")
                || message.contains("referencia")
        )));
        assert!(m.breadth < 0.05, "{}", m.breadth);
    }

    #[test]
    #[ignore = "needs muestras/"]
    fn shotgun_sample_nanopore() {
        let Some(reads) = sample("fastq/nanopore_amplicon_DRR155250.fastq") else {
            return;
        };
        let pairs = [SequencingFilePair::single(reads)];
        // Reference: the amplicon consensus of the very same reads.
        // No sample FASTA/GenBank matches these reads (0-7 of 2330 map) and the amplicon
        // consensus is skipped (only 40 % of the reads share a locus), so the reference is
        // built from the reads: the best of 12 mid-length reads, polished twice with the
        // >50 % variants of its own mapping.
        let text = std::fs::read_to_string(&pairs[0].forward).unwrap();
        let seeds: Vec<String> = text
            .lines()
            .skip(1)
            .step_by(4)
            .filter(|l| (600..900).contains(&l.len()))
            .take(12)
            .map(|l| l.to_ascii_uppercase())
            .collect();
        let as_reference = |residues: &str| ShotgunReference {
            name: "read-derived".into(),
            residues: residues.to_string(),
            circular: false,
        };
        let map_to = |residues: &str| {
            shotgun(&pairs, false, Some(&as_reference(residues)))
                .shotgun
                .unwrap()
                .mapping
                .unwrap()
        };
        let mut residues = timed("seed search", || {
            seeds
                .iter()
                .max_by_key(|s| map_to(s).mapped)
                .cloned()
                .expect("seed reads")
        });
        for round in 1..=2 {
            let m = timed("polish round", || map_to(&residues));
            eprintln!(
                "polish {round}: mapped {} variants {}",
                m.mapped,
                m.variants.len()
            );
            let mut seq = Sequence::new_empty(SeqKind::Dna);
            seq.residues = residues.clone();
            residues = consensus_sequence(&seq, &m)
                .residues
                .trim_matches('N')
                .to_string();
        }
        let reference = as_reference(&residues);
        let report = timed("nanopore mapping", || {
            shotgun(&pairs, false, Some(&reference))
        });
        let s = report.shotgun.unwrap();
        let m = s.mapping.unwrap();
        eprintln!(
            "ref {} bp, mapped {}/{} depth {:.1} breadth {:.3} callable {:.3}, variants {}, warnings {:?}",
            m.reference_len,
            m.mapped,
            s.filter.reads_kept,
            m.mean_depth,
            m.breadth,
            m.callable,
            m.variants.len(),
            report.warnings
        );
        eprintln!("mean fidelity {:.3}", report.totals.mean_fidelity);
        for v in m.variants.iter().filter(|v| v.frequency >= 0.30) {
            let kind = match (v.reference.len(), v.alt.len()) {
                (_, 0) => "del",
                (0, _) => "ins",
                (1, 1) => "snv",
                _ => "mnv",
            };
            eprintln!(
                "  {kind} pos {} {}>{} freq {:.2} depth {} hp {} bias {}",
                v.pos, v.reference, v.alt, v.frequency, v.depth, v.homopolymer, v.strand_bias
            );
        }
        // With the long-read threshold (50 %) the self-reference has no false calls.
        assert!(m.variants.is_empty(), "{}", m.variants.len());
    }

    #[test]
    #[ignore = "needs muestras/"]
    fn shotgun_sample_ecoli() {
        let Some(fa) = sample("fasta/ecoli_MG1655.fasta") else {
            return;
        };
        let genome = fasta_residues(&fa).into_bytes();
        // Fixed-seed xorshift64: same reads on every run.
        let mut state = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = move || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            state
        };
        let (read_len, reads) = (150usize, genome.len() * 5 / 150);
        let mut out = String::new();
        for i in 0..reads {
            let start = (next() % (genome.len() - read_len) as u64) as usize;
            let mut seq = genome[start..start + read_len].to_vec();
            for b in seq.iter_mut() {
                if next() % 1000 < 5 {
                    *b = b"ACGT"[(next() % 4) as usize];
                }
            }
            if next() % 2 == 0 {
                seq = crate::analysis::iupac::revcomp(std::str::from_utf8(&seq).unwrap())
                    .into_bytes();
            }
            let seq = String::from_utf8(seq).unwrap();
            out.push_str(&format!("@s{i}\n{seq}\n+\n{}\n", "5".repeat(read_len)));
        }
        let path = temp("ecoli-sim.fastq");
        std::fs::write(&path, out).unwrap();
        let reference = ShotgunReference {
            name: "MG1655".into(),
            residues: String::from_utf8(genome).unwrap(),
            circular: true,
        };
        let pairs = [SequencingFilePair::single(path.clone())];
        let report = timed("ecoli 5x mapping", || {
            shotgun(&pairs, false, Some(&reference))
        });
        let _ = std::fs::remove_file(&path);
        let s = report.shotgun.unwrap();
        let m = s.mapping.unwrap();
        let share = m.mapped as f64 / s.filter.reads_kept as f64;
        eprintln!(
            "reads {reads}, kept {}, mapped {} ({:.1}%) depth {:.2} breadth {:.3} variants {}",
            s.filter.reads_kept,
            m.mapped,
            share * 100.0,
            m.mean_depth,
            m.breadth,
            m.variants.len()
        );
        assert!(share >= 0.95, "{share}");
    }
}
