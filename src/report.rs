//! `PREFIX.report.json`: the report part of a run (schema `genome.report.v1`). It holds the
//! presentation of the results, derived only from `PREFIX.mt.json`, `.y.json`, `.repeats.json`,
//! `.pgx.json`, the summary `PREFIX.json` of `loci-wgs all` and the run logs, whichever exist.
//! Texts are message keys with arguments; the messages in German and English (Fluent syntax) travel
//! in the part. The overall report of Genome assembles such parts and computes nothing itself.
//! Every finding carries how certain it is; what loci-wgs cannot tell is said, not left out.
use crate::repeats::ranges::{ranges, Class, Range};
use serde_json::{json, Map, Value};

pub const SCHEMA: &str = "genome.report.v1";

/// the measured numbers of this version, the files loci-wgs-validate writes
const VAL_MT: &str = include_str!("../validation/results/2026-12/mt.tsv");
const VAL_Y: &str = include_str!("../validation/results/2026-12/y.tsv");
const VAL_REPEATS: &str = include_str!("../validation/results/2026-12/repeats.tsv");
const VAL_LOCI: &str = include_str!("../validation/results/2026-12/repeats_loci.tsv");
const VAL_PGX: &str = include_str!("../validation/results/2026-12/pgx.tsv");
const VAL_GENES: &str = include_str!("../validation/results/2026-12/pgx_genes.tsv");
const VAL_D6: &str = include_str!("../validation/results/2026-12/pgx_cyp2d6.tsv");

/// mean depth of the mtDNA below which the haplogroup counts as uncertain
const MT_DEPTH: f64 = 20.0;
/// agreement below which an mtDNA or Y haplogroup counts as uncertain (as on the result page)
const MT_SCORE: f64 = 0.8;
const Y_SCORE: f64 = 0.9;
/// share of the Y markers with reads below which a haplogroup may be too shallow
const Y_COVERED: f64 = 0.5;
/// reads that show their unit below which RFC1 stays undetermined
const RFC1_READS: u64 = 5;
/// log10 lead of a diplotype below which it counts as uncertain
const PGX_LOD: f64 = 2.0;
/// a repeat whose exact length fits the parents in fewer trios than this share is marked
const REPEAT_RELIABLE: f64 = 0.95;

/// mtDNA variants that raise the risk of hearing loss under aminoglycosides (CPIC, MT-RNR1)
const RNR1: [(usize, &str, &str); 3] = [(1095, "1095C", "m.1095T>C"), (1494, "1494T", "m.1494C>T"), (1555, "1555G", "m.1555A>G")];

/// (gene, German, English): drugs with a CPIC or DPWG guideline, a drug label that names the gene, or
/// level A/B evidence
const DRUGS: &[(&str, &str, &str)] = &[
    ("ABCG2", "Rosuvastatin", "rosuvastatin"),
    ("CACNA1S", "Inhalationsnarkotika, Succinylcholin", "volatile anaesthetics, succinylcholine"),
    ("CFTR", "Ivacaftor", "ivacaftor"),
    ("CYP2B6", "Efavirenz, Sertralin", "efavirenz, sertraline"),
    ("CYP2C19", "Clopidogrel, Protonenpumpenhemmer, Citalopram, Voriconazol", "clopidogrel, proton pump inhibitors, citalopram, voriconazole"),
    ("CYP2C9", "Warfarin, Phenytoin, nichtsteroidale Antirheumatika", "warfarin, phenytoin, non-steroidal anti-inflammatory drugs"),
    ("CYP2D6", "Codein, Tramadol, Tamoxifen, trizyklische Antidepressiva", "codeine, tramadol, tamoxifen, tricyclic antidepressants"),
    ("CYP3A4", "Quetiapin", "quetiapine"),
    ("CYP3A5", "Tacrolimus", "tacrolimus"),
    ("CYP4F2", "Warfarin", "warfarin"),
    ("DPYD", "Fluorouracil, Capecitabin", "fluorouracil, capecitabine"),
    ("F2", "Östrogenhaltige Verhütungsmittel, Tamoxifen", "oestrogen-containing contraceptives, tamoxifen"),
    ("F5", "Östrogenhaltige Verhütungsmittel, Tamoxifen", "oestrogen-containing contraceptives, tamoxifen"),
    ("G6PD", "Rasburicase, Primaquin", "rasburicase, primaquine"),
    ("IFNL3", "Peginterferon alfa", "peginterferon alfa"),
    ("NAT2", "Isoniazid, Hydralazin", "isoniazid, hydralazine"),
    ("NUDT15", "Thiopurine (Azathioprin, Mercaptopurin)", "thiopurines (azathioprine, mercaptopurine)"),
    ("RYR1", "Inhalationsnarkotika, Succinylcholin", "volatile anaesthetics, succinylcholine"),
    ("SLCO1B1", "Statine (Simvastatin)", "statins (simvastatin)"),
    ("TPMT", "Thiopurine (Azathioprin, Mercaptopurin)", "thiopurines (azathioprine, mercaptopurine)"),
    ("UGT1A1", "Atazanavir, Irinotecan", "atazanavir, irinotecan"),
    ("VKORC1", "Warfarin", "warfarin"),
];

/// genes with one variant that raises the risk of thrombosis: its name
const CLOT: [(&str, &str); 2] = [("F2", "20210G>A (rs1799963, prothrombin)"), ("F5", "Leiden (rs6025)")];

/// phenotypes of the PharmCAT tables: English as in the table, German
const PHENOTYPES: &[(&str, &str)] = &[
    ("Normal Metabolizer", "normaler Metabolisierer"),
    ("Intermediate Metabolizer", "intermediärer Metabolisierer"),
    ("Likely Intermediate Metabolizer", "wahrscheinlich intermediärer Metabolisierer"),
    ("Possible Intermediate Metabolizer", "möglicherweise intermediärer Metabolisierer"),
    ("Poor Metabolizer", "langsamer Metabolisierer"),
    ("Likely Poor Metabolizer", "wahrscheinlich langsamer Metabolisierer"),
    ("Rapid Metabolizer", "schneller Metabolisierer"),
    ("Ultrarapid Metabolizer", "ultraschneller Metabolisierer"),
    ("Normal Function", "normale Funktion"),
    ("Increased Function", "erhöhte Funktion"),
    ("Decreased Function", "verminderte Funktion"),
    ("Possible Decreased Function", "möglicherweise verminderte Funktion"),
    ("Poor Function", "schlechte Funktion"),
    ("Normal", "normal"),
    ("Variable", "variabel"),
    ("Deficient", "Mangel"),
    ("Deficient with CNSHA", "Mangel mit chronischer hämolytischer Anämie (CNSHA)"),
    ("Malignant Hyperthermia Susceptibility", "Anlage für maligne Hyperthermie"),
    ("Uncertain Susceptibility", "keine bekannte Anlage für maligne Hyperthermie, Restrisiko offen"),
    ("ivacaftor responsive in CF patients", "bei Mukoviszidose: spricht auf Ivacaftor an"),
    ("ivacaftor non-responsive in CF patients", "bei Mukoviszidose: spricht nicht auf Ivacaftor an"),
    ("Indeterminate", "nicht einzuordnen"),
];

/// (key, German, English); `{ $name }` is an argument
const MSG: &[(&str, &str, &str)] = &[
    ("title", "Besondere Genorte: Haplogruppen, Repeats, Pharmakogene", "Special loci: haplogroups, repeats, pharmacogenes"),
    ("ruo", "Nur für Forschung (RUO). Kein Medizinprodukt, keine Diagnose. Vor jeder medizinischen Entscheidung ist eine Bestätigung durch ein akkreditiertes Labor nötig.", "Research use only (RUO). Not a medical device, not a diagnosis. Any medical decision needs confirmation by an accredited laboratory."),
    ("sec-findings", "Kernaussagen", "Key findings"),
    ("sec-results", "Ergebnisse", "Results"),
    ("sec-quality", "Qualität des Laufs", "Run quality"),
    ("sec-method", "Methode", "Method"),
    ("sec-validation", "Validierungsstand", "Validation"),
    ("sec-limits", "Grenzen", "Limits"),
    ("sec-references", "Literatur", "References"),
    ("part-mt", "mtDNA", "mtDNA"),
    ("part-y", "Y-Haplogruppe", "Y haplogroup"),
    ("part-repeats", "Repeats", "repeats"),
    ("part-pgx", "Pharmakogene", "pharmacogenes"),
    ("part-failed", "{ $part }: nicht bestimmt, dieser Teil ist fehlgeschlagen ({ $code }: { $message })", "{ $part }: not determined, this part failed ({ $code }: { $message })"),
    ("mt-haplogroup", "mtDNA-Haplogruppe { $group } (mütterliche Linie)", "mtDNA haplogroup { $group } (maternal line)"),
    ("score", "Übereinstimmung { $score } von 1", "agreement { $score } of 1"),
    ("mt-low", "Übereinstimmung { $score } von 1, Tiefe { $depth }x: nur ungefähr zugeordnet", "agreement { $score } of 1, depth { $depth }x: assigned only roughly"),
    ("mt-het", "Heteroplasmien (3 bis 97 % der Reads): { $n }", "Heteroplasmies (3 to 97 % of the reads): { $n }"),
    ("rnr1-carrier", "MT-RNR1 { $variant } gefunden ({ $level } % der Reads): erhöhtes Risiko für Hörverlust durch Aminoglykoside", "MT-RNR1 { $variant } found ({ $level } % of the reads): raised risk of hearing loss from aminoglycosides"),
    ("rnr1-none", "MT-RNR1: keine der drei Varianten mit Risiko für Hörverlust durch Aminoglykoside (m.1095T>C, m.1494C>T, m.1555A>G)", "MT-RNR1: none of the three variants with a risk of hearing loss from aminoglycosides (m.1095T>C, m.1494C>T, m.1555A>G)"),
    ("rnr1-meaning", "Aminoglykoside nur, wenn es keine Alternative gibt und die Infektion schwer ist.", "Aminoglycosides only when there is no alternative and the infection is severe."),
    ("rnr1-open", "MT-RNR1: nicht bestimmt, zu wenige Reads", "MT-RNR1: not determined, too few reads"),
    ("y-haplogroup", "Y-Haplogruppe { $group } (väterliche Linie)", "Y haplogroup { $group } (paternal line)"),
    ("y-low", "Übereinstimmung { $score } von 1, { $covered } % der Marker gelesen: womöglich zu grob oder falsch", "agreement { $score } of 1, { $covered } % of the markers read: may be too coarse or wrong"),
    ("y-none", "Keine Y-Haplogruppe: kein Y-Chromosom gefunden", "No Y haplogroup: no Y chromosome found"),
    ("y-few", "Y-Haplogruppe nicht bestimmt: zu wenige Marker gelesen", "Y haplogroup not determined: too few markers read"),
    ("rep-normal", "{ $n } Repeats im Normalbereich: { $genes }", "{ $n } repeats in the normal range: { $genes }"),
    ("rep-expanded", "{ $gene }: { $copies } Kopien, im Bereich der Krankheit ab { $limit } ({ $disease })", "{ $gene }: { $copies } copies, in the disease range from { $limit } ({ $disease })"),
    ("rep-between", "{ $gene }: { $copies } Kopien, über dem Normalbereich (bis { $normal }), unter dem Bereich der Krankheit (ab { $limit }, { $disease })", "{ $gene }: { $copies } copies, above the normal range (up to { $normal }), below the disease range (from { $limit }, { $disease })"),
    ("rep-open", "{ $gene }: { $copies } Kopien, Länge nicht sicher genug: der Bereich der Krankheit (ab { $limit }, { $disease }) ist nicht ausgeschlossen", "{ $gene }: { $copies } copies, length not certain enough: the disease range (from { $limit }, { $disease }) is not excluded"),
    ("rep-none", "{ $gene }: nicht bestimmt, zu wenige Reads", "{ $gene }: not determined, too few reads"),
    ("rep-interval", "95-%-Intervall { $interval }", "95 % interval { $interval }"),
    ("rep-confirm", "Mit einer eigenen Methode bestätigen (Repeat-PCR oder lange Reads). Allele über der Readlänge sind geschätzt.", "Confirm with a separate method (repeat-primed PCR or long reads). Alleles longer than the reads are estimates."),
    ("rfc1-none", "RFC1: keine der mit CANVAS verbundenen Basenfolgen (AAGGG, ACAGG u. a.) gefunden, gelesen { $other }", "RFC1: none of the units linked to CANVAS (AAGGG, ACAGG and others) found, read { $other }"),
    ("rfc1-one", "RFC1: Basenfolge { $units } gefunden, daneben { $other }", "RFC1: unit { $units } found, beside { $other }"),
    ("rfc1-only", "RFC1: nur die Basenfolge { $units } gefunden, die mit CANVAS verbunden ist", "RFC1: only the unit { $units } found, which is linked to CANVAS"),
    ("rfc1-few", "RFC1: Basenfolge nicht bestimmt, zu wenige Reads", "RFC1: unit not determined, too few reads"),
    ("rfc1-reads", "Reads je Basenfolge: { $reads }; einem Allel sind sie nicht sicher zugeordnet", "reads per unit: { $reads }; they are not assigned to an allele with certainty"),
    ("rfc1-carrier", "CANVAS ist rezessiv: Neben einem unauffälligen Allel bedeutet der Fund Anlageträger (etwa 4 bis 9 von 100 Menschen).", "CANVAS is recessive: beside an inconspicuous allele the finding means carrier (about 4 to 9 of 100 people)."),
    ("rfc1-aaagg", "CANVAS ist rezessiv. AAAGG daneben gilt als harmlos, außer ab etwa 500 Kopien; diese Länge zeigen kurze Reads nicht.", "CANVAS is recessive. AAAGG beside it counts as harmless unless it has about 500 copies or more, a length short reads do not show."),
    ("rfc1-both", "Tragen beide Allele die Folge und sind sie lang (ab etwa 250 Kopien), passt das zu CANVAS (rezessive Ataxie). Die Länge zeigen kurze Reads nicht.", "If both alleles carry the unit and are long (from about 250 copies), this fits CANVAS (recessive ataxia). Short reads do not show the length."),
    ("rep-reduced", "Unter { $full } Kopien erkranken nicht alle Träger", "below { $full } copies not every carrier falls ill"),
    ("rep-atxn1", "Mit CAT-Unterbrechung im Repeat sind 36 bis 44 Kopien normal, ohne sie ab 39 krankhaft; loci-wgs meldet die Unterbrechung nicht.", "With a CAT interruption in the repeat 36 to 44 copies are normal, without it 39 and more are pathogenic; loci-wgs does not report the interruption."),
    ("rep-recessive", "Rezessiv: ein einzelnes verlängertes Allel bedeutet Anlageträger.", "Recessive: a single expanded allele means carrier."),
    ("pgx-diplotype", "{ $gene } { $diplotype }: { $phenotype }", "{ $gene } { $diplotype }: { $phenotype }"),
    ("pgx-diplotype-only", "{ $gene } { $diplotype }", "{ $gene } { $diplotype }"),
    ("clot-none", "{ $gene } { $variant }: nicht gefunden", "{ $gene } { $variant }: not found"),
    ("clot-one", "{ $gene } { $variant }: auf einer Kopie gefunden, erhöhtes Risiko für Thrombosen", "{ $gene } { $variant }: found on one copy, raised risk of thrombosis"),
    ("clot-two", "{ $gene } { $variant }: auf beiden Kopien gefunden, deutlich erhöhtes Risiko für Thrombosen", "{ $gene } { $variant }: found on both copies, strongly raised risk of thrombosis"),
    ("pgx-cn", "CYP2D6: { $copies } Kopien des Gens, Diplotyp nicht sicher benannt (gelesen { $diplotype })", "CYP2D6: { $copies } copies of the gene, diplotype not named with certainty (read as { $diplotype })"),
    ("pgx-open", "{ $gene }: nicht bestimmt, zu wenige Reads", "{ $gene }: not determined, too few reads"),
    ("pgx-empty", "keine der { $all } Stellen hat { $min } oder mehr Reads", "none of the { $all } positions has { $min } or more reads"),
    ("pgx-untested", "{ $n } von { $all } Stellen haben unter { $min } Reads; damit nicht auszuschließen: { $alleles }", "{ $n } of { $all } positions have fewer than { $min } reads; not ruled out for that reason: { $alleles }"),
    ("pgx-read-as", "die übrigen Stellen sehen aus wie { $diplotype }", "the other positions look like { $diplotype }"),
    ("pgx-certain", "eindeutig aus den Reads", "unambiguous from the reads"),
    ("pgx-equal-same", "passt ebenso zu den Reads: { $others }; gleicher Phänotyp", "fits the reads as well: { $others }; same phenotype"),
    ("pgx-equal", "passt ebenso zu den Reads: { $others }", "fits the reads as well: { $others }"),
    ("pgx-equal-pheno", "passt ebenso zu den Reads: { $others }; Phänotyp dann { $phenotypes }", "fits the reads as well: { $others }; phenotype then { $phenotypes }"),
    ("pgx-cis", "liegen beide Varianten auf demselben Chromosom, gilt { $phenotypes }", "if both variants lie on the same chromosome, the phenotype is { $phenotypes }"),
    ("pgx-unexplained", "Varianten, die kein bekanntes Allel erklärt: { $n }", "variants no known allele explains: { $n }"),
    ("pgx-low", "Stellen mit zu wenigen Reads: { $n }", "positions with too few reads: { $n }"),
    ("pgx-lod", "knapper Vorsprung vor dem nächsten Diplotyp", "narrow lead over the next diplotype"),
    ("pgx-d6", "CYP2D6 ist in { $pct } % der Familien stimmig; Kopienzahl und Hybridgene (*36, *68, *13) aus Tiefe und Basen", "CYP2D6 is consistent in { $pct } % of families; copies and hybrid genes (*36, *68, *13) from depth and bases"),
    ("pgx-d6-cn", "Hybridgen, das keinem Allel zugeordnet ist (*13, oder *36 ohne *10, *68 ohne *4)", "hybrid gene that is assigned to no allele (*13, or *36 without *10, *68 without *4)"),
    ("pgx-d6-three", "drei verschiedene Allele auf { $copies } Kopien ({ $alleles }); welche auf einem Chromosom liegen, zeigen kurze Reads nicht", "three different alleles on { $copies } copies ({ $alleles }); short reads do not show which share a chromosome"),
    ("pgx-d6-copies", "Kopienzahl nicht sicher: { $copies } oder { $other }", "number of copies not certain: { $copies } or { $other }"),
    ("pgx-drugs", "betrifft unter anderem { $drugs }", "concerns, among others, { $drugs }"),
    ("pheno-none", "Phänotyp nicht hinterlegt", "phenotype not listed"),
    ("two", "{ $a }; { $b }", "{ $a }; { $b }"),
    ("col-locus", "Repeat", "Repeat"),
    ("col-unit", "Einheit", "Unit"),
    ("col-copies", "Kopien", "Copies"),
    ("col-interval", "95-%-Intervall", "95 % interval"),
    ("col-normal", "Normal bis", "Normal up to"),
    ("col-disease-min", "Krankheit ab", "Disease from"),
    ("col-class", "Einordnung", "Assessment"),
    ("col-reads", "Reads (überspannend / Flanke / im Repeat)", "Reads (spanning / flanking / in repeat)"),
    ("col-check", "In Familien stimmig", "Consistent in families"),
    ("col-gene", "Gen", "Gene"),
    ("col-diplotype", "Diplotyp", "Diplotype"),
    ("col-phenotype", "Phänotyp (CPIC)", "Phenotype (CPIC)"),
    ("col-activity", "Aktivitätswert", "Activity score"),
    ("col-equal", "Ebenso möglich", "Equally possible"),
    ("col-drugs", "Wirkstoffe", "Drugs"),
    ("col-variant", "Variante", "Variant"),
    ("col-level", "Anteil %", "Level %"),
    ("col-depth", "Tiefe", "Depth"),
    ("class-normal", "normal", "normal"),
    ("class-between", "zwischen den Bereichen", "between the ranges"),
    ("class-open", "offen", "open"),
    ("class-expanded", "verlängert", "expanded"),
    ("class-unrated", "nur Länge, keine Einordnung", "length only, not assessed"),
    ("class-none", "nicht bestimmt", "not determined"),
    ("table-repeats", "Repeat-Längen", "Repeat lengths"),
    ("table-pgx", "Pharmakogene", "Pharmacogenes"),
    ("table-het", "Heteroplasmien der mtDNA", "Heteroplasmies of the mtDNA"),
    ("chart-depth", "Tiefe der mtDNA", "Depth of the mtDNA"),
    ("chart-pos", "Position (Basen)", "Position (bases)"),
    ("chart-reads", "Reads", "Reads"),
    ("qc-parts", "Teile fertig", "Parts finished"),
    ("qc-parts-req", "alle verlangten Teile", "every part asked for"),
    ("qc-mt-depth", "Mittlere Tiefe der mtDNA", "Mean depth of the mtDNA"),
    ("qc-min-x", "mindestens { $min }x", "at least { $min }x"),
    ("qc-mt-gap", "mtDNA-Positionen ohne genug Reads", "mtDNA positions without enough reads"),
    ("qc-mt-gap-req", "höchstens { $max } von 16.569", "at most { $max } of 16,569"),
    ("qc-y", "Y-Marker gelesen", "Y markers read"),
    ("qc-y-req", "mindestens { $min } % bei Männern", "at least { $min } % in men"),
    ("qc-rep-depth", "Reads an den Repeats (Median)", "Reads at the repeats (median)"),
    ("qc-rep-req", "mindestens { $min }", "at least { $min }"),
    ("qc-pgx-low", "Pharmakogen-Stellen mit weniger als 5 Reads", "Pharmacogene positions with fewer than 5 reads"),
    ("qc-pgx-req", "keine", "none"),
    ("method-text", "Reads aus der Gesamtgenom-Sequenzierung (GRCh38). mtDNA: Varianten und ihr Anteil, Haplogruppe nach PhyloTree 17 mit dem Maß von Haplogrep. Y: Zustand jedes bekannten Markers des YFull-Baums. Repeats: Länge je Allel aus überspannenden Reads, Reads mit einer Flanke und Reads im Repeat, mit 95-%-Intervall; eingeordnet wird nur, wenn das ganze Intervall auf einer Seite der Grenze liegt. Pharmakogene: das Paar benannter Allele (PharmCAT, PharmVar, CPIC), das die Reads am besten erklärt.", "Reads from whole-genome sequencing (GRCh38). mtDNA: variants with their level, haplogroup after PhyloTree 17 with the measure of Haplogrep. Y: state of every known marker of the YFull tree. Repeats: length per allele from spanning reads, reads with one flank and reads inside the repeat, with a 95 % interval; a repeat is assessed only when the whole interval lies on one side of the limit. Pharmacogenes: the pair of named alleles (PharmCAT, PharmVar, CPIC) that explains the reads best."),
    ("method-code", "Quelltext und Handbuch: { $url }", "Source code and manual: { $url }"),
    ("val-mt", "mtDNA: { $same } von { $pairs } Mutter-Kind-Paaren gleiche Haplogruppe (1000 Genomes)", "mtDNA: same haplogroup in { $same } of { $pairs } mother-child pairs (1000 Genomes)"),
    ("val-y", "Y: { $good } von { $men } Männern passend zu einer unabhängigen Studie (Poznik 2016), { $same } von { $pairs } Vater-Sohn-Paaren gleich", "Y: { $good } of { $men } men agree with an independent study (Poznik 2016), { $same } of { $pairs } father-son pairs the same"),
    ("val-repeats", "Repeats: { $exact } % der Genotypen passen exakt zu den Eltern, { $ci } % innerhalb des 95-%-Intervalls (200 Familien)", "Repeats: { $exact } % of the genotypes fit the parents exactly, { $ci } % within the 95 % interval (200 families)"),
    ("val-pgx", "Pharmakogene ohne CYP2D6: { $good } von { $n } Diplotypen passen mit Kopienzahl zu den Eltern (200 Familien)", "Pharmacogenes without CYP2D6: { $good } of { $n } diplotypes fit the parents, copy number included (200 families)"),
    ("val-d6", "CYP2D6: { $good } von { $n } Diplotypen passen mit Kopienzahl zu den Eltern", "CYP2D6: { $good } of { $n } diplotypes fit the parents, copy number included"),
    ("limit-build", "Nur GRCh38. Gemessen mit Illumina-Reads von 150 Basen bei etwa 30facher Tiefe.", "GRCh38 only. Measured with Illumina reads of 150 bases at a depth of about 30x."),
    ("limit-long", "Repeats, die länger als ein Read sind, haben nur eine geschätzte Länge. Weniger zuverlässig ist die exakte Länge bei { $loci }.", "Repeats longer than a read have only an estimated length. The exact length is less reliable at { $loci }."),
    ("limit-motif", "RFC1 wird nach der Basenfolge eingeordnet, nicht nach der Länge langer Allele; NIPA1 und NOTCH2NL werden nur gemessen, nicht eingeordnet.", "RFC1 is assessed by its unit, not by the length of long alleles; NIPA1 and NOTCH2NL are measured but not assessed."),
    ("limit-d6", "CYP2D6: Kopienzahl und Hybridgene kommen aus Tiefe und Basenanteilen; die Hybriden *36 und *68 werden nur mit *10 und *4 benannt; *13 wird erkannt, aber keinem Allel zugeordnet, andere nicht.", "CYP2D6: copies and hybrid genes come from depth and base shares; the hybrids *36 and *68 are named only with *10 and *4; *13 is noticed but assigned to no allele, others are not seen."),
    ("limit-phase", "Ob zwei entfernte Varianten auf demselben Chromosom liegen, ist mit kurzen Reads oft offen; gleich gute Diplotypen sind genannt (häufig bei CYP2B6).", "Whether two distant variants lie on the same chromosome often stays open with short reads; equally good diplotypes are listed (common at CYP2B6)."),
    ("limit-known", "Nur bekannte Allele werden benannt. Seltene oder neue Varianten außerhalb der untersuchten Stellen bleiben unerkannt.", "Only known alleles are named. Rare or new variants outside the positions looked at go unseen."),
    ("limit-hap", "Eine Haplogruppe beschreibt nur die mütterliche oder väterliche Linie, nicht die Herkunft als Ganzes.", "A haplogroup describes only the maternal or paternal line, not the ancestry as a whole."),
];

fn tx(key: &str, args: Value) -> Value {
    if args.as_object().is_none_or(|m| m.is_empty()) { json!({"key": key}) } else { json!({"key": key, "args": args}) }
}

fn k(key: &str) -> Value {
    tx(key, json!({}))
}

fn pheno_key(p: &str) -> Value {
    if PHENOTYPES.iter().any(|(e, _)| *e == p) { k(&format!("pheno-{}", p.to_ascii_lowercase().replace(' ', "-"))) } else { json!(p) }
}

/// all messages of one language in Fluent syntax
pub fn ftl(de: bool) -> String {
    let mut o = String::new();
    let mut put = |key: &str, d: &str, e: &str| o.push_str(&format!("{key} = {}\n", if de { d } else { e }));
    for (key, d, e) in MSG {
        put(key, d, e);
    }
    for (g, d, e) in DRUGS {
        put(&format!("drugs-{g}"), d, e);
    }
    for (e, d) in PHENOTYPES {
        put(&format!("pheno-{}", e.to_ascii_lowercase().replace(' ', "-")), d, e);
    }
    for r in ranges() {
        put(&format!("disease-{}", r.id), r.disease_de, r.disease_en);
    }
    o
}

/// a message with its arguments, from the Fluent text of the part (one line per message)
pub fn resolve(ftl: &str, t: &Value) -> String {
    let Some(key) = t["key"].as_str() else { return t.as_str().map(String::from).unwrap_or_else(|| if t.is_null() { "-".into() } else { t.to_string() }) };
    let Some(mut s) = ftl.lines().find_map(|l| l.strip_prefix(key).and_then(|r| r.strip_prefix(" = "))).map(String::from) else {
        return format!("[{key}]");
    };
    for (a, v) in t["args"].as_object().into_iter().flatten() {
        let v = match v {
            Value::Array(x) => x.iter().map(|y| resolve(ftl, y)).collect::<Vec<_>>().join(", "),
            v => resolve(ftl, v),
        };
        s = s.replace(&format!("{{ ${a} }}"), &v);
    }
    s
}

fn s(v: &Value) -> String {
    v.as_str().unwrap_or("").to_string()
}

fn list(v: &Value) -> &[Value] {
    v.as_array().map(|a| a.as_slice()).unwrap_or(&[])
}

fn crc(bytes: &[u8]) -> String {
    let mut c = flate2::Crc::new();
    c.update(bytes);
    format!("{:08x}", c.sum())
}

/// one cell of a validation table: the row whose first columns are `key`
fn cell(tsv: &str, key: &[&str], col: &str) -> f64 {
    let mut l = tsv.lines();
    let Some(i) = l.next().and_then(|h| h.split('\t').position(|x| x == col)) else { return 0.0 };
    l.map(|r| r.split('\t').collect::<Vec<_>>()).find(|r| r.starts_with(key)).and_then(|r| r.get(i).and_then(|x| x.split(' ').next()).and_then(|x| x.parse().ok())).unwrap_or(0.0)
}

/// share of the trios in which the exact length of a repeat fits the parents
fn repeat_check(id: &str) -> Option<f64> {
    let n = cell(VAL_LOCI, &[id, "loci-wgs"], "genotypes");
    (n > 0.0).then(|| cell(VAL_LOCI, &[id, "loci-wgs"], "consistent") / n)
}

fn pct(x: f64) -> Value {
    json!((x * 1000.0).round() / 10.0)
}

fn read(p: &str) -> Option<Value> {
    std::fs::read_to_string(p).ok().and_then(|t| serde_json::from_str(&t).ok())
}

fn log(prefix: &str, part: &str) -> Vec<Value> {
    std::fs::read_to_string(format!("{prefix}{part}.log.jsonl")).map(|t| t.lines().filter_map(|l| serde_json::from_str(l).ok()).collect()).unwrap_or_default()
}

fn copies(g: &Value) -> String {
    list(g).iter().map(|x| x.to_string()).collect::<Vec<_>>().join(" / ")
}

fn interval(v: &Value) -> String {
    list(&v["ci"]).iter().enumerate().map(|(i, c)| if v["open_end"][i] == true { format!("≥{}", c[0]) } else if c[0] == c[1] { c[0].to_string() } else { format!("{}–{}", c[0], c[1]) }).collect::<Vec<_>>().join(" / ") + &more(v)
}

/// lengths beside the genotype: " + 19 (4 Reads)", the same in both languages
fn more(v: &Value) -> String {
    v["more"].as_object().map(|m| m.iter().map(|(c, n)| format!(" + {c} ({n} Reads)")).collect()).unwrap_or_default()
}

/// the class of a repeat: that of its allele furthest up; None without a complete interval
fn class_of(r: &Range, v: &Value) -> Option<(Class, usize)> {
    let g = list(&v["genotype"]);
    let ci: Vec<[u32; 2]> = list(&v["ci"]).iter().enumerate().filter_map(|(i, c)| Some([c[0].as_u64()? as u32, if v["open_end"][i] == true { u32::MAX } else { c[1].as_u64()? as u32 }])).collect();
    if g.is_empty() || ci.len() != g.len() {
        return None;
    }
    let c: Vec<Class> = ci.iter().map(|c| r.class(*c)).collect();
    let mut top = c.iter().copied().fold(Class::Normal, |a, b| if b > a { b } else { a });
    // a further length of several reads in the disease range leaves it open
    if top < Class::Open && v["more"].as_object().is_some_and(|m| m.keys().filter_map(|k| k.parse::<u32>().ok()).any(|k| k >= r.disease_min)) {
        top = Class::Open;
    }
    Some((top, c.iter().filter(|x| **x == Class::Expanded).count()))
}

#[derive(Default)]
struct Parts {
    findings: Vec<Value>,
    results: Vec<Value>,
    quality: Vec<Value>,
}

fn quality(id: &str, label: Value, value: Value, unit: &str, ok: Option<bool>, req: Value) -> Value {
    json!({"id": id, "label": label, "value": value, "unit": unit, "ok": ok, "requirement": req})
}

fn mt(o: &mut Parts, m: &Value, file: &str) {
    let b = &m["haplogroup"]["best"];
    let (score, depth) = (b["score"].as_f64().unwrap_or(0.0), m["mean_depth"].as_f64().unwrap_or(0.0));
    let sure = score >= MT_SCORE && depth >= MT_DEPTH;
    let sc = format!("{score:.3}");
    o.findings.push(json!({"id": "mt-haplogroup", "text": tx("mt-haplogroup", json!({"group": b["haplogroup"]})),
        "certainty": {"level": if sure { "certain" } else { "partial" }, "text": if sure { tx("score", json!({"score": sc})) } else { tx("mt-low", json!({"score": sc, "depth": format!("{depth:.0}")})) }},
        "source": {"file": file, "path": "haplogroup.best"}}));
    let vars = list(&m["variants"]);
    let mut carrier = false;
    for (i, v) in vars.iter().enumerate() {
        if let Some((_, _, name)) = RNR1.iter().find(|r| list(&v["notation"]).iter().any(|n| n == r.1)) {
            carrier = true;
            o.findings.push(json!({"id": format!("mt-rnr1-{}", v["pos"]), "text": tx("rnr1-carrier", json!({"variant": name, "level": pct(v["level"].as_f64().unwrap_or(0.0))})),
                "certainty": {"level": if v["level"].as_f64().unwrap_or(0.0) >= 0.5 { "certain" } else { "partial" }},
                "meaning": {"text": k("rnr1-meaning"), "guideline": {"name": "CPIC MT-RNR1", "url": "https://cpicpgx.org/guidelines/cpic-guideline-for-aminoglycosides-and-mt-rnr1/"}},
                "source": {"file": file, "path": format!("variants[{i}]")}}));
        }
    }
    if !carrier {
        // the stretches with the three positions must have reads
        let seen = RNR1.iter().all(|r| m["depth_per_100bp"][(r.0 - 1) / 100].as_f64().unwrap_or(0.0) >= MT_DEPTH);
        o.findings.push(json!({"id": "mt-rnr1", "text": k(if seen { "rnr1-none" } else { "rnr1-open" }), "certainty": {"level": if seen { "certain" } else { "none" }}, "source": {"file": file, "path": "variants"}}));
    }
    let het: Vec<&Value> = vars.iter().filter(|v| v["heteroplasmy"] == true).collect();
    o.findings.push(json!({"id": "mt-heteroplasmy", "text": tx("mt-het", json!({"n": het.len()})), "certainty": {"level": if depth >= MT_DEPTH { "certain" } else { "partial" }}, "source": {"file": file, "path": "variants"}}));
    o.results.push(json!({"id": "mt-heteroplasmy", "kind": "table", "title": k("table-het"), "columns": [k("col-variant"), k("col-level"), k("col-depth")],
        "rows": het.iter().map(|v| json!([list(&v["notation"]).iter().map(s).collect::<Vec<_>>().join(" "), pct(v["level"].as_f64().unwrap_or(0.0)), v["depth"]])).collect::<Vec<_>>()}));
    let d = list(&m["depth_per_100bp"]);
    o.results.push(json!({"id": "mt-depth", "kind": "chart", "title": k("chart-depth"), "chart": {"type": "line", "x": {"label": k("chart-pos"), "values": (0..d.len()).map(|i| i * 100 + 1).collect::<Vec<_>>()}, "y": {"label": k("chart-reads"), "values": d}}}));
    let gap = m["not_covered"].as_u64().unwrap_or(0);
    o.quality.push(quality("mt_depth", k("qc-mt-depth"), json!(depth.round() as u64), "x", Some(depth >= MT_DEPTH), tx("qc-min-x", json!({"min": MT_DEPTH as u64}))));
    o.quality.push(quality("mt_not_covered", k("qc-mt-gap"), json!(gap), "", Some(gap <= 100), tx("qc-mt-gap-req", json!({"max": 100}))));
}

fn y(o: &mut Parts, y: &Value, file: &str, sex: Option<&str>) {
    let covered = y["markers_covered"].as_f64().unwrap_or(0.0) / y["markers_total"].as_f64().unwrap_or(1.0).max(1.0);
    let b = &y["best"];
    let src = json!({"file": file, "path": "best"});
    if b.is_object() {
        let score = b["score"].as_f64().unwrap_or(0.0);
        let sure = score >= Y_SCORE && covered >= Y_COVERED;
        let sc = format!("{score:.3}");
        o.findings.push(json!({"id": "y-haplogroup", "text": tx("y-haplogroup", json!({"group": b["haplogroup"]})),
            "certainty": {"level": if sure { "certain" } else { "partial" }, "text": if sure { tx("score", json!({"score": sc})) } else { tx("y-low", json!({"score": sc, "covered": format!("{:.0}", covered * 100.0)})) }}, "source": src}));
        o.quality.push(quality("y_markers", k("qc-y"), pct(covered), "%", Some(covered >= Y_COVERED), tx("qc-y-req", json!({"min": (Y_COVERED * 100.0) as u64}))));
    } else {
        // only reads that show a woman say that there is no Y; a man, or a file whose sex is
        // unknown, just lacks the reads
        let man = sex != Some("female");
        o.findings.push(json!({"id": "y-haplogroup", "text": k(if man { "y-few" } else { "y-none" }), "certainty": {"level": if man { "none" } else { "certain" }}, "source": src}));
        o.quality.push(quality("y_markers", k("qc-y"), pct(covered), "%", if man { Some(false) } else { None }, tx("qc-y-req", json!({"min": (Y_COVERED * 100.0) as u64}))));
    }
}

fn repeats(o: &mut Parts, r: &Value, file: &str) {
    let rg = ranges();
    let mut normal = vec![];
    let mut rows = vec![];
    let mut depth: Vec<u64> = vec![];
    for (li, l) in list(&r["loci"]).iter().enumerate() {
        depth.push(l["flank_depth"].as_u64().unwrap_or(0) * if l["ploidy"] == 1 { 2 } else { 1 });
        for (vi, v) in list(&l["variants"]).iter().enumerate() {
            let id = s(&v["id"]);
            let range = rg.iter().find(|x| x.id == id);
            let class = range.and_then(|x| class_of(x, v));
            let none = list(&v["genotype"]).is_empty();
            let word = match (none, range, class) {
                (true, ..) | (_, Some(_), None) => "class-none",
                (_, None, _) => "class-unrated",
                (_, _, Some((Class::Normal, _))) => "class-normal",
                (_, _, Some((Class::Between, _))) => "class-between",
                (_, _, Some((Class::Open, _))) => "class-open",
                (_, _, Some((Class::Expanded, _))) => "class-expanded",
            };
            rows.push(json!([id, v["unit"], copies(&v["genotype"]), interval(v), range.map(|x| x.normal_max), range.map(|x| x.disease_min), k(word),
                format!("{} / {} / {}", v["reads"]["spanning"], v["reads"]["flanking"], v["reads"]["in_repeat"]), repeat_check(&id).map(|x| format!("{:.1} %", x * 100.0))]));
            if v["motifs"].is_object() {
                o.findings.push(rfc1(v, json!({"file": file, "path": format!("loci[{li}].variants[{vi}]")})));
            }
            let Some(x) = range else { continue };
            let src = json!({"file": file, "path": format!("loci[{li}].variants[{vi}]")});
            let Some((c, up)) = class else {
                o.findings.push(json!({"id": format!("repeat-{id}"), "text": tx("rep-none", json!({"gene": id})), "certainty": {"level": "none"}, "source": src}));
                continue;
            };
            let key = match c {
                Class::Normal => {
                    normal.push(id);
                    continue;
                }
                Class::Between => "rep-between",
                Class::Open => "rep-open",
                Class::Expanded => "rep-expanded",
            };
            let mut f = json!({"id": format!("repeat-{id}"),
                "text": tx(key, json!({"gene": id, "copies": copies(&v["genotype"]), "normal": x.normal_max, "limit": x.disease_min, "disease": k(&format!("disease-{id}"))})),
                "certainty": {"level": if c == Class::Open { "none" } else { "partial" }, "text": tx("rep-interval", json!({"interval": interval(v)}))}, "source": src});
            if c == Class::Expanded || c == Class::Open {
                let mut m = json!({"text": k("rep-confirm")});
                if x.inheritance == "AR" && up < 2 {
                    m["text"] = tx("two", json!({"a": k("rep-recessive"), "b": k("rep-confirm")}));
                }
                let long = list(&v["genotype"]).iter().filter_map(Value::as_u64).max().unwrap_or(0) as u32;
                if let Some(full) = x.full_min.filter(|&n| c == Class::Expanded && long < n) {
                    m["text"] = tx("two", json!({"a": tx("rep-reduced", json!({"full": full})), "b": m["text"]}));
                }
                f["meaning"] = m;
            }
            if id == "ATXN1" && c == Class::Between {
                f["meaning"] = json!({"text": k("rep-atxn1")});
            }
            o.findings.push(f);
        }
    }
    if !normal.is_empty() {
        o.findings.push(json!({"id": "repeats-normal", "text": tx("rep-normal", json!({"n": normal.len(), "genes": normal.join(", ")})), "certainty": {"level": "certain"}, "source": {"file": file, "path": "loci"}}));
    }
    let cols = ["col-locus", "col-unit", "col-copies", "col-interval", "col-normal", "col-disease-min", "col-class", "col-reads", "col-check"].map(k);
    o.results.push(json!({"id": "repeats", "kind": "table", "title": k("table-repeats"), "columns": cols, "rows": rows}));
    depth.sort_unstable();
    let med = depth.get(depth.len() / 2).copied().unwrap_or(0);
    o.quality.push(quality("repeat_reads", k("qc-rep-depth"), json!(med), "", Some(med >= 15), tx("qc-rep-req", json!({"min": 15}))));
}

/// RFC1 by the unit of its reads: CANVAS needs both alleles expanded with a pathogenic unit
fn rfc1(v: &Value, src: Value) -> Value {
    use crate::repeats::RFC1_PATHOGENIC;
    let mut m: Vec<(&str, u64)> = v["motifs"].as_object().into_iter().flatten().map(|(k, n)| (k.as_str(), n.as_u64().unwrap_or(0))).collect();
    m.sort_by_key(|x| std::cmp::Reverse(x.1));
    let names = |bad: bool| m.iter().filter(|x| RFC1_PATHOGENIC.contains(&x.0) == bad).map(|x| x.0).collect::<Vec<_>>().join(", ");
    let (bad, other) = (names(true), names(false));
    let reads = m.iter().map(|x| format!("{} {}", x.0, x.1)).collect::<Vec<_>>().join(", ");
    let few = m.iter().map(|x| x.1).sum::<u64>() < RFC1_READS;
    let key = match (few, bad.is_empty(), other.is_empty()) {
        (true, true, _) => "rfc1-few",
        (_, true, _) => "rfc1-none",
        (_, false, false) => "rfc1-one",
        (_, false, true) => "rfc1-only",
    };
    let mut f = json!({"id": "repeat-RFC1", "text": tx(key, json!({"units": bad, "other": other})), "certainty": {"level": if key == "rfc1-few" { "none" } else { "partial" }}, "source": src});
    if !reads.is_empty() {
        f["certainty"]["text"] = tx("rfc1-reads", json!({"reads": reads}));
    }
    if !bad.is_empty() {
        let own = k(if key == "rfc1-only" { "rfc1-both" } else if m.iter().any(|x| x.0 == "AAAGG") { "rfc1-aaagg" } else { "rfc1-carrier" });
        f["meaning"] = json!({"text": tx("two", json!({"a": own, "b": k("rep-confirm")}))});
    }
    f
}

fn dip(d: &Value) -> String {
    list(d).iter().map(s).collect::<Vec<_>>().join("/")
}

fn pgx(o: &mut Parts, p: &Value, file: &str, sex: Option<&str>) {
    let d6 = cell(VAL_D6, &["all", "loci-wgs"], "consistent") / cell(VAL_D6, &["all", "loci-wgs"], "gene_calls").max(1.0);
    let mut rows = vec![];
    let mut low_all = 0;
    for (gi, g) in list(&p["genes"]).iter().enumerate() {
        let gene = s(&g["gene"]);
        let a = list(&g["diplotype"]);
        // a man has one G6PD
        let one = gene == "G6PD" && sex == Some("male") && a.len() == 2 && a[0] == a[1];
        let d = if one { s(&a[0]) } else { dip(&g["diplotype"]) };
        let ph = &g["phenotype"];
        // the CFTR table speaks of patients only: no statement for everyone else
        let pheno = ph["phenotype"].as_str().filter(|_| gene != "CFTR");
        // with the odds of the call over it, rounded to two digits: *4/*9 (1:480)
        let odds = list(&g["equal_odds"]);
        let equal: Vec<String> = list(&g["equal"]).iter().enumerate().map(|(i, d)| match odds.get(i).and_then(|x| x.as_f64()) {
            Some(x) if x >= 2.0 => {
                let k = 10f64.powi((x.log10().floor() as i32 - 1).max(0));
                format!("{} (1:{})", dip(d), ((x / k).round() * k) as u64)
            }
            _ => dip(d),
        }).collect();
        let or = list(&ph["or"]);
        let (new, low) = (list(&g["unexplained"]).len(), list(&g["low_coverage"]).len());
        low_all += low;
        let cn = g["copy_number"]["cyp2d6"].as_u64();
        let three = list(&g["three"]);
        let many = !three.is_empty() || match g["copy_number"]["unnamed"].as_u64() { Some(n) => n > 0, None => cn.is_some_and(|n| n > 2) };
        let mut why = vec![];
        let open = list(&g["untested"]);
        if !open.is_empty() {
            let mut names = open.iter().take(4).map(s).collect::<Vec<_>>().join(", ");
            if open.len() > 4 {
                names.push_str(&format!(" (+{})", open.len() - 4));
            }
            let all = list(&g["variants"]).len();
            let min = crate::pgx::MIN_READS;
            let note = if low == all {
                tx("pgx-empty", json!({"all": all, "min": min}))
            } else {
                tx("two", json!({"a": tx("pgx-untested", json!({"n": low, "all": all, "min": min, "alleles": names})), "b": tx("pgx-read-as", json!({"diplotype": dip(&g["read_as"])}))}))
            };
            let mut f = json!({"id": format!("pgx-{gene}"), "text": tx("pgx-open", json!({"gene": gene})), "certainty": {"level": "none", "text": note}, "source": {"file": file, "path": format!("genes[{gi}]")}});
            if DRUGS.iter().any(|x| x.0 == gene) {
                f["meaning"] = json!({"text": tx("pgx-drugs", json!({"drugs": k(&format!("drugs-{gene}"))}))});
            }
            o.findings.push(f);
            rows.push(json!([gene, k("class-none"), k("class-none"), null, "", k(&format!("drugs-{gene}")), null]));
            continue;
        }
        if !three.is_empty() {
            why.push(tx("pgx-d6-three", json!({"copies": cn, "alleles": three.iter().map(s).collect::<Vec<_>>().join(", ")})));
        } else if many {
            why.push(k("pgx-d6-cn"));
        } else if gene == "CYP2D6" {
            why.push(tx("pgx-d6", json!({"pct": pct(d6)})));
        }
        if let Some(x) = g["copy_number"]["or"][1].as_u64().filter(|x| Some(*x) != cn) {
            why.push(tx("pgx-d6-copies", json!({"copies": cn, "other": x})));
        }
        if !equal.is_empty() {
            let n = equal.len();
            let mut others = equal[..n.min(4)].join(", ");
            if n > 4 {
                others.push_str(&format!(" (+{})", n - 4));
            }
            why.push(if !or.is_empty() && pheno.is_some() {
                tx("pgx-equal-pheno", json!({"others": others, "phenotypes": or.iter().map(|x| pheno_key(x.as_str().unwrap_or(""))).collect::<Vec<_>>()}))
            } else {
                tx(if pheno.is_some() { "pgx-equal-same" } else { "pgx-equal" }, json!({"others": others}))
            });
        }
        if equal.is_empty() && !or.is_empty() && pheno.is_some() {
            why.push(tx("pgx-cis", json!({"phenotypes": or.iter().map(|x| pheno_key(x.as_str().unwrap_or(""))).collect::<Vec<_>>()})));
        }
        // equals with the same phenotype leave the statement that counts unchanged
        let same = !equal.is_empty() && pheno.is_some() && or.is_empty();
        let mut sure = why.is_empty() || (same && why.len() == 1 && gene != "CYP2D6");
        if new > 0 {
            sure = false;
            why.push(tx("pgx-unexplained", json!({"n": new})));
        }
        if low > 0 {
            sure = false;
            why.push(tx("pgx-low", json!({"n": low})));
        }
        if g["lod"].as_f64().unwrap_or(0.0) < PGX_LOD && cn != Some(0) {
            sure = false;
            why.push(k("pgx-lod"));
        }
        let clot = CLOT.iter().find(|x| x.0 == gene);
        let text = if let Some((_, variant)) = clot {
            // the two genes with one variant each: named by it, not by "rs6025 reference (C)"
            let n = a.iter().filter(|x| !s(x).contains("reference")).count();
            tx(["clot-none", "clot-one", "clot-two"][n.min(2)], json!({"gene": gene, "variant": variant}))
        } else if many {
            tx("pgx-cn", json!({"copies": cn, "diplotype": d}))
        } else if let Some(ph) = pheno {
            tx("pgx-diplotype", json!({"gene": gene, "diplotype": d, "phenotype": pheno_key(ph)}))
        } else {
            tx("pgx-diplotype-only", json!({"gene": gene, "diplotype": d}))
        };
        let level = if sure { "certain" } else if many { "none" } else { "partial" };
        let note = why.into_iter().reduce(|a, b| tx("two", json!({"a": a, "b": b}))).unwrap_or_else(|| k("pgx-certain"));
        let mut f = json!({"id": format!("pgx-{gene}"), "text": text, "certainty": {"level": level, "text": note}, "source": {"file": file, "path": format!("genes[{gi}]")}});
        if DRUGS.iter().any(|x| x.0 == gene) {
            f["meaning"] = json!({"text": tx("pgx-drugs", json!({"drugs": k(&format!("drugs-{gene}"))}))});
        }
        o.findings.push(f);
        rows.push(json!([gene, d, match (many, pheno) { (false, Some(x)) => pheno_key(x), (true, _) => k("class-none"), _ => k("pheno-none") }, ph["activity_score"], equal.join(", "), k(&format!("drugs-{gene}")),
            Some(cell(VAL_GENES, &[&gene, "loci-wgs"], "calls")).filter(|n| *n > 0.0).map(|n| cell(VAL_GENES, &[&gene, "loci-wgs"], "consistent") / n).or((gene == "CYP2D6").then_some(d6)).map(|x| format!("{:.1} %", x * 100.0))]));
    }
    let cols = ["col-gene", "col-diplotype", "col-phenotype", "col-activity", "col-equal", "col-drugs", "col-check"].map(k);
    o.results.push(json!({"id": "pharmacogenes", "kind": "table", "title": k("table-pgx"), "columns": cols, "rows": rows}));
    o.quality.push(quality("pgx_low_coverage", k("qc-pgx-low"), json!(low_all), "", Some(low_all == 0), k("qc-pgx-req")));
}

/// the report part from the results under `prefix`
pub fn build(prefix: &str) -> Result<Value, String> {
    let sample = std::path::Path::new(prefix).file_name().map(|n| n.to_string_lossy().into_owned()).unwrap_or_default();
    let sum = read(&format!("{prefix}.json")).filter(|v| v["schema"] == crate::all::SCHEMA);
    let res: Vec<(&str, Option<Value>)> = crate::all::PARTS.iter().map(|p| (*p, read(&format!("{prefix}.{p}.json")))).collect();
    if res.iter().all(|r| r.1.is_none()) {
        return Err(format!("{prefix}: no result found"));
    }
    let get = |p: &str| res.iter().find(|r| r.0 == p).and_then(|r| r.1.as_ref());
    let sex = get("repeats").and_then(|r| r["sex"].as_str()).or_else(|| sum.as_ref().and_then(|x| x["sex"].as_str()));

    let mut o = Parts::default();
    for (p, r) in &res {
        let file = format!("{sample}.{p}.json");
        match (r, *p) {
            (Some(r), "mt") => mt(&mut o, r, &file),
            (Some(r), "y") => y(&mut o, r, &file, sex),
            (Some(r), "repeats") => repeats(&mut o, r, &file),
            (Some(r), _) => pgx(&mut o, r, &file, sex),
            (None, _) => {}
        }
        let e = sum.as_ref().map(|x| &x["parts"][*p]).filter(|x| x["state"] == "failed").map(|x| &x["error"]);
        if let Some(e) = e {
            o.findings.push(json!({"id": format!("part-{p}"), "text": tx("part-failed", json!({"part": k(&format!("part-{p}")), "code": e["code"], "message": e["message"]})), "certainty": {"level": "none"}, "source": {"file": format!("{sample}.json"), "path": format!("parts.{p}")}}));
        }
    }
    if let Some(x) = &sum {
        let n = |st: &[&str]| crate::all::PARTS.iter().filter(|p| st.contains(&x["parts"][**p]["state"].as_str().unwrap_or(""))).count();
        o.quality.insert(0, quality("parts", k("qc-parts"), json!(format!("{} / {}", n(&["done"]), n(&["done", "failed"]))), "", Some(n(&["failed"]) == 0), k("qc-parts-req")));
    }

    // head: from the log of the whole run, or of the first part that has one
    let logs: Vec<Vec<Value>> = ["", ".mt", ".y", ".repeats", ".pgx"].iter().map(|p| log(prefix, p)).filter(|l| l.first().is_some_and(|e| e["kind"] == "header")).collect();
    let header = logs.first().map(|l| l[0].clone()).unwrap_or(Value::Null);
    let runtime = logs.first().and_then(|l| l.last()).and_then(|e| e["t"].as_f64());
    let mut data = vec![];
    if let Some(m) = get("mt") {
        data.push(json!({"name": "PhyloTree (rCRS)", "version": m["haplogroup"]["tree"]}));
    }
    if let Some(y) = get("y") {
        data.push(json!({"name": "YFull / Yleaf", "version": format!("{} markers", y["markers_total"])}));
    }
    if let Some(r) = get("repeats") {
        data.push(json!({"name": "ExpansionHunter catalog", "version": r["catalog"]}));
    }
    if let Some(p) = get("pgx") {
        data.push(json!({"name": "PharmCAT", "version": list(&p["genes"]).iter().map(|g| s(&g["definitions"])).max()}));
    }
    // the file the part speaks for: the summary, or the first result
    let main = if sum.is_some() { format!("{sample}.json") } else { format!("{sample}.{}.json", res.iter().find(|r| r.1.is_some()).map(|r| r.0).unwrap_or("mt")) };
    let raw = std::fs::read(std::path::Path::new(prefix).with_file_name(&main)).map_err(|e| format!("{main}: {e}"))?;
    let schema = serde_json::from_slice::<Value>(&raw).map(|v| v["schema"].clone()).unwrap_or(Value::Null);
    let date = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).map(|d| ymd(d.as_secs() / 86400)).unwrap_or_default();
    let head = json!({
        "title": k("title"), "tool": "loci-wgs", "version": env!("CARGO_PKG_VERSION"), "commit": option_env!("LOCI_WGS_COMMIT").unwrap_or("unknown"), "sample": sample,
        "inputs": header["inputs"].as_array().map(|a| a.iter().take(1).cloned().collect::<Vec<_>>()).unwrap_or_default(), "data": data, "date": date,
        "runtime_s": runtime.map(|t| (t * 10.0).round() / 10.0), "result": {"file": main, "schema": schema, "crc32": crc(&raw)}, "notice": k("ruo"),
    });

    let v = |t: &str, key: &[&str], c: &str| cell(t, key, c);
    let all = ["all", "loci-wgs"];
    let src = |f: &str| format!("validation/results/2026-12/{f}");
    let mut validation = vec![];
    let mut limits = vec![k("limit-build")];
    let mut refs = vec![("1000g", "Byrska-Bishop, M., Evani, U. S., Zhao, X., et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. Cell, 185(18), 3426–3440.", "10.1016/j.cell.2022.08.008")];
    if get("mt").is_some() {
        validation.push(json!({"id": "mt", "text": tx("val-mt", json!({"same": v(VAL_MT, &all, "same_haplogroup") as u64, "pairs": v(VAL_MT, &all, "mother_child_pairs") as u64})), "source": src("mt.tsv")}));
        refs.push(("phylotree", "van Oven, M., & Kayser, M. (2009). Updated comprehensive phylogenetic tree of global human mitochondrial DNA variation. Human Mutation, 30(2), E386–E394.", "10.1002/humu.20921"));
        refs.push(("haplogrep3", "Schönherr, S., Weissensteiner, H., Kronenberg, F., & Forer, L. (2023). Haplogrep 3 - an interactive haplogroup classification and analysis platform. Nucleic Acids Research, 51(W1), W263–W268.", "10.1093/nar/gkad284"));
    }
    if get("y").is_some() {
        validation.push(json!({"id": "y", "text": tx("val-y", json!({"good": v(VAL_Y, &["all"], "consistent") as u64, "men": v(VAL_Y, &["all"], "men_with_truth") as u64, "same": v(VAL_Y, &["all"], "same_haplogroup") as u64, "pairs": v(VAL_Y, &["all"], "father_son_pairs") as u64})), "source": src("y.tsv")}));
        refs.push(("yleaf", "Ralf, A., Montiel González, D., Zhong, K., & Kayser, M. (2018). Yleaf: Software for human Y-chromosomal haplogroup inference from next-generation sequencing data. Molecular Biology and Evolution, 35(5), 1291–1294.", "10.1093/molbev/msy032"));
        refs.push(("poznik", "Poznik, G. D., Xue, Y., Mendez, F. L., et al. (2016). Punctuated bursts in human male demography inferred from 1,244 worldwide Y-chromosome sequences. Nature Genetics, 48(6), 593–599.", "10.1038/ng.3559"));
    }
    if get("mt").is_some() || get("y").is_some() {
        limits.push(k("limit-hap"));
    }
    if get("repeats").is_some() {
        validation.push(json!({"id": "repeats", "text": tx("val-repeats", json!({"exact": v(VAL_REPEATS, &["all", "loci-wgs", "exact"], "consistent_pct_ci95"), "ci": v(VAL_REPEATS, &["all", "loci-wgs", "ci95"], "consistent_pct_ci95")})), "source": src("repeats.tsv")}));
        let weak: Vec<&str> = VAL_LOCI.lines().skip(1).filter_map(|l| l.split('\t').next()).filter(|id| repeat_check(id).is_some_and(|x| x < REPEAT_RELIABLE)).collect();
        limits.push(tx("limit-long", json!({"loci": weak.join(", ")})));
        limits.push(k("limit-motif"));
        refs.push(("expansionhunter", "Dolzhenko, E., Deshpande, V., Schlesinger, F., et al. (2019). ExpansionHunter: a sequence-graph-based tool to analyze variation in short tandem repeat regions. Bioinformatics, 35(22), 4754–4756.", "10.1093/bioinformatics/btz431"));
    }
    if let Some(p) = get("pgx") {
        validation.push(json!({"id": "pgx", "text": tx("val-pgx", json!({"good": v(VAL_PGX, &all, "consistent") as u64, "n": v(VAL_PGX, &all, "gene_calls") as u64})), "source": src("pgx.tsv")}));
        if list(&p["genes"]).iter().any(|g| g["gene"] == "CYP2D6") {
            validation.push(json!({"id": "cyp2d6", "text": tx("val-d6", json!({"good": v(VAL_D6, &all, "consistent") as u64, "n": v(VAL_D6, &all, "gene_calls") as u64})), "source": src("pgx_cyp2d6.tsv")}));
            limits.push(k("limit-d6"));
            refs.push(("cyrius", "Chen, X., Shen, F., Gonzaludo, N., et al. (2021). Cyrius: accurate CYP2D6 genotyping using whole-genome sequencing data. The Pharmacogenomics Journal, 21(2), 251–261.", "10.1038/s41397-020-00205-5"));
        }
        limits.push(k("limit-phase"));
        limits.push(k("limit-known"));
        refs.push(("pharmcat", "Sangkuhl, K., Whirl-Carrillo, M., Whaley, R. M., et al. (2020). Pharmacogenomics Clinical Annotation Tool (PharmCAT). Clinical Pharmacology & Therapeutics, 107(1), 203–210.", "10.1002/cpt.1568"));
    }
    if o.findings.iter().any(|f| s(&f["id"]).starts_with("mt-rnr1-")) {
        refs.push(("cpic-rnr1", "McDermott, J. H., Wolf, J., Hoshitsuki, K., et al. (2022). Clinical Pharmacogenetics Implementation Consortium guideline for the use of aminoglycosides based on MT-RNR1 genotype. Clinical Pharmacology & Therapeutics, 111(2), 366–372.", "10.1002/cpt.2309"));
    }

    let ok = o.quality.iter().all(|q| q["ok"].as_bool() != Some(false));
    let mut part = Map::new();
    part.insert("schema".into(), json!(SCHEMA));
    part.insert("head".into(), head);
    part.insert("findings".into(), json!(o.findings));
    part.insert("results".into(), json!(o.results));
    part.insert("quality".into(), json!({"ok": ok, "items": o.quality}));
    part.insert("method".into(), json!({"text": k("method-text"), "paper": {"text": tx("method-code", json!({"url": crate::html::REPO})), "url": crate::html::REPO}}));
    part.insert("validation".into(), json!(validation));
    part.insert("limits".into(), json!(limits.into_iter().map(|t| json!({"text": t, "sample": false})).collect::<Vec<_>>()));
    part.insert("references".into(), json!(refs.into_iter().map(|(id, apa, doi)| json!({"id": id, "apa": apa, "doi": doi})).collect::<Vec<_>>()));
    part.insert("messages".into(), json!({"de": ftl(true), "en": ftl(false)}));
    let body = serde_json::to_string(&Value::Object(part.clone())).unwrap();
    part.insert("checksum".into(), json!({"algorithm": "crc32", "scope": "the part as compact JSON without this field", "value": crc(body.as_bytes())}));
    Ok(Value::Object(part))
}

/// date of a day since 1970 (proleptic Gregorian calendar)
fn ymd(days: u64) -> String {
    let z = days as i64 + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z.rem_euclid(146_097);
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    format!("{:04}-{m:02}-{:02}", yoe + era * 400 + i64::from(m <= 2), doy - (153 * mp + 2) / 5 + 1)
}

/// write `PREFIX.report.json`
pub fn write(prefix: &str) -> Result<String, String> {
    let part = build(prefix)?;
    let out = format!("{prefix}.report.json");
    std::fs::write(&out, serde_json::to_string_pretty(&part).unwrap() + "\n").map_err(|e| format!("{out}: {e}"))?;
    Ok(out)
}

/// the part as plain text in one language (what a report shows, without layout)
pub fn text(part: &Value, de: bool) -> String {
    let m = s(&part["messages"][if de { "de" } else { "en" }]);
    let r = |t: &Value| resolve(&m, t);
    let h = &part["head"];
    let mut o = format!("{} · {} · loci-wgs {} ({})\n{}\n", r(&h["title"]), s(&h["sample"]), s(&h["version"]), s(&h["commit"]), r(&h["notice"]));
    let mut sec = |key: &str, lines: Vec<String>| o.push_str(&format!("\n{}\n{}\n", r(&k(key)), lines.join("\n")));
    sec("sec-findings", list(&part["findings"]).iter().map(|f| {
        let mark = match f["certainty"]["level"].as_str() { Some("certain") => "+", Some("partial") => "~", _ => "?" };
        let mut l = format!("{mark} {}", r(&f["text"]));
        if f["certainty"]["text"].is_object() {
            l.push_str(&format!(" [{}]", r(&f["certainty"]["text"])));
        }
        if f["meaning"].is_object() {
            l.push_str(&format!("\n    {}", r(&f["meaning"]["text"])));
        }
        l
    }).collect());
    sec("sec-results", list(&part["results"]).iter().filter(|x| x["kind"] == "table").map(|x| {
        let row = |c: &Value| list(c).iter().map(&r).collect::<Vec<_>>().join(" | ");
        format!("{}\n  {}\n{}", r(&x["title"]), row(&x["columns"]), list(&x["rows"]).iter().map(|c| format!("  {}", row(c))).collect::<Vec<_>>().join("\n"))
    }).collect());
    sec("sec-quality", list(&part["quality"]["items"]).iter().map(|q| {
        let mark = match q["ok"].as_bool() { Some(true) => "ok", Some(false) => "!!", None => "  " };
        format!("{mark} {}: {}{} ({})", r(&q["label"]), r(&q["value"]), s(&q["unit"]), r(&q["requirement"]))
    }).collect());
    sec("sec-method", vec![r(&part["method"]["text"]), r(&part["method"]["paper"]["text"])]);
    sec("sec-validation", list(&part["validation"]).iter().map(|v| format!("- {}", r(&v["text"]))).collect());
    sec("sec-limits", list(&part["limits"]).iter().map(|v| format!("- {}", r(&v["text"]))).collect());
    sec("sec-references", list(&part["references"]).iter().map(|x| format!("- {} https://doi.org/{}", s(&x["apa"]), s(&x["doi"]))).collect());
    o
}

/// `loci-wgs report PREFIX [--text de|en]`: write the part again, or print it as text
pub fn run(args: &[String]) {
    let usage = || -> ! { crate::errors::fail("LO-E001", "usage: loci-wgs report PREFIX [--text de|en]") };
    let (prefix, lang) = match args {
        [p] if !p.starts_with("--") => (p, None),
        [p, t, l] if t == "--text" && (l == "de" || l == "en") => (p, Some(l == "de")),
        _ => usage(),
    };
    let prefix = prefix.trim_end_matches(".json").trim_end_matches(".report");
    match lang {
        Some(de) => match build(prefix) {
            Ok(p) => print!("{}", text(&p, de)),
            Err(e) => crate::errors::fail("LO-E021", &e),
        },
        None => match write(prefix) {
            Ok(out) => eprintln!("[report] wrote {out}"),
            Err(e) if e.contains("no result") => crate::errors::fail("LO-E021", &e),
            Err(e) => crate::errors::fail("LO-E020", &e),
        },
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn args(t: &str) -> Vec<String> {
        let mut v: Vec<String> = t.match_indices("{ $").map(|(i, _)| t[i + 3..].split(' ').next().unwrap().to_string()).collect();
        v.sort();
        v.dedup();
        v
    }

    #[test]
    fn both_languages_have_the_same_messages_and_arguments() {
        let (d, e) = (ftl(true), ftl(false));
        assert_eq!(d.lines().count(), e.lines().count());
        let mut seen = std::collections::HashSet::new();
        for (a, b) in d.lines().zip(e.lines()) {
            let ((ka, ta), (kb, tb)) = (a.split_once(" = ").unwrap(), b.split_once(" = ").unwrap());
            assert_eq!(ka, kb);
            assert!(seen.insert(ka), "{ka} twice");
            assert!(!ta.is_empty() && !tb.is_empty(), "{ka}");
            assert_eq!(args(ta), args(tb), "{ka}");
        }
    }

    #[test]
    fn numbers_come_from_the_validation_tables() {
        assert_eq!(cell(VAL_MT, &["all", "loci-wgs"], "mother_child_pairs"), 100.0);
        assert!(cell(VAL_REPEATS, &["all", "loci-wgs", "ci95"], "consistent_pct_ci95") > 90.0);
        assert!(cell(VAL_D6, &["all", "loci-wgs"], "gene_calls") == 200.0);
        assert!(repeat_check("HTT").unwrap() > 0.95 && repeat_check("nothing").is_none());
        assert_eq!(ymd(0), "1970-01-01");
        assert_eq!(ymd(20_811), "2026-12-24");
    }

    #[test]
    fn factor_v_leiden_and_prothrombin_are_named_by_copies() {
        let (r, v) = ("rs6025 reference (C)", "rs6025 Factor V Leiden (T)");
        for (d, key) in [([r, r], "clot-none"), ([r, v], "clot-one"), ([v, v], "clot-two")] {
            let mut o = Parts::default();
            pgx(&mut o, &json!({"genes": [{"gene": "F5", "diplotype": d, "variants": [{"position": 1, "reads": [30, 0]}], "lod": 5.0, "equal": [], "unexplained": [], "low_coverage": []}]}), "S.pgx.json", None);
            assert_eq!((&o.findings[0]["text"]["key"], &o.findings[0]["certainty"]["level"]), (&json!(key), &json!("certain")));
        }
    }

    #[test]
    fn missing_reads_never_read_as_a_result() {
        let v = |n: u32| json!({"position": 1, "reads": [n, 0]});
        let gene = |vars: Value, low: Value| json!({"genes": [{"gene": "CYP2C19", "diplotype": ["?", "?"], "read_as": ["*1", "*1"], "untested": ["*2", "*17"], "low_coverage": low, "variants": vars, "lod": 0.0, "equal": [], "unexplained": []}]});
        // one of two positions without reads, then both
        for (vars, low, note) in [(json!([v(0), v(30)]), json!(["a"]), "two"), (json!([v(0), v(0)]), json!(["a", "b"]), "pgx-empty")] {
            let mut o = Parts::default();
            pgx(&mut o, &gene(vars, low), "S.pgx.json", None);
            let f = &o.findings[0];
            assert_eq!((&f["text"]["key"], &f["certainty"]["level"], &f["certainty"]["text"]["key"]), (&json!("pgx-open"), &json!("none"), &json!(note)));
            assert!(!o.results[0].to_string().contains("*1"));
        }
        // no Y markers: only a woman has no Y chromosome
        for (sex, key, level) in [(Some("female"), "y-none", "certain"), (Some("male"), "y-few", "none"), (Some("unknown"), "y-few", "none"), (None, "y-few", "none")] {
            let mut o = Parts::default();
            y(&mut o, &json!({"markers_covered": 0, "markers_total": 100, "best": null}), "S.y.json", sex);
            assert_eq!((&o.findings[0]["text"]["key"], &o.findings[0]["certainty"]["level"]), (&json!(key), &json!(level)));
        }
    }
}
