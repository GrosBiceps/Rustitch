//! Ports of the C# unit tests in `tests/*.cs` that cover the core (step 1).

use std::sync::Arc;

use stitch::alignment::{Alignment, AlignmentType};
use stitch::ambiguity::{add_path, new_node, simplify, topology};
use stitch::enforce_unique::fits;
use stitch::helper::{
    combinations, from_sloppy_pro_forma, permutations, variations, variations_pairs,
};
use stitch::read::{NameFilter, Read};
use stitch::scoring_matrix::ScoringMatrix;
use stitch::template::{ScoringParameter, Segment, Template, TemplateLocation};

fn read(s: &str) -> Arc<Read> {
    Arc::new(Read::simple(s.bytes().collect(), None, "R", None))
}

fn align(a: &str, b: &str, sm: &ScoringMatrix, ty: AlignmentType) -> Alignment {
    Alignment::new(read(a), read(b), sm, ty, 0)
}

// ---- AlignmentTest.cs ----------------------------------------------------------------------

fn check(
    a: &str,
    b: &str,
    ty: AlignmentType,
    score: i32,
    start_a: usize,
    start_b: usize,
    path: &str,
) {
    let sm = ScoringMatrix::default_matrix();
    let r = align(a, b, &sm, ty);
    assert_eq!(r.score, score, "{} {}", a, b);
    assert_eq!(r.start_a, start_a);
    assert_eq!(r.start_b, start_b);
    assert_eq!(r.short_path(), path);
}

#[test]
fn alignment_equal() {
    assert!(ScoringMatrix::default_matrix().contains(b'A'));
    check("ACCGW", "ACCGW", AlignmentType::Local, 40, 0, 0, "MMMMM");
}

#[test]
fn alignment_insertion() {
    check("ACGW", "ACFGW", AlignmentType::Local, 27, 0, 0, "MMIMM");
    let sm = ScoringMatrix::default_matrix();
    assert_eq!(
        align("ACGW", "ACFGW", &sm, AlignmentType::Local).very_short_path(),
        "2M1I2M"
    );
}

#[test]
fn alignment_deletion() {
    check("ACFGW", "ACGW", AlignmentType::Local, 27, 0, 0, "MMDMM");
}

#[test]
fn alignment_isobaric() {
    check("AFGGW", "AFNW", AlignmentType::Local, 29, 0, 0, "MMS[2,1]M");
}

#[test]
fn alignment_switched() {
    check(
        "AFGGW",
        "AGFGW",
        AlignmentType::Local,
        28,
        0,
        0,
        "MS[2,2]MM",
    );
}

#[test]
fn alignment_local() {
    check("AFGGEW", "FGGD", AlignmentType::Local, 24, 1, 0, "MMM");
}

#[test]
fn alignment_global() {
    check("AFGGEW", "FGGD", AlignmentType::Global, 13, 0, 0, "DMMMMD");
}

#[test]
fn alignment_global_for_b() {
    check(
        "AFGGEW",
        "FGGD",
        AlignmentType::GlobalForB,
        23,
        1,
        0,
        "MMMM",
    );
}

#[test]
fn alignment_start_with_isobaric() {
    check(
        "DLVQL",
        "EVVQL",
        AlignmentType::GlobalForB,
        29,
        0,
        0,
        "S[2,2]MMM",
    );
}

#[test]
fn alignment_end_alignment() {
    let sm = ScoringMatrix::default_matrix();
    let r = align(
        "MELSSLRSEDTAVYYCARAFGGEW",
        "FNEWAEYFQHWGQGTLVTVSS",
        &sm,
        AlignmentType::EndAlignment,
    );
    assert_eq!((r.len_a, r.len_b, r.score), (5, 4, 29));
}

#[test]
fn alignment_end_alignment_with_gap() {
    let sm = ScoringMatrix::default_matrix();
    let r = align(
        "MELSSLRSEDTAVYYCARAFGGW",
        "FNEWAEYFQHWGQGTLVTVSS",
        &sm,
        AlignmentType::EndAlignment,
    );
    assert_eq!((r.len_a, r.len_b, r.score), (4, 4, 16));
}

#[test]
fn alignment_read_align_long_read() {
    let sm = ScoringMatrix::default_matrix();
    let r1 = align(
        "MELSSLRSEDTAVYYCARAFGGW",
        "FNEWAEYMELSSLRSEDTAVYYCARAFGGWFNEWAEY",
        &sm,
        AlignmentType::ReadAlign,
    );
    let r2 = align(
        "MELSSLRSEDTAVYYCARAFGGW",
        "MELSSLRSEDTAVYYCARAFGGW",
        &sm,
        AlignmentType::ReadAlign,
    );
    assert_eq!(
        (r1.len_a, r1.len_b, r1.score),
        (r2.len_a, r2.len_b, r2.score)
    );
}

#[test]
fn alignment_read_align_short_read() {
    let sm = ScoringMatrix::default_matrix();
    let r1 = align(
        "MELSSLRSEDTAVYYCARAFGGW",
        "SSLRSEDTAVYYCAR",
        &sm,
        AlignmentType::ReadAlign,
    );
    let r2 = align(
        "MELSSLRSEDTAVYYCARAFGGW",
        "SSLRSEDTAVYYCAR",
        &sm,
        AlignmentType::GlobalForB,
    );
    assert_eq!(
        (r1.len_a, r1.len_b, r1.score),
        (r2.len_a, r2.len_b, r2.score)
    );
}

#[test]
fn alignment_pathological_long_case() {
    let sm = ScoringMatrix::blosum62();
    let a = "EVQLLESGGGLVQPGGSLRLSCAASGFTFSSYAMSWVRQAPGKGLEWVSAISGSGGSTYYADSVKGRFTISRDNSKNTLYLQMNSLRAEDTAVYYCAKXXXXXXXXXXXXXXXXXXXX";
    let b = "DVQCTESGGGLVKPGGSLRLSCAASGYPFSSYKMSWVRQAPGKGLKWVASISADGTYVNYADSVKGRFTISRDLAKNSLYLQMKDLRAEDTAVYFCARDGGRELSPFEKWGQGILVVVTSV";
    let r1 = align(a, b, &sm, AlignmentType::ReadAlign);
    let r2 = align(a, b, &sm, AlignmentType::GlobalForB);
    assert_eq!(r1.len_a, r2.len_a);
    assert_ne!(r1.len_b, r2.len_b);
    assert_ne!(r1.score, r2.score);
}

// ---- ScoringMatrixTest.cs ------------------------------------------------------------------

#[test]
fn scoring_identity() {
    let sm = ScoringMatrix::default_matrix();
    assert_eq!(sm.score(b"A", b"A"), 8);
    assert_eq!(sm.score(b"AA", b"AA"), 0);
    assert_eq!(sm.score(b"AAA", b"AAA"), 0);
}

#[test]
fn scoring_index() {
    let sm = ScoringMatrix::default_matrix();
    let (a, c, aa, ac, aaa) = (
        sm.index(b"A"),
        sm.index(b"C"),
        sm.index(b"AA"),
        sm.index(b"AC"),
        sm.index(b"AAA"),
    );
    for v in [a, c, aa, ac, aaa] {
        assert_ne!(v, 0);
    }
    assert_ne!(a, c);
    assert_ne!(a, aaa);
    assert_ne!(aa, aaa);
    assert_ne!(ac, aaa);
    assert_ne!(ac, aa);
    assert_ne!(ac, a);
}

#[test]
fn scoring_similarity() {
    let sm = ScoringMatrix::default_matrix();
    assert_eq!(sm.score(b"L", b"I"), 5);
    assert_eq!(sm.score(b"I", b"L"), 5);
    assert_eq!(sm.score(b"N", b"GG"), 5);
    assert_eq!(sm.score(b"GG", b"N"), 5);
}

#[test]
fn scoring_non_identity() {
    let sm = ScoringMatrix::default_matrix();
    assert_eq!(sm.score(b"AA", b"CC"), 0);
    assert_eq!(sm.score(b"Q", b"GG"), 0);
    assert_eq!(sm.score(b"QA", b"AVA"), 0);
    assert_eq!(sm.score(b"Q", b"AVA"), 0);
}

#[test]
fn scoring_switched() {
    let sm = ScoringMatrix::default_matrix();
    assert_eq!(sm.score(b"AC", b"CA"), 4);
    assert_eq!(sm.score(b"QA", b"AQ"), 4);
    assert_eq!(sm.score(b"AAV", b"AVA"), 6);
    assert_eq!(sm.score(b"VAA", b"AAV"), 6);
}

// ---- TemplateTest.cs -----------------------------------------------------------------------

#[test]
fn template_consensus() {
    let sc = Arc::new(ScoringMatrix::default_matrix());
    let meta = read("WGGWNWJLIJLI");
    let parent = Segment::from_reads(
        std::slice::from_ref(&meta),
        sc.clone(),
        "test_seg",
        0.0,
        0,
        false,
        ScoringParameter::Absolute,
    );
    let mut t = Template::new(
        "test",
        meta.seq().to_vec(),
        meta.clone(),
        parent.parent_info(),
        false,
        TemplateLocation {
            segment_index: 0,
            template_index: 0,
        },
        None,
    );
    for r in [
        "WNWGGWJJJJII",
        "WNWGGWJJJJIL",
        "WNWGGWJJJLIL",
        "WNWGGWJJJILL",
    ] {
        t.add_match(
            Alignment::new(meta.clone(), read(r), &sc, AlignmentType::ReadAlign, 0),
            false,
        );
    }
    assert_eq!(
        String::from_utf8(t.consensus_flat()).unwrap(),
        "WNWGGWJJJJIL"
    );
}

// ---- EnfoceUniqueTest.cs -------------------------------------------------------------------

#[test]
fn enforce_unique_overlaps() {
    let parts = vec![(5, 10), (20, 40)];
    assert!(!fits((0, 5), &parts));
    assert!(!fits((10, 20), &parts));
    assert!(!fits((11, 19), &parts));
    assert!(!fits((40, 41), &parts));
    assert!(fits((5, 10), &parts));
    assert!(fits((20, 40), &parts));
    assert!(fits((22, 24), &parts));
    assert!(fits((38, 40), &parts));
}

// ---- CombinationsTest.cs -------------------------------------------------------------------

fn strs(v: Vec<Vec<char>>) -> Vec<String> {
    v.into_iter().map(|s| s.into_iter().collect()).collect()
}

#[test]
fn combinations_2_and_3() {
    let data = vec!['A', 'B', 'C'];
    assert_eq!(
        strs(combinations(&data, 2)),
        vec!["AA", "AB", "AC", "BA", "BB", "BC", "CA", "CB", "CC"]
    );
    let c3 = strs(combinations(&data, 3));
    assert_eq!(&c3[..2], &["AAA", "AAB"]);
}

#[test]
fn variations_and_permutations() {
    let data = vec!['A', 'B', 'C'];
    let v1: Vec<String> = variations_pairs(&data)
        .into_iter()
        .map(|(a, b)| format!("{}{}", a, b))
        .collect();
    assert_eq!(v1, vec!["AB", "AC", "BA", "BC", "CA", "CB"]);
    assert_eq!(
        strs(variations(&data, 2)),
        vec!["AA", "AB", "AC", "BA", "BB", "BC", "CA", "CB", "CC"]
    );
    assert_eq!(&strs(variations(&data, 3))[..3], &["AAA", "AAB", "AAC"]);
    assert_eq!(
        strs(permutations(&data)),
        vec!["ABC", "ACB", "BAC", "BCA", "CAB", "CBA"]
    );
}

// ---- AmbiguityTreeTest.cs ------------------------------------------------------------------

#[test]
fn ambiguity_simple_path() {
    let root = new_node(b'A');
    add_path(&root, b"AABB", 1.0, true);
    add_path(&root, b"ABBB", 2.0, true);
    assert_eq!(topology(&root), "1-2-2-2");
    simplify(&root);
    assert_eq!(topology(&root), "1-2-2-1");
}

#[test]
fn ambiguity_join_with_multiple() {
    let root = new_node(b'A');
    add_path(&root, b"AAA", 1.0, true);
    add_path(&root, b"BAA", 1.0, true);
    add_path(&root, b"CAA", 1.0, true);
    assert_eq!(topology(&root), "3-3-3");
    simplify(&root);
    assert_eq!(topology(&root), "3-3-1");
}

#[test]
fn ambiguity_join_with_complex_path() {
    let root = new_node(b'A');
    add_path(&root, b"AAAA", 1.0, true);
    add_path(&root, b"BBAA", 1.0, true);
    add_path(&root, b"CAAA", 1.0, true);
    add_path(&root, b"BA", 1.0, true);
    add_path(&root, b"B", 1.0, true);
    assert_eq!(topology(&root), "3-4-3-3");
    simplify(&root);
    assert_eq!(topology(&root), "3-4-2-1");
}

#[test]
fn ambiguity_join_with_complex_path_with_preamble() {
    let root = new_node(b'A');
    add_path(&root, b"ABCAAAA", 1.0, true);
    add_path(&root, b"BCABBAA", 1.0, true);
    add_path(&root, b"CABCAAA", 1.0, true);
    assert_eq!(topology(&root), "3-3-3-3-3-3-3");
    simplify(&root);
    assert_eq!(topology(&root), "3-3-3-3-3-2-1");
}

// ---- ProFormaTest.cs -----------------------------------------------------------------------

#[test]
fn proforma_proper_correction() {
    let cases = [
        ("AAA", "AAA"),
        ("A[+12]AA", "A[+12]AA"),
        ("A(+12)AA", "A[+12]AA"),
        ("A+12AA", "A[+12]AA"),
        ("A12AA", "A[12]AA"),
        ("[+12]AA", "[+12]-AA"),
        ("(+12)AA", "[+12]-AA"),
        ("+12AA", "[+12]-AA"),
        ("12AA", "[12]-AA"),
        ("AAA[+12]", "AAA[+12]"),
        ("AAA(+12)", "AAA[+12]"),
        ("AAA+12", "AAA[+12]"),
        ("AAA12", "AAA[12]"),
        ("AA(Oxidation (M))A", "AA[Oxidation (M)]A"),
        ("AA-12A", "AA[-12]A"),
        ("AA-12.123A", "AA[-12.123]A"),
        ("-12.1AA", "[-12.1]-AA"),
        ("_AAA_", "AAA"),
        ("_AA(Oxidation_W)A_", "AA[Oxidation_W]A"),
    ];
    for (a, b) in cases {
        assert_eq!(from_sloppy_pro_forma(a).unwrap().0, b, "Original: {}", a);
    }
}

// ---- NameFilterTest.cs ---------------------------------------------------------------------

#[test]
fn name_filter_preserves_normal_name() {
    for name in [
        "abcd",
        "dfgh",
        "yuop",
        "lkjs",
        "a",
        "t",
        "abcdefghijklmnopqrstuvwxyz",
        "ABCDEFGHIJKLMNOPQRSTUVWXYZ",
        "0123456789",
        "~",
        "@",
        "#",
        "$",
        "€",
        "^",
        "&",
        "(",
        ")",
        "-",
        "_",
        "=",
        "+",
        "[",
        "]",
        "{",
        "}",
        ";",
        "'",
        ",",
        "`",
    ] {
        let mut f = NameFilter::new();
        assert_eq!(f.escape_identifier(name), (name.to_string(), 1));
    }
}

#[test]
fn name_filter_handles_duplicates() {
    let mut f = NameFilter::new();
    for (name, count) in [
        ("abcd", 1),
        ("hello", 1),
        ("abcd", 2),
        ("world", 1),
        ("abcd", 3),
    ] {
        assert_eq!(f.escape_identifier(name).1, count);
    }
}

#[test]
fn name_filter_makes_safe_name() {
    for (name, safe) in [
        ("F3:8900.67", "F3_8900_67"),
        ("F3*8900%67", "F3_8900_67"),
        ("F3?8900\"67!", "F3_8900_67_"),
    ] {
        assert_eq!(NameFilter::new().escape_identifier(name).0, safe);
    }
}

// ---- ParseMzTab.SubString.Split (behaviour of the C# lexer) ---------------------------------

#[test]
fn mztab_split_matches_csharp() {
    use stitch::open_reads::mztab_split;
    assert_eq!(
        mztab_split("PSM\t1\tABC", '\t', -1),
        vec!["PSM", "1", "ABC"]
    );
    assert_eq!(
        mztab_split("MTD\tms_run[1]-location\tfile:///a/b.mgf\textra", '\t', 3),
        vec!["MTD", "ms_run[1]-location", "file:///a/b.mgf\textr"]
    );
    // leading whitespace skipped, inner whitespace shortens the field (C# Substring(start, non-ws count))
    assert_eq!(mztab_split("  a b,c", ',', -1), vec!["a ", "c"]);
    assert_eq!(mztab_split("0.9,0.8", ',', -1), vec!["0.9", "0.8"]);
}

// ---- System.Random(42) (used for the phylogenetic tree outgroup) -----------------------------

#[test]
fn dotnet_random_seed_42() {
    let mut r = stitch::helper::DotnetRandom::new(42);
    let got: Vec<i32> = (0..20).map(|_| r.next(24)).collect();
    // Printed by .NET 8: new Random(42).Next(24) x 20
    assert_eq!(
        got,
        vec![16, 3, 3, 12, 4, 6, 17, 12, 4, 18, 5, 6, 12, 7, 9, 6, 12, 0, 19, 13]
    );
}
