//! Compares the Rust outputs with the C# golden outputs (`tests/golden/out/<set>.r1`).
//! Slow (runs all sets): `cargo test --release -- --ignored golden`

use std::path::PathBuf;

const SETS: [(&str, &str); 14] = [
    ("batch", "1028"),
    ("batch", "107"),
    ("batch", "218_2"),
    ("batch", "227"),
    ("batch", "2489"),
    ("batch", "2771"),
    ("batch", "3576"),
    ("batch", "3597"),
    ("batch", "3634"),
    ("batch", "monoclonal"),
    // Casanovo (mzTab) sets made from local igpipe runs (absolute paths, skipped when absent)
    ("batch_casanovo", "cas_set4"),
    ("batch_casanovo", "cas_set3"),
    ("batch_casanovo", "cas_set2"),
    ("batch_casanovo", "cas_set1"),
];
const FILES: [&str; 4] = ["tm.fasta", "tm.csv", "rec.fasta", "rec.csv"];

#[test]
#[ignore]
fn golden_all_sets() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../tests/golden");
    let out_root = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("golden");
    let mut failures = Vec::new();
    for (dir, set) in SETS {
        let reference = golden.join("out").join(format!("{}.r1", set));
        if !reference.exists() {
            assert!(
                dir != "batch",
                "missing golden output {}",
                reference.display()
            );
            eprintln!("skipping {} (no golden output)", set);
            continue;
        }
        let out = out_root.join(set);
        stitch::run_batchfile(
            &golden.join(dir).join(format!("{}.txt", set)),
            None,
            Some(&out),
            true,
        )
        .unwrap();
        for f in FILES {
            let a = std::fs::read(out.join(f)).unwrap();
            let b = std::fs::read(reference.join(f)).unwrap();
            if a != b {
                failures.push(format!("{}/{}", set, f));
            }
        }
    }
    assert!(
        failures.is_empty(),
        "outputs differ from golden: {:?}",
        failures
    );
}
