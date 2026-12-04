//! Compares the Rust outputs with the C# golden outputs (`tests/golden/out/<set>.r1`).
//! Slow (runs all sets): `cargo test --release -- --ignored golden`

use std::path::PathBuf;

const SETS: [&str; 10] = [
    "1028",
    "107",
    "218_2",
    "227",
    "2489",
    "2771",
    "3576",
    "3597",
    "3634",
    "monoclonal",
];
const FILES: [&str; 4] = ["tm.fasta", "tm.csv", "rec.fasta", "rec.csv"];

#[test]
#[ignore]
fn golden_all_sets() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../tests/golden");
    let out_root = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("golden");
    let mut failures = Vec::new();
    for set in SETS {
        let reference = golden.join("out").join(format!("{}.r1", set));
        if !reference.exists() {
            panic!("missing golden output {}", reference.display());
        }
        let out = out_root.join(set);
        stitch::run_batchfile(
            &golden.join("batch").join(format!("{}.txt", set)),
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
