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

/// Core sets in `tests/golden/batch`, plus any local extra sets in `tests/golden/batch_casanovo` (not in git).
fn sets(golden: &std::path::Path) -> Vec<(String, String)> {
    let mut out: Vec<(String, String)> = SETS
        .iter()
        .map(|s| ("batch".to_string(), s.to_string()))
        .collect();
    if let Ok(rd) = std::fs::read_dir(golden.join("batch_casanovo")) {
        let mut extra: Vec<String> = rd
            .flatten()
            .filter_map(|e| {
                e.path()
                    .file_stem()
                    .and_then(|s| e.path().is_file().then(|| s.to_string_lossy().to_string()))
            })
            .collect();
        extra.sort();
        out.extend(extra.into_iter().map(|s| ("batch_casanovo".to_string(), s)));
    }
    out
}
const FILES: [&str; 4] = ["tm.fasta", "tm.csv", "rec.fasta", "rec.csv"];

#[test]
#[ignore]
fn golden_all_sets() {
    let golden = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../tests/golden");
    let out_root = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join("golden");
    let mut failures = Vec::new();
    for (dir, set) in sets(&golden) {
        let (dir, set) = (dir.as_str(), set.as_str());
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
