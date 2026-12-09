// The two searches must commit the same progress and certified results, even
// when one run resumes with a different worker count.
use rusqlite::Connection;
use std::{fs, path::Path, process::Command, time::SystemTime};

fn invoke(db: &Path, extra: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_gauss-hunt"))
        .args([
            "search",
            "--target",
            "4",
            "--wheel",
            "5",
            "--sieve",
            "97",
            "--block-size",
            "16",
            "--db",
        ])
        .arg(db)
        .args(extra)
        .output()
        .unwrap()
}

fn saved(db: &Path) -> (Vec<i64>, Vec<String>) {
    let con = Connection::open(db).unwrap();
    let counters = con
        .query_row(
            "SELECT next_block,placements,survivors,prime_tests FROM run",
            [],
            |row| (0..4).map(|i| row.get(i)).collect(),
        )
        .unwrap();
    let mut stmt = con
        .prepare("SELECT record FROM results ORDER BY x,y")
        .unwrap();
    let results = stmt
        .query_map([], |r| r.get(0))
        .unwrap()
        .collect::<Result<_, _>>()
        .unwrap();
    (counters, results)
}
#[test]
fn resumed_search_matches_one_run() {
    let id = SystemTime::now()
        .duration_since(SystemTime::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!("gauss-test-{}-{id}", std::process::id()));
    fs::create_dir(&dir).unwrap();
    let whole = dir.join("whole.db");
    let resumed = dir.join("resumed.db");
    assert!(invoke(&whole, &["--blocks", "3", "--threads", "2"])
        .status
        .success());
    assert!(invoke(&resumed, &["--blocks", "1", "--threads", "1"])
        .status
        .success());
    assert!(invoke(&resumed, &["--blocks", "2", "--threads", "3"])
        .status
        .success());
    let all = saved(&whole);
    assert_eq!(all.0[0..2], [3, 48]);
    assert!(!all.1.is_empty());
    assert_eq!(all, saved(&resumed));
    assert!(!invoke(&resumed, &["--blocks", "1", "--start-block", "9"])
        .status
        .success());
    fs::remove_dir_all(dir).unwrap();
}
