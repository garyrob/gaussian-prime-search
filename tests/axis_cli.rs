use rusqlite::Connection;
use serde_json::Value;
use std::{fs, path::Path, process::Command, time::SystemTime};

fn invoke(db: &Path, args: &[&str]) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_gauss-hunt"))
        .args(args)
        .arg("--db")
        .arg(db)
        .output()
        .unwrap()
}
fn records(db: &Path, args: &[&str]) -> Vec<Value> {
    let out = invoke(db, args);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    String::from_utf8(out.stdout)
        .unwrap()
        .lines()
        .map(|line| serde_json::from_str(line).unwrap())
        .collect()
}
fn config(db: &Path) -> String {
    Connection::open(db)
        .unwrap()
        .query_row("SELECT config FROM run", [], |r| r.get(0))
        .unwrap()
}

#[test]
fn both_axial_windows_and_orientations_report_exact_sizes() {
    let t = SystemTime::now()
        .duration_since(SystemTime::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let folder = std::env::temp_dir().join(format!("gauss-axis-cli-{}-{t}", std::process::id()));
    fs::create_dir(&folder).unwrap();
    for (mode, larger) in [
        ("axis", 5),
        ("axis-mirror", 7),
        ("axis-wide", 7),
        ("axis-wide-mirror", 5),
    ] {
        let db = folder.join(format!("{mode}.db"));
        let announcements = records(
            &db,
            &[
                "search",
                "--mode",
                mode,
                "--target",
                "3",
                "--threads",
                "1",
                "--blocks",
                "1",
                "--block-size",
                "1",
            ],
        );
        assert!(!announcements.is_empty());
        assert!(announcements
            .iter()
            .all(|r| r.get("connected_bird_sites").is_none()));
        assert_eq!(config(&db), format!("v1/{mode}/3/257/29/1"));
        let all = records(&db, &["results"]);
        assert!(all.iter().all(|r| {
            r.get("connected_bird_sites").is_none()
                && r["size"].as_u64().unwrap() as usize == r["members"].as_array().unwrap().len()
        }));
        assert!(all.iter().any(|r| r["size"] == 3));
        assert!(all.iter().any(|r| r["size"] == larger));
        let wanted: Vec<_> = all
            .iter()
            .filter(|r| r["size"] == larger)
            .cloned()
            .collect();
        assert_eq!(
            records(&db, &["results", "--size", &larger.to_string()]),
            wanted
        );
        assert!(records(&db, &["results", "--size", "48"]).is_empty());
        assert!(!invoke(&db, &["results", "--size", "0"]).status.success());
    }
    let high = folder.join("high.db");
    records(
        &high,
        &[
            "search",
            "--mode",
            "axis-wide",
            "--target",
            "23",
            "--blocks",
            "0",
            "--block-size",
            "1",
        ],
    );
    assert_eq!(config(&high), "v1/axis-wide/23/5003/53/1");
    fs::remove_dir_all(folder).unwrap();
}
