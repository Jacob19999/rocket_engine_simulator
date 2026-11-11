//! Result store round trips (spec 08 §2).

use std::path::PathBuf;

use res_io::{ArrayReader, ArrayWriter, Dtype, ResultReader, ResultWriter};
use serde_json::json;

/// A fresh scratch directory under the target dir (removed first if it exists).
fn scratch(name: &str) -> PathBuf {
    let dir = PathBuf::from(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = std::fs::remove_dir_all(&dir);
    std::fs::create_dir_all(&dir).unwrap();
    dir
}

/// Deterministic pseudo-random values (xorshift), including awkward ones.
fn values(n: usize, seed: u64) -> Vec<f64> {
    let mut s = seed.wrapping_mul(0x9E37_79B9_7F4A_7C15) | 1;
    (0..n)
        .map(|k| {
            s ^= s << 13;
            s ^= s >> 7;
            s ^= s << 17;
            match k % 97 {
                0 => 0.0,
                1 => -0.0,
                2 => f64::MIN_POSITIVE,
                3 => 1.0e300,
                _ => (s >> 11) as f64 / (1u64 << 53) as f64 * 2.0e6 - 1.0e6,
            }
        })
        .collect()
}

#[test]
fn f64_series_round_trips_bitwise() {
    let dir = scratch("arr_f64");
    let data = values(1000, 1);
    let mut w = ArrayWriter::create(&dir.join("sig"), Dtype::F64, &[], 64, "Pa").unwrap();
    for &v in &data {
        w.append(&[v]).unwrap();
    }
    let meta = w.finish().unwrap();
    assert_eq!(meta.shape, [1000]);
    assert_eq!(meta.chunks.len(), 16); // 15 full chunks of 64 + one of 40
    assert_eq!(meta.chunks.last().unwrap().frames, 40);
    let r = ArrayReader::open(&dir.join("sig")).unwrap();
    let back = r.read_all().unwrap();
    assert_eq!(back.len(), data.len());
    assert!(
        back.iter()
            .zip(&data)
            .all(|(a, b)| a.to_bits() == b.to_bits()),
        "f64 series must round-trip bitwise"
    );
    assert_eq!(r.meta.units, "Pa");
    assert_eq!(r.meta.max, Some(1.0e300));
    // random access across chunk boundaries
    for (start, count) in [(0, 1), (63, 2), (64, 64), (100, 500), (999, 1), (1000, 0)] {
        let part = r.read_frames(start, count).unwrap();
        assert!(part
            .iter()
            .zip(&data[start..start + count])
            .all(|(a, b)| a.to_bits() == b.to_bits()));
    }
    assert!(r.read_frames(990, 11).is_err());
}

#[test]
fn f32_fields_round_trip_to_f32_precision() {
    let dir = scratch("arr_f32");
    let (n_frames, n_cells) = (150, 37);
    let data = values(n_frames * n_cells, 2);
    let mut w = ArrayWriter::create(&dir.join("p"), Dtype::F32, &[n_cells], 64, "Pa").unwrap();
    for f in data.chunks(n_cells) {
        w.append(f).unwrap();
    }
    assert!(
        w.append(&[1.0, 2.0]).is_err(),
        "wrong frame size must be rejected"
    );
    w.finish().unwrap();
    let r = ArrayReader::open(&dir.join("p")).unwrap();
    assert_eq!(r.meta.shape, [n_frames, n_cells]);
    assert_eq!(r.meta.dtype, Dtype::F32);
    let back = r.read_all().unwrap();
    assert!(back
        .iter()
        .zip(&data)
        .all(|(a, b)| *a == (*b as f32) as f64));
    let frame = r.read_frames(77, 1).unwrap();
    assert_eq!(frame.len(), n_cells);
    assert_eq!(frame[5], data[77 * n_cells + 5] as f32 as f64);
}

#[test]
fn partial_data_is_readable_while_running() {
    let dir = scratch("arr_live");
    let mut w = ArrayWriter::create(&dir.join("s"), Dtype::F64, &[], 64, "").unwrap();
    for k in 0..100 {
        w.append(&[k as f64]).unwrap();
    }
    // one full chunk is on disk without any explicit flush
    assert_eq!(
        ArrayReader::open(&dir.join("s"))
            .unwrap()
            .read_all()
            .unwrap()
            .len(),
        64
    );
    w.flush().unwrap();
    assert_eq!(
        ArrayReader::open(&dir.join("s"))
            .unwrap()
            .read_all()
            .unwrap()
            .len(),
        100
    );
    w.append(&[100.0]).unwrap();
    let meta = w.finish().unwrap();
    assert_eq!(
        meta.chunks.iter().map(|c| c.frames).collect::<Vec<_>>(),
        [64, 36, 1]
    );
    assert_eq!(
        ArrayReader::open(&dir.join("s"))
            .unwrap()
            .read_all()
            .unwrap()[100],
        100.0
    );
}

fn write_run(dir: &std::path::Path) {
    let engine = json!({ "schema": "res.engine/1", "name": "t" });
    let mut w = ResultWriter::create(dir, "t", engine, json!({ "t_end": 1.0 })).unwrap();
    w.manifest_mut()
        .solver_versions
        .insert("res-test".into(), "0.0.0".into());
    w.manifest_mut()
        .table_hashes
        .insert("O2".into(), "abc".into());
    let mut series = w
        .series_group("main", &[("pipe.a.p", "Pa"), ("pipe.a.mdot", "kg/s")], 64)
        .unwrap();
    let x: Vec<f64> = (0..20).map(|i| (i as f64 + 0.5) * 0.05).collect();
    let mut field = w.field1d("pipe", &x, &[("p", "Pa"), ("u", "m/s")]).unwrap();
    for k in 0..200 {
        let t = k as f64 * 0.005;
        series
            .append(t, &[1.0e6 + 1.0e5 * (10.0 * t).sin(), 2.0 * t])
            .unwrap();
        if k % 4 == 0 {
            let p: Vec<f64> = x.iter().map(|&xi| 1.0e6 - 1.0e5 * xi * t).collect();
            let u: Vec<f64> = x.iter().map(|&xi| 3.0 * xi + t).collect();
            field.append(t, &[&p, &u]).unwrap();
        }
    }
    w.event(0.25, "controller", "sequencer", "state: ignition")
        .unwrap();
    series.finish().unwrap();
    field.finish().unwrap();
    w.finish("complete", 0.01).unwrap();
}

#[test]
fn run_directory_round_trip() {
    let dir = scratch("run_rt");
    write_run(&dir);
    for f in [
        "manifest.json",
        "events.json",
        "series/main/time.bin",
        "series/main/pipe.a.p.json",
        "fields1d/pipe/x.bin",
        "fields1d/pipe/u.json",
    ] {
        assert!(dir.join(f).exists(), "missing {f}");
    }
    let r = ResultReader::open(&dir).unwrap();
    assert_eq!(r.manifest.status, "complete");
    assert_eq!(r.manifest.schema, "res.result/1");
    assert_eq!(r.manifest.engine["name"], "t");
    assert_eq!(r.manifest.table_hashes["O2"], "abc");
    assert!(r.manifest.created_utc.ends_with('Z') && r.manifest.created_utc.len() == 20);
    let (t, p) = r.series("main", "pipe.a.p").unwrap();
    assert_eq!(t.len(), 200);
    assert_eq!(t[199], 199.0 * 0.005);
    assert_eq!(p[10], 1.0e6 + 1.0e5 * (10.0_f64 * 0.05).sin());
    let g = &r.manifest.fields1d["pipe"];
    assert_eq!(g.n_cells, 20);
    assert_eq!(r.array(&g.time).unwrap().meta.shape, [50]);
    assert_eq!(r.array(&g.x).unwrap().read_all().unwrap()[3], 3.5 * 0.05);
    let u = r.field1d_frame("pipe", "u", 49).unwrap();
    assert_eq!(u[19], ((3.0 * 19.5 * 0.05 + 196.0 * 0.005) as f32) as f64);
    let events = r.events().unwrap();
    assert_eq!(events.len(), 1);
    assert_eq!(events[0].message, "state: ignition");
    assert!(r.series("main", "nope").is_err());
    assert!(r.field1d_frame("nope", "p", 0).is_err());
}

/// PLAN §5 rule 7: same inputs give bitwise-identical array data.
#[test]
fn array_files_are_deterministic() {
    let (a, b) = (scratch("run_det_a"), scratch("run_det_b"));
    write_run(&a);
    write_run(&b);
    for f in [
        "series/main/time.bin",
        "series/main/pipe.a.p.bin",
        "series/main/pipe.a.p.json",
        "fields1d/pipe/p.bin",
        "fields1d/pipe/u.json",
        "events.json",
    ] {
        assert_eq!(
            std::fs::read(a.join(f)).unwrap(),
            std::fs::read(b.join(f)).unwrap(),
            "{f} differs between identical runs"
        );
    }
}

#[test]
fn rejects_unsafe_names() {
    let dir = scratch("run_names");
    let mut w = ResultWriter::create(&dir, "t", json!({}), json!({})).unwrap();
    assert!(w.series_group("../escape", &[], 64).is_err());
    assert!(w.series_group("ok", &[("a/b", "")], 64).is_err());
    assert!(w.field1d("pipe 1", &[0.0], &[]).is_err());
}
