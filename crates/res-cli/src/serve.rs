//! `res serve` — local HTTP API for the app (spec 08 §3). Binds 127.0.0.1 only.
//!
//! ```text
//! GET  /api/health
//! GET  /api/schema                         component registry
//! GET  /api/engines                        engine.json files under <root>/cases/engines
//! GET  /api/engine?path=<rel>              engine graph + validation report
//! GET  /api/runs                           result stores under <root>/runs
//! GET  /api/runs/<id>/manifest
//! GET  /api/runs/<id>/events
//! GET  /api/runs/<id>/file/<rel>           array sidecar (.json) or data (.bin)
//! GET  /api/jobs                           launched jobs and their progress
//! POST /api/jobs   {"engine": "<rel>", "t_end": 3.0, "dummy": false}   L1 run (run.yaml next to the engine), or synthetic with "dummy": true
//! GET  /…                                  the built app from <root>/app/dist, if present
//! ```

use std::io::Read;
use std::path::{Component, Path, PathBuf};
use std::sync::{Arc, Mutex};

use res_core::validate::validate_with_controller;
use res_core::Engine;
use serde::Serialize;
use serde_json::{json, Value};
use tiny_http::{Header, Method, Request, Response, Server};

use crate::dummy::{write_dummy_run, RunConfig};

#[derive(Clone, Serialize)]
struct Job {
    id: usize,
    engine: String,
    run: String,
    /// `running`, `complete` or `failed`
    status: String,
    progress: f64,
    message: String,
}

type Jobs = Arc<Mutex<Vec<Job>>>;

struct Reply {
    status: u16,
    content_type: &'static str,
    body: Vec<u8>,
}

impl Reply {
    fn json(v: &Value) -> Self {
        Self {
            status: 200,
            content_type: "application/json",
            body: serde_json::to_vec(v).expect("serializable"),
        }
    }
    fn error(status: u16, msg: impl Into<String>) -> Self {
        Self {
            status,
            content_type: "application/json",
            body: serde_json::to_vec(&json!({ "error": msg.into() })).expect("serializable"),
        }
    }
    fn bytes(content_type: &'static str, body: Vec<u8>) -> Self {
        Self {
            status: 200,
            content_type,
            body,
        }
    }
}

/// Join a request-supplied relative path onto `root`, refusing anything that
/// could leave it (absolute paths, `..`, drive prefixes).
pub fn safe_join(root: &Path, rel: &str) -> Option<PathBuf> {
    if rel.is_empty() || rel.contains('\\') || rel.contains(':') {
        return None;
    }
    let mut out = root.to_path_buf();
    for part in Path::new(rel).components() {
        match part {
            Component::Normal(p) => out.push(p),
            _ => return None,
        }
    }
    Some(out)
}

fn percent_decode(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = Vec::with_capacity(b.len());
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%'
            && i + 2 < b.len()
            && b[i + 1].is_ascii_hexdigit()
            && b[i + 2].is_ascii_hexdigit()
        {
            if let Ok(v) = u8::from_str_radix(&s[i + 1..i + 3], 16) {
                out.push(v);
                i += 3;
                continue;
            }
        }
        out.push(if b[i] == b'+' { b' ' } else { b[i] });
        i += 1;
    }
    String::from_utf8_lossy(&out).into_owned()
}

fn query_param(query: &str, key: &str) -> Option<String> {
    query
        .split('&')
        .filter_map(|kv| kv.split_once('='))
        .find(|(k, _)| *k == key)
        .map(|(_, v)| percent_decode(v))
}

fn read_json(path: &Path) -> Result<Value, Reply> {
    let text = std::fs::read(path).map_err(|_| Reply::error(404, "not found"))?;
    serde_json::from_slice(&text)
        .map_err(|e| Reply::error(500, format!("invalid JSON on disk: {e}")))
}

fn list_engines(root: &Path) -> Value {
    let mut out = Vec::new();
    if let Ok(entries) = std::fs::read_dir(root.join("cases").join("engines")) {
        let mut dirs: Vec<_> = entries
            .filter_map(Result::ok)
            .map(|e| e.file_name().to_string_lossy().into_owned())
            .collect();
        dirs.sort();
        for d in dirs {
            let rel = format!("cases/engines/{d}/engine.json");
            if let Some(path) = safe_join(root, &rel) {
                if let Ok(engine) = Engine::load(&path) {
                    out.push(json!({ "path": rel, "name": engine.name, "n_components": engine.components.len() }));
                }
            }
        }
    }
    json!(out)
}

fn list_runs(root: &Path) -> Value {
    let mut out = Vec::new();
    if let Ok(entries) = std::fs::read_dir(root.join("runs")) {
        let mut dirs: Vec<_> = entries
            .filter_map(Result::ok)
            .map(|e| e.file_name().to_string_lossy().into_owned())
            .collect();
        dirs.sort();
        for id in dirs {
            if let Ok(m) = read_json(&root.join("runs").join(&id).join("manifest.json")) {
                out.push(json!({ "id": id, "name": m["name"], "status": m["status"], "synthetic": m["synthetic"], "created_utc": m["created_utc"] }));
            }
        }
    }
    json!(out)
}

fn launch_job(root: &Path, jobs: &Jobs, body: &Value) -> Reply {
    let Some(rel) = body.get("engine").and_then(Value::as_str) else {
        return Reply::error(
            400,
            "body must contain \"engine\": \"<path relative to the project root>\"",
        );
    };
    let dummy = body.get("dummy").and_then(Value::as_bool) == Some(true);
    let Some(path) = safe_join(root, rel) else {
        return Reply::error(400, "bad engine path");
    };
    let engine = match Engine::load_validated(&path) {
        Ok(e) => e,
        Err(e) => return Reply::error(422, e.to_string()),
    };
    let t_end = body
        .get("t_end")
        .and_then(Value::as_f64)
        .filter(|t| *t > 0.0 && *t <= 600.0);
    let mut cfg = RunConfig::default();
    let mut net_cfg = res_net1d::record::RunConfig::default();
    if !dummy {
        if let Some(msg) = res_net1d::build::unsupported(&engine) {
            return Reply::error(
                422,
                format!("{msg}; use \"dummy\": true for a synthetic placeholder result"),
            );
        }
        // run.yaml next to the engine, if any
        let run_yaml = path.with_file_name("run.yaml");
        if run_yaml.exists() {
            match res_net1d::record::RunConfig::load(&run_yaml) {
                Ok(c) => net_cfg = c,
                Err(e) => return Reply::error(422, e.to_string()),
            }
        }
    }
    if let Some(t) = t_end {
        cfg.t_end = t;
        net_cfg.t_end = t;
    }
    let tables = root.join("data").join("fluids");
    let dir = res_io::next_run_dir(&root.join("runs"));
    // reserve the directory now so two quick requests cannot pick the same name
    if let Err(e) = std::fs::create_dir_all(&dir) {
        return Reply::error(500, format!("cannot create {}: {e}", dir.display()));
    }
    let run = dir
        .file_name()
        .map(|n| n.to_string_lossy().into_owned())
        .unwrap_or_default();
    let id = {
        let mut list = jobs.lock().expect("jobs lock");
        let id = list.len() + 1;
        list.push(Job {
            id,
            engine: rel.to_string(),
            run: run.clone(),
            status: "running".into(),
            progress: 0.0,
            message: String::new(),
        });
        id
    };
    let jobs = Arc::clone(jobs);
    std::thread::spawn(move || {
        let update = |f: &dyn Fn(&mut Job)| {
            if let Some(job) = jobs
                .lock()
                .expect("jobs lock")
                .iter_mut()
                .find(|j| j.id == id)
            {
                f(job);
            }
        };
        let progress = |p: f64| update(&|j| j.progress = p);
        let result = if dummy {
            write_dummy_run(&engine, &cfg, &dir, &progress)
                .map(|_| ())
                .map_err(|e| e.to_string())
        } else {
            res_net1d::record::run_engine(&engine, &net_cfg, &tables, &dir, &progress)
                .map(|_| ())
                .map_err(|e| e.to_string())
        };
        match result {
            Ok(_) => update(&|j| {
                j.status = "complete".into();
                j.progress = 1.0;
            }),
            Err(msg) => update(&|j| {
                j.status = "failed".into();
                j.message.clone_from(&msg);
            }),
        }
    });
    Reply::json(&json!({ "job": id, "run": run }))
}

fn content_type(path: &Path) -> &'static str {
    match path.extension().and_then(|e| e.to_str()) {
        Some("html") => "text/html; charset=utf-8",
        Some("js") => "text/javascript; charset=utf-8",
        Some("css") => "text/css; charset=utf-8",
        Some("json") => "application/json",
        Some("svg") => "image/svg+xml",
        Some("png") => "image/png",
        Some("wasm") => "application/wasm",
        _ => "application/octet-stream",
    }
}

fn route(root: &Path, jobs: &Jobs, method: &Method, url: &str, body: &[u8]) -> Reply {
    let (path, query) = url.split_once('?').unwrap_or((url, ""));
    let segs: Vec<String> = path
        .trim_matches('/')
        .split('/')
        .map(percent_decode)
        .collect();
    let segs: Vec<&str> = segs.iter().map(String::as_str).collect();
    match (method, segs.as_slice()) {
        (Method::Get, ["api", "health"]) => {
            Reply::json(&json!({ "ok": true, "version": env!("CARGO_PKG_VERSION") }))
        }
        (Method::Get, ["api", "schema"]) => Reply::json(&res_core::registry::registry_json()),
        (Method::Get, ["api", "engines"]) => Reply::json(&list_engines(root)),
        (Method::Get, ["api", "engine"]) => {
            let Some(path) = query_param(query, "path").and_then(|rel| safe_join(root, &rel))
            else {
                return Reply::error(400, "missing or bad ?path=");
            };
            match Engine::load(&path) {
                Ok(engine) => {
                    let report = validate_with_controller(&engine, path.parent());
                    Reply::json(&json!({ "engine": engine, "report": report }))
                }
                Err(e) => Reply::error(404, e.to_string()),
            }
        }
        (Method::Get, ["api", "runs"]) => Reply::json(&list_runs(root)),
        (Method::Get, ["api", "runs", id, what @ ("manifest" | "events")]) => {
            match safe_join(&root.join("runs"), &format!("{id}/{what}.json")) {
                Some(p) => read_json(&p).map_or_else(|e| e, |v| Reply::json(&v)),
                None => Reply::error(400, "bad run id"),
            }
        }
        (Method::Get, ["api", "runs", id, "file", rest @ ..]) if !rest.is_empty() => {
            let rel = format!("{id}/{}", rest.join("/"));
            match safe_join(&root.join("runs"), &rel)
                .filter(|p| matches!(p.extension().and_then(|e| e.to_str()), Some("json" | "bin")))
            {
                Some(p) => match std::fs::read(&p) {
                    Ok(bytes) => Reply::bytes(content_type(&p), bytes),
                    Err(_) => Reply::error(404, "not found"),
                },
                None => Reply::error(400, "bad file path"),
            }
        }
        (Method::Get, ["api", "jobs"]) => Reply::json(&json!(*jobs.lock().expect("jobs lock"))),
        (Method::Post, ["api", "jobs"]) => match serde_json::from_slice::<Value>(body) {
            Ok(v) => launch_job(root, jobs, &v),
            Err(e) => Reply::error(400, format!("body is not JSON: {e}")),
        },
        (_, ["api", ..]) => Reply::error(404, "unknown API endpoint"),
        (Method::Get, _) => {
            // the built app; unknown paths fall back to index.html
            let dist = root.join("app").join("dist");
            let rel = if path == "/" {
                "index.html"
            } else {
                path.trim_start_matches('/')
            };
            let file = safe_join(&dist, rel)
                .filter(|p| p.is_file())
                .unwrap_or_else(|| dist.join("index.html"));
            match std::fs::read(&file) {
                Ok(bytes) => Reply::bytes(content_type(&file), bytes),
                Err(_) => Reply::error(
                    404,
                    "app is not built: run `npm run build` in app/ (or use `npm run dev`)",
                ),
            }
        }
        _ => Reply::error(405, "method not allowed"),
    }
}

/// Requests must address this server by a loopback name (DNS-rebinding guard),
/// and state-changing requests must be JSON (not sendable cross-origin without
/// a CORS preflight, which this server never answers).
fn allowed(request: &Request, port: u16) -> Result<(), Reply> {
    let header = |name: &str| {
        request
            .headers()
            .iter()
            .find(|h| h.field.as_str().as_str().eq_ignore_ascii_case(name))
            .map(|h| h.value.as_str().to_string())
    };
    let host = header("Host").unwrap_or_default();
    let ok_host = [format!("127.0.0.1:{port}"), format!("localhost:{port}"), "127.0.0.1".into(), "localhost".into()].contains(&host)
        // Vite dev proxy keeps its own host header
        || host.starts_with("localhost:") || host.starts_with("127.0.0.1:");
    if !ok_host {
        return Err(Reply::error(403, "bad Host header"));
    }
    if *request.method() != Method::Get
        && !header("Content-Type").is_some_and(|c| c.starts_with("application/json"))
    {
        return Err(Reply::error(415, "Content-Type must be application/json"));
    }
    Ok(())
}

pub fn serve(port: u16, root: &Path) -> crate::AnyResult<()> {
    let root = root
        .canonicalize()
        .map_err(|e| format!("{}: {e}", root.display()))?;
    let server = Server::http(("127.0.0.1", port))
        .map_err(|e| format!("cannot bind 127.0.0.1:{port}: {e}"))?;
    println!(
        "res serve: http://127.0.0.1:{port}  (project root {})",
        root.display()
    );
    let jobs: Jobs = Arc::new(Mutex::new(Vec::new()));
    for mut request in server.incoming_requests() {
        let reply = match allowed(&request, port) {
            Err(reply) => reply,
            Ok(()) => {
                let mut body = Vec::new();
                if *request.method() == Method::Post {
                    // job requests are tiny; cap what we are willing to read
                    let _ = request.as_reader().take(1 << 20).read_to_end(&mut body);
                }
                let (method, url) = (request.method().clone(), request.url().to_string());
                route(&root, &jobs, &method, &url, &body)
            }
        };
        let response = Response::from_data(reply.body)
            .with_status_code(reply.status)
            .with_header(
                Header::from_bytes(&b"Content-Type"[..], reply.content_type.as_bytes())
                    .expect("static header"),
            )
            .with_header(
                Header::from_bytes(&b"Cache-Control"[..], &b"no-store"[..]).expect("static header"),
            );
        let _ = request.respond(response);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn safe_join_refuses_escapes() {
        let root = Path::new("root");
        assert_eq!(
            safe_join(root, "runs/run_0001/manifest.json"),
            Some(root.join("runs").join("run_0001").join("manifest.json"))
        );
        for bad in [
            "",
            "../x",
            "a/../../x",
            "/etc/passwd",
            "C:/Windows",
            "a\\..\\b",
            "./x",
        ] {
            assert!(safe_join(root, bad).is_none(), "{bad:?} must be refused");
        }
    }

    #[test]
    fn query_and_percent_decoding() {
        assert_eq!(
            query_param("path=cases%2Fengines%2Fa%2Fengine.json&x=1", "path").as_deref(),
            Some("cases/engines/a/engine.json")
        );
        assert_eq!(query_param("a=1", "path"), None);
        assert_eq!(percent_decode("a%20b+c%2"), "a b c%2");
    }

    #[test]
    fn routes_without_a_server() {
        let root = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
        let jobs: Jobs = Arc::new(Mutex::new(Vec::new()));
        let get = |url: &str| route(&root, &jobs, &Method::Get, url, b"");
        assert_eq!(get("/api/health").status, 200);
        let engines: Value = serde_json::from_slice(&get("/api/engines").body).unwrap();
        assert!(engines
            .as_array()
            .unwrap()
            .iter()
            .any(|e| e["name"] == "pressure_fed_demo"));
        let reply = get("/api/engine?path=cases%2Fengines%2Fpressure_fed_demo%2Fengine.json");
        assert_eq!(reply.status, 200);
        let v: Value = serde_json::from_slice(&reply.body).unwrap();
        assert_eq!(v["engine"]["name"], "pressure_fed_demo");
        assert!(v["report"]["issues"]
            .as_array()
            .unwrap()
            .iter()
            .all(|i| i["severity"] != "error"));
        assert_eq!(get("/api/engine?path=..%2F..%2Fsecret").status, 400);
        assert_eq!(get("/api/runs/..%2F..%2Fx/manifest").status, 400);
        assert_eq!(
            get("/api/runs/run_0001/file/..%2F..%2FCargo.toml").status,
            400
        );
        assert_eq!(get("/api/runs/run_0001/file/manifest.exe").status, 400);
        assert_eq!(get("/api/nope").status, 404);
        // a real run of an engine with a combustion chamber is refused until Phase 2
        let reply = route(
            &root,
            &jobs,
            &Method::Post,
            "/api/jobs",
            br#"{"engine":"cases/engines/pressure_fed_demo/engine.json"}"#,
        );
        assert_eq!(reply.status, 422);
        assert!(String::from_utf8_lossy(&reply.body).contains("Phase 2"));
    }
}
