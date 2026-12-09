//! The page's requests through `handle`, as the desktop app sends them.

use psplot_service::{handle, save_request, sequences, Request, State};
use serde_json::{json, Value};
use std::path::PathBuf;
use std::sync::Arc;

fn home(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("psplot_service_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    d
}

fn get(st: &Arc<State>, url: &str) -> psplot_service::Response {
    let (path, query) = url.split_once('?').unwrap_or((url, ""));
    handle(
        st,
        Request {
            method: "GET".into(),
            path: path.into(),
            query: query.into(),
            content_type: String::new(),
            body: Vec::new(),
        },
    )
}

#[test]
fn page_routes_and_unsafe_paths() {
    let h = home("routes");
    let st = Arc::new(State::new(&h));
    let page = get(&st, "/");
    assert_eq!(page.status, 200);
    assert!(String::from_utf8_lossy(&page.body).contains("goCmp"));
    let v: Value = serde_json::from_slice(&get(&st, "/api/version").body).unwrap();
    assert_eq!(v["version"], env!("CARGO_PKG_VERSION"));
    for bad in [
        "/runs/../secret",
        "/runs/0123456789/../x",
        "/runs/0123456789/a\\b",
        "/runs/0123456789/C:x",
        "/api/nothing",
    ] {
        assert_eq!(get(&st, bad).status, 404, "{bad}");
    }
    std::fs::remove_dir_all(&h).unwrap();
}

#[test]
fn example_run_then_save_its_figure() {
    let h = home("run");
    let st = Arc::new(State::new(&h));
    let body =
        b"--b\r\nContent-Disposition: form-data; name=\"example\"\r\n\r\n1\r\n--b--\r\n".to_vec();
    let r = handle(
        &st,
        Request {
            method: "POST".into(),
            path: "/api/compare".into(),
            query: String::new(),
            content_type: "multipart/form-data; boundary=b".into(),
            body,
        },
    );
    let id = serde_json::from_slice::<Value>(&r.body).unwrap()["job"]
        .as_str()
        .unwrap()
        .to_string();
    let mut s = Value::Null;
    for _ in 0..600 {
        s = serde_json::from_slice(&get(&st, &format!("/api/job/{id}")).body).unwrap();
        if s["status"] != "running" {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    assert_eq!(s["status"], "done", "{s}");
    assert_eq!(s["params"]["example"], "1");
    // a figure of the run is saved under its own name, with the bytes of the file
    let (name, data) = save_request(
        &st,
        json!({ "url": format!("runs/{id}/overlay.jpeg"), "name": "overlay.jpeg" })
            .to_string()
            .as_bytes(),
    )
    .unwrap();
    assert_eq!(name, "overlay.jpeg");
    assert_eq!(
        data,
        std::fs::read(st.runs.join(&id).join("overlay.jpeg")).unwrap()
    );
    // a view picture takes the name the service gives it
    let (name, data) = save_request(
        &st,
        json!({ "url": format!("api/view?job={id}&kind=distance&dl=1"), "name": "x.jpeg" })
            .to_string()
            .as_bytes(),
    )
    .unwrap();
    assert_eq!(name, "distance_map_this_view.jpeg");
    assert_eq!(&data[..2], &[0xff, 0xd8]);
    assert!(save_request(&st, br#"{"url":"runs/0123456789/none.jpeg"}"#).is_err());
    let (name, data) = save_request(&st, br#"{"name":"s.json","text":"{}"}"#).unwrap();
    assert_eq!(
        (name.as_str(), data.as_slice()),
        ("s.json", b"{}".as_slice())
    );
    std::fs::remove_dir_all(&h).unwrap();
}

#[test]
fn sequences_of_the_example_and_a_pasted_sequence() {
    let h = home("seq");
    let v = sequences(&h, &json!({ "example": true })).unwrap();
    assert_eq!(v["reference"].as_str().unwrap().len(), 462);
    assert_eq!(v["case"].as_str().unwrap().len(), 336);
    // pasted DNA: c.1 is the A of the first ATG; ATG GTG CTG TAA with c.4G>A gives Met-Met-Leu
    let e = sequences(
        &h,
        &json!({ "sequence": "ATGGTGCTGTAA", "variants": "c.4G>A" }),
    )
    .unwrap();
    assert_eq!(
        (e["reference"].as_str(), e["case"].as_str()),
        (Some("MVL"), Some("MML"))
    );
    let _ = std::fs::remove_dir_all(&h);
}
