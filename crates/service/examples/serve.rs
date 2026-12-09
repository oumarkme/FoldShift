//! Test server for page tests in a headless browser: serves the page and its actions over HTTP on 127.0.0.1.
//! Files the page saves are written to `PSPLOT_SAVE_DIR` (default: the current folder) without a dialog. The session
//! folder stays when the server is stopped; set `PSPLOT_HOME` to a scratch folder.
//! Usage: cargo run --release -p psplot_service --example serve -- [port]

use psplot_service::{data_home, handle, save_request, Request, State};
use std::sync::Arc;
use std::time::Duration;
use tiny_http::{Header, Response, Server};

fn main() {
    let port: u16 = std::env::args()
        .nth(1)
        .and_then(|p| p.parse().ok())
        .unwrap_or(8770);
    let st = Arc::new(State::new(&data_home()));
    let server = Arc::new(Server::http(("127.0.0.1", port)).expect("cannot listen"));
    let save_dir = std::env::var("PSPLOT_SAVE_DIR").unwrap_or_else(|_| ".".into());
    println!("http://127.0.0.1:{port}/");
    // tiny_http 0.12 can leave a new connection unanswered while another stays open; a connection twice a second
    // makes a free thread take it.
    std::thread::spawn(move || loop {
        std::thread::sleep(Duration::from_millis(500));
        let _ = std::net::TcpStream::connect_timeout(
            &([127, 0, 0, 1], port).into(),
            Duration::from_secs(1),
        );
    });
    for mut rq in server.incoming_requests() {
        let st = Arc::clone(&st);
        let save_dir = save_dir.clone();
        std::thread::spawn(move || {
            let full = rq.url().to_string();
            let (path, query) = full.split_once('?').unwrap_or((full.as_str(), ""));
            let ctype = rq
                .headers()
                .iter()
                .find(|h| h.field.equiv("Content-Type"))
                .map(|h| h.value.to_string())
                .unwrap_or_default();
            let mut body = Vec::new();
            let _ = rq.as_reader().read_to_end(&mut body);
            // only this server's own page may use it: no other site open in the browser
            let own = format!("127.0.0.1:{port}");
            let header = |n: &str| {
                rq.headers()
                    .iter()
                    .find(|h| h.field.as_str().as_str().eq_ignore_ascii_case(n))
                    .map(|h| h.value.to_string())
            };
            let foreign_origin = header("Origin").is_some_and(|o| o != format!("http://{own}"));
            if header("Host").as_deref() != Some(own.as_str()) || foreign_origin {
                let _ = rq.respond(Response::from_string("Forbidden").with_status_code(403));
                return;
            }
            if path == "/api/open" {
                let _ = rq.respond(Response::from_string("{}"));
                return;
            }
            if path == "/api/save" {
                let out = save_request(&st, &body).and_then(|(name, data)| {
                    // the file name only, so that nothing is written outside the folder
                    let name = std::path::Path::new(&name)
                        .file_name()
                        .ok_or("Bad file name.")?
                        .to_owned();
                    let p = std::path::Path::new(&save_dir).join(name);
                    std::fs::write(&p, data).map_err(|e| e.to_string())?;
                    Ok(p.display().to_string())
                });
                let v = match out {
                    Ok(p) => serde_json::json!({ "saved": p }),
                    Err(e) => serde_json::json!({ "error": e }),
                };
                let _ = rq.respond(Response::from_string(v.to_string()));
                return;
            }
            let r = handle(
                &st,
                Request {
                    method: rq.method().as_str().to_uppercase(),
                    path: path.to_string(),
                    query: query.to_string(),
                    content_type: ctype,
                    body,
                },
            );
            let resp = Response::from_data(r.body)
                .with_status_code(r.status)
                .with_header(Header::from_bytes("Content-Type", r.content_type).unwrap())
                .with_header(Header::from_bytes("Cache-Control", "no-store").unwrap());
            let _ = rq.respond(resp);
        });
    }
}
