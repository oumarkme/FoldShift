// On Windows the app is a GUI program: no console window opens.
#![cfg_attr(windows, windows_subsystem = "windows")]
//! FoldShift app: a local server (127.0.0.1 only) for the page, which opens in the computer's browser. The app
//! quits when the page is closed (no sign of life for 2 minutes, or a goodbye), never during a comparison.
//! Options: `--no-browser` (print the address only), `--port N` (default: a free port), `--version`.

use psplot_service::{data_home, handle, remove_session, Request, State, VERSION};
use std::sync::atomic::{AtomicBool, AtomicU64, Ordering};
use std::sync::Arc;
use std::time::{Duration, Instant};
use tiny_http::{Header, Response, Server};

/// Signs of life from the page, in ms since the start (`bye`: when a goodbye takes effect, 0 = none).
struct Life {
    start: Instant,
    seen: AtomicBool,
    ping: AtomicU64,
    bye: AtomicU64,
}

impl Life {
    fn now(&self) -> u64 {
        self.start.elapsed().as_millis() as u64
    }
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.iter().any(|a| a == "--version") {
        println!("FoldShift {VERSION}");
        return;
    }
    let port: u16 = args
        .iter()
        .position(|a| a == "--port")
        .and_then(|i| args.get(i + 1))
        .and_then(|p| p.parse().ok())
        .unwrap_or(0);
    let server = Arc::new(Server::http(("127.0.0.1", port)).unwrap_or_else(|e| {
        eprintln!("Cannot start the local server: {e}");
        std::process::exit(1);
    }));
    let port = server.server_addr().to_ip().map_or(port, |a| a.port());
    let url = format!("http://127.0.0.1:{port}/");
    let st = Arc::new(State::new(&data_home()));
    let life = Arc::new(Life {
        start: Instant::now(),
        seen: AtomicBool::new(false),
        ping: AtomicU64::new(0),
        bye: AtomicU64::new(0),
    });
    println!("FoldShift {VERSION} is running at {url}\nClose the browser tab to quit.");
    for _ in 0..4 {
        let (srv, st, life) = (Arc::clone(&server), Arc::clone(&st), Arc::clone(&life));
        std::thread::spawn(move || {
            while let Ok(rq) = srv.recv() {
                let (st, life) = (Arc::clone(&st), Arc::clone(&life));
                std::thread::spawn(move || answer(&st, &life, port, rq));
            }
        });
    }
    // tiny_http 0.12 can leave a new connection unanswered while another stays open; a connection twice a second
    // makes a free thread take it
    std::thread::spawn(move || loop {
        std::thread::sleep(Duration::from_millis(500));
        let _ = std::net::TcpStream::connect_timeout(
            &([127, 0, 0, 1], port).into(),
            Duration::from_secs(1),
        );
    });
    if !args.iter().any(|a| a == "--no-browser") && open::that_detached(&url).is_err() {
        println!("Open this address in a web browser: {url}");
    }
    // quit when the page has gone: a goodbye 5 s ago, no page within 1 minute, or no sign of life for 2 minutes
    loop {
        std::thread::sleep(Duration::from_millis(500));
        if st.busy() > 0 {
            continue;
        }
        let (now, bye) = (life.now(), life.bye.load(Ordering::SeqCst));
        let seen = life.seen.load(Ordering::SeqCst);
        if (bye > 0 && now > bye)
            || (!seen && now > 60_000)
            || (seen && now - life.ping.load(Ordering::SeqCst) > 120_000)
        {
            break;
        }
    }
    remove_session(&st);
}

fn answer(st: &Arc<State>, life: &Life, port: u16, mut rq: tiny_http::Request) {
    let header = |rq: &tiny_http::Request, n: &str| {
        rq.headers()
            .iter()
            .find(|h| h.field.as_str().as_str().eq_ignore_ascii_case(n))
            .map(|h| h.value.to_string())
    };
    // only this app's own page may use it, not another site open in the browser
    let own = format!("127.0.0.1:{port}");
    let foreign = header(&rq, "Origin").is_some_and(|o| o != format!("http://{own}"));
    if header(&rq, "Host").as_deref() != Some(own.as_str()) || foreign {
        let _ = rq.respond(Response::from_string("Forbidden").with_status_code(403));
        return;
    }
    let full = rq.url().to_string();
    let (path, query) = full.split_once('?').unwrap_or((full.as_str(), ""));
    match path {
        "/api/ping" => {
            life.ping.store(life.now(), Ordering::SeqCst);
            life.bye.store(0, Ordering::SeqCst);
            life.seen.store(true, Ordering::SeqCst);
            let _ = rq.respond(Response::empty(204));
            return;
        }
        "/api/bye" => {
            // a reload sends a goodbye and then a ping: wait 5 s before taking it
            life.bye.store(life.now() + 5000, Ordering::SeqCst);
            let _ = rq.respond(Response::empty(204));
            return;
        }
        _ => {}
    }
    let mut body = Vec::new();
    let _ = rq.as_reader().read_to_end(&mut body);
    let r = handle(
        st,
        Request {
            method: rq.method().as_str().to_uppercase(),
            path: path.to_string(),
            query: query.to_string(),
            content_type: header(&rq, "Content-Type").unwrap_or_default(),
            body,
        },
    );
    let mut resp = Response::from_data(r.body)
        .with_status_code(r.status)
        .with_header(Header::from_bytes("Content-Type", r.content_type).unwrap())
        .with_header(Header::from_bytes("Cache-Control", "no-store").unwrap());
    if let Some(name) = r.filename {
        let v = format!("attachment; filename=\"{name}\"");
        resp = resp.with_header(Header::from_bytes("Content-Disposition", v).unwrap());
    }
    let _ = rq.respond(resp);
}
