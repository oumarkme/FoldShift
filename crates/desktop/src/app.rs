//! The window, the URL scheme that carries the page's requests, file saving, and quitting.

use psplot_service::{data_home, handle, remove_session, save_request, Request, State, VERSION};
use serde_json::{json, Value};
use std::path::PathBuf;
use std::sync::Arc;
use tauri::http::{self, header};
use tauri::webview::NewWindowResponse;
use tauri::{AppHandle, Manager, RunEvent, WebviewUrl, WebviewWindowBuilder, WindowEvent};
use tauri_plugin_dialog::{DialogExt, MessageDialogButtons, MessageDialogKind};

const SCHEME: &str = "foldshift";

/// Address of the page. WebView2 serves a custom scheme as `http://<scheme>.localhost`, WKWebView as
/// `<scheme>://localhost`.
fn start_url() -> tauri::Url {
    let u = if cfg!(windows) {
        format!("http://{SCHEME}.localhost/")
    } else {
        format!("{SCHEME}://localhost/")
    };
    u.parse().expect("valid start URL")
}

/// Open an http or https address in the computer's browser.
fn open_external(url: &str) {
    if url.starts_with("https://") || url.starts_with("http://") {
        let _ = open::that_detached(url);
    }
}

/// Without the WebView2 Runtime no window can be made: say so in a message box (the program has no console).
#[cfg(windows)]
fn check_webview() {
    if tauri::webview_version().is_err() {
        rfd::MessageDialog::new()
            .set_title("FoldShift")
            .set_level(rfd::MessageLevel::Error)
            .set_description(
                "FoldShift needs the Microsoft Edge WebView2 Runtime, which is missing on this computer.\n\n\
                 Install the \"Evergreen Bootstrapper\" from https://developer.microsoft.com/microsoft-edge/webview2/ \
                 (or ask your IT department), then start FoldShift again.",
            )
            .show();
        std::process::exit(1);
    }
}

pub fn run() {
    #[cfg(windows)]
    check_webview();
    let st = Arc::new(State::new(&data_home()));
    let test = selftest::Plan::from_env();
    let (st_scheme, test_scheme) = (Arc::clone(&st), test.clone());
    let app = tauri::Builder::default()
        .plugin(tauri_plugin_dialog::init())
        .register_asynchronous_uri_scheme_protocol(SCHEME, move |ctx, req, responder| {
            let (st, app, test) = (
                Arc::clone(&st_scheme),
                ctx.app_handle().clone(),
                test_scheme.clone(),
            );
            // requests are answered on their own threads: a comparison takes seconds, a save dialog waits for the
            // user, and the dialog must not run on the main thread
            std::thread::spawn(move || responder.respond(answer(&app, &st, test.as_ref(), req)));
        })
        .setup(move |app| {
            let w = WebviewWindowBuilder::new(app, "main", WebviewUrl::CustomProtocol(start_url()))
                .title(format!("FoldShift {VERSION}"))
                .inner_size(1100.0, 850.0)
                .min_inner_size(640.0, 480.0)
                // files dropped on the window go to the page's drop zones, as in a browser
                .disable_drag_drop_handler()
                // the window shows only the app's own page; other sites open in the browser
                .on_navigation(|url| {
                    let own = url.scheme() == SCHEME
                        || url.scheme() == "about"
                        || url.host_str() == Some("foldshift.localhost");
                    if !own {
                        open_external(url.as_str());
                    }
                    own
                })
                .on_new_window(|url, _| {
                    open_external(url.as_str());
                    NewWindowResponse::Deny
                });
            let w = match &test {
                Some(t) => w.initialization_script(t.script()),
                None => w,
            };
            w.build()?;
            Ok(())
        })
        .build(tauri::generate_context!())
        .expect("FoldShift could not start its window (on Windows this needs the Microsoft Edge WebView2 Runtime)");
    let st_run = Arc::clone(&st);
    app.run(move |app, ev| match ev {
        RunEvent::WindowEvent {
            event: WindowEvent::CloseRequested { api, .. },
            ..
        } if st_run.busy() > 0 => {
            api.prevent_close();
            let app = app.clone();
            app.dialog()
                .message("A comparison is still being drawn. Quit anyway?")
                .title("FoldShift")
                .kind(MessageDialogKind::Warning)
                .buttons(MessageDialogButtons::OkCancelCustom(
                    "Quit".into(),
                    "Keep working".into(),
                ))
                .show(move |quit| {
                    if quit {
                        app.exit(0);
                    }
                });
        }
        RunEvent::Exit => remove_session(&st_run),
        _ => {}
    });
}

/// Answer one request of the page.
fn answer(
    app: &AppHandle,
    st: &Arc<State>,
    test: Option<&selftest::Plan>,
    req: http::Request<Vec<u8>>,
) -> http::Response<Vec<u8>> {
    let path = req.uri().path().to_string();
    let query = req.uri().query().unwrap_or("").to_string();
    let method = req.method().as_str().to_string();
    let content_type = req
        .headers()
        .get(header::CONTENT_TYPE)
        .and_then(|v| v.to_str().ok())
        .unwrap_or("")
        .to_string();
    if method == "POST" && path == "/api/save" {
        return json_response(save(app, st, req.body()));
    }
    if method == "POST" && path == "/api/open" {
        let url = serde_json::from_slice::<Value>(req.body())
            .ok()
            .and_then(|v| v["url"].as_str().map(str::to_string));
        if let Some(u) = url {
            open_external(&u);
        }
        return json_response(json!({}));
    }
    if let Some(t) = test {
        if let Some(r) = t.answer(app, &path, req.body()) {
            return r;
        }
    }
    let r = handle(
        st,
        Request {
            method,
            path,
            query,
            content_type,
            body: req.into_body(),
        },
    );
    http::Response::builder()
        .status(r.status)
        .header(header::CONTENT_TYPE, r.content_type)
        .header(header::CACHE_CONTROL, "no-store")
        .body(r.body)
        .expect("valid response")
}

fn json_response(v: Value) -> http::Response<Vec<u8>> {
    http::Response::builder()
        .status(200)
        .header(header::CONTENT_TYPE, "application/json")
        .header(header::CACHE_CONTROL, "no-store")
        .body(v.to_string().into_bytes())
        .expect("valid response")
}

/// Ask where to save a file of the page (a figure, a table, the settings) and write it there. The answer tells the
/// page `saved` (the path), `cancelled`, or `error`.
fn save(app: &AppHandle, st: &Arc<State>, body: &[u8]) -> Value {
    let (name, data) = match save_request(st, body) {
        Ok(v) => v,
        Err(e) => return json!({ "error": e }),
    };
    let ext = name.rsplit_once('.').map(|(_, e)| e.to_string());
    let mut dialog = app.dialog().file().set_file_name(&name);
    // in front of the app window, so that it cannot hide behind it
    if let Some(w) = app.get_webview_window("main") {
        dialog = dialog.set_parent(&w);
    }
    if let Some(e) = &ext {
        dialog = dialog.add_filter(e.to_uppercase(), &[e.as_str()]);
    }
    if let Ok(dir) = app.path().download_dir() {
        dialog = dialog.set_directory(dir);
    }
    let Some(choice) = dialog.blocking_save_file() else {
        return json!({ "cancelled": true });
    };
    let path: PathBuf = match choice.into_path() {
        Ok(p) => p,
        Err(_) => {
            return json!({ "error": "This place cannot be used. Choose a folder on this computer." })
        }
    };
    match std::fs::write(&path, data) {
        Ok(()) => json!({ "saved": path.display().to_string() }),
        Err(e) => json!({ "error": format!("Could not save {}: {e}", path.display()) }),
    }
}

/// Self-test of the real window, for CI and for testing a build on another computer: with
/// `FOLDSHIFT_SELFTEST=<report.json>` the page runs `selftest.js` after loading, the app writes the page's report
/// to that file and quits. Without the variable nothing here is active.
mod selftest {
    use psplot_service::example_inputs;
    use std::path::PathBuf;
    use tauri::http::{self, header};
    use tauri::AppHandle;

    #[derive(Clone)]
    pub struct Plan {
        report: PathBuf,
    }

    impl Plan {
        pub fn from_env() -> Option<Plan> {
            std::env::var_os("FOLDSHIFT_SELFTEST").map(|p| Plan { report: p.into() })
        }

        pub fn script(&self) -> &'static str {
            include_str!("../tests/selftest.js")
        }

        /// The test's own requests: the example files as uploads, an echo of a large body, and the report.
        pub fn answer(
            &self,
            app: &AppHandle,
            path: &str,
            body: &[u8],
        ) -> Option<http::Response<Vec<u8>>> {
            let bytes = |b: Vec<u8>, t: &str| {
                http::Response::builder()
                    .status(200)
                    .header(header::CONTENT_TYPE, t)
                    .body(b)
                    .ok()
            };
            match path {
                "/selftest/reference.zip" => bytes(example_inputs().0.data, "application/zip"),
                "/selftest/case.zip" => bytes(example_inputs().1.data, "application/zip"),
                "/selftest/echo" => {
                    // length and a sum of every 4093rd byte, the same as the page computes
                    let sum = body
                        .iter()
                        .step_by(4093)
                        .fold(0u64, |s, &b| (s + b as u64) % 1_000_000_007);
                    bytes(
                        format!("{{\"len\":{},\"sum\":{sum}}}", body.len()).into_bytes(),
                        "application/json",
                    )
                }
                "/selftest/report" => {
                    let _ = std::fs::write(&self.report, body);
                    app.exit(0);
                    bytes(Vec::new(), "text/plain")
                }
                _ => None,
            }
        }
    }
}
