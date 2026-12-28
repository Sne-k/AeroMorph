//! The windowed app: a page in the browser, with all calculations done here.
//!
//! The page is served to this computer only, and nothing leaves it.

mod api;

use std::io::{self, BufRead, BufReader, Read, Write};
use std::net::{Ipv4Addr, TcpListener, TcpStream};
use std::path::PathBuf;
use std::process::Command;
use std::time::Duration;

const PAGE: &str = include_str!("page.html");
const USUAL_PORT: u16 = 7878;
/// The page refuses larger files itself, with a message.
const MAX_FILE_BYTES: usize = 300_000;

/// Opens the app and keeps serving it until the program is closed.
pub fn run(open_window: bool) -> Result<(), String> {
    let listener = TcpListener::bind((Ipv4Addr::LOCALHOST, USUAL_PORT))
        .or_else(|_| TcpListener::bind((Ipv4Addr::LOCALHOST, 0)))
        .map_err(|e| format!("error: cannot start the app: {e}"))?;
    let port = listener
        .local_addr()
        .map_err(|e| format!("error: cannot start the app: {e}"))?
        .port();
    let address = format!("http://127.0.0.1:{port}");
    println!("AeroMorph is running at {address}");
    println!("Keep this window open while you use it. Close it, or press Ctrl+C, to stop.");
    if open_window && open(&address).is_err() {
        println!("The window did not open by itself. Open the address above in a browser.");
    }
    for stream in listener.incoming().flatten() {
        // A browser that hangs up early is no reason to stop.
        std::thread::spawn(move || answer(stream, port));
    }
    Ok(())
}

/// Opens the page as a window of its own where possible, otherwise as a browser tab.
fn open(address: &str) -> io::Result<()> {
    if cfg!(windows) {
        let edge = ["ProgramFiles(x86)", "ProgramFiles"]
            .iter()
            .filter_map(std::env::var_os)
            .map(|folder| PathBuf::from(folder).join(r"Microsoft\Edge\Application\msedge.exe"))
            .find(|path| path.exists());
        match edge {
            Some(edge) => Command::new(edge).arg(format!("--app={address}")).spawn(),
            None => Command::new("explorer").arg(address).spawn(),
        }
    } else if cfg!(target_os = "macos") {
        Command::new("open").arg(address).spawn()
    } else {
        Command::new("xdg-open").arg(address).spawn()
    }
    .map(|_| ())
}

fn answer(mut stream: TcpStream, port: u16) -> io::Result<()> {
    stream.set_read_timeout(Some(Duration::from_secs(5)))?;
    let mut reader = BufReader::new(&stream);
    let mut request = String::new();
    let (mut host, mut length) = (String::new(), 0);
    // Far more than a browser sends, but not unlimited.
    for (i, line) in reader.by_ref().take(16 * 1024).lines().enumerate() {
        let line = line?;
        if i == 0 {
            request = line;
        } else if line.is_empty() {
            break;
        } else if let Some((name, value)) = line.split_once(':') {
            match name.to_ascii_lowercase().as_str() {
                "host" => host = value.trim().to_string(),
                "content-length" => length = value.trim().parse().unwrap_or(0),
                _ => {}
            }
        }
    }
    // An airfoil file, if one is being used.
    let mut file = vec![0; length.min(MAX_FILE_BYTES)];
    reader.read_exact(&mut file)?;
    let file = String::from_utf8_lossy(&file);

    // Checking the host keeps other websites from reaching the app through a
    // made-up name that points at this computer.
    let is_local = host == format!("127.0.0.1:{port}") || host == format!("localhost:{port}");
    let mut words = request.split_whitespace();
    let (status, kind, body) = match (words.next(), words.next()) {
        _ if !is_local => ("403 Forbidden", "text/plain", "forbidden".to_string()),
        (Some("GET" | "POST"), Some(target)) => {
            let (path, query) = target.split_once('?').unwrap_or((target, ""));
            match path {
                "/" => ("200 OK", "text/html; charset=utf-8", PAGE.to_string()),
                "/api/airfoil" => reply(api::airfoil(query, &file)),
                "/api/examples" => reply(Ok(api::examples())),
                "/api/improve" => reply(api::improved(query, &file)),
                "/api/wing" => reply(api::wing(query, &file)),
                _ => ("404 Not Found", "text/plain", "not found".to_string()),
            }
        }
        _ => ("405 Method Not Allowed", "text/plain", String::new()),
    };
    write!(
        stream,
        "HTTP/1.1 {status}\r\nContent-Type: {kind}\r\nContent-Length: {}\r\nCache-Control: no-store\r\nX-Content-Type-Options: nosniff\r\nConnection: close\r\n\r\n{body}",
        body.len()
    )
}

fn reply(result: Result<String, String>) -> (&'static str, &'static str, String) {
    const JSON: &str = "application/json";
    match result {
        Ok(body) => ("200 OK", JSON, body),
        Err(message) => {
            let message = message.replace('\\', "\\\\").replace('"', "\\\"");
            (
                "400 Bad Request",
                JSON,
                format!(r#"{{"error":"{message}"}}"#),
            )
        }
    }
}
