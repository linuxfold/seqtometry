use crate::{agent, agent_mcp};
use anyhow::{Context, Result};
use serde_json::{Value, json};
use std::{
    ffi::OsString,
    fs::File,
    io::{self, BufReader},
    path::Path,
};

pub(crate) fn outcome(result: Result<Value>) -> (Value, bool) {
    match result {
        Ok(mut receipt) => {
            receipt["ok"] = json!(true);
            (receipt, true)
        }
        Err(error) => (failure("workflow_failed", &format!("{error:#}")), false),
    }
}

pub(crate) fn failure(code: &str, message: &str) -> Value {
    json!({"api_version":1,"ok":false,"error":{"code":code,"message":message}})
}

pub(crate) fn mcp_config(executable: &Path) -> Value {
    json!({"mcpServers":{"seqtometry-studio":{"command":executable,"args":["agent","mcp"]}}})
}

fn read_request(file: &Path) -> Result<Value> {
    if file == Path::new("-") {
        serde_json::from_reader(io::stdin().lock()).context("Invalid JSON request on stdin")
    } else {
        let input =
            File::open(file).with_context(|| format!("Opening request {}", file.display()))?;
        serde_json::from_reader(BufReader::new(input)).context("Invalid JSON request file")
    }
}

pub fn dispatch(args: &[OsString]) -> i32 {
    let usage = "seqtometry-studio agent schema | example INPUT [NEW.csv] | run REQUEST.json|- | mcp-config | mcp";
    let (payload, status) = match (args.first().and_then(|s| s.to_str()), args.len()) {
        (Some("schema"), 1) => (agent::schema(), 0),
        (Some("mcp-config"), 1) => match std::env::current_exe() {
            Ok(path) => (mcp_config(&path), 0),
            Err(error) => (failure("executable_path", &error.to_string()), 1),
        },
        (Some("example"), 2 | 3) => {
            let path = Path::new(&args[1]);
            let op = if path.is_dir() {
                "prepare_counts"
            } else {
                "open"
            };
            let csv = args
                .get(2)
                .map(Path::new)
                .unwrap_or(Path::new("suggested-scores.csv"));
            (
                json!({"api_version":1,"steps":[{"op":op,"path":path},
                {"op":"suggest","limit":10},{"op":"score","signatures":"last_suggestions","csv":csv}]}),
                0,
            )
        }
        (Some("run"), 2) => match read_request(Path::new(&args[1])) {
            Ok(request) => {
                let (payload, success) = outcome(agent::execute(request));
                (payload, if success { 0 } else { 1 })
            }
            Err(error) => (failure("invalid_request", &format!("{error:#}")), 2),
        },
        (Some("mcp"), 1) => {
            return match agent_mcp::serve() {
                Ok(()) => 0,
                Err(error) => {
                    eprintln!("Seqtometry MCP: {error:#}");
                    1
                }
            };
        }
        (None, 0) | (Some("--help" | "help" | "-h"), 1) => (
            json!({"api_version":1,"usage":usage,"schema":"agent schema","transport":"local stdio",
                "example":{"api_version":1,"steps":[{"op":"open","path":"analysis.seqstudio"},{"op":"inspect"}]}}),
            0,
        ),
        _ => (failure("invalid_command", usage), 2),
    };
    println!("{payload}");
    status
}
