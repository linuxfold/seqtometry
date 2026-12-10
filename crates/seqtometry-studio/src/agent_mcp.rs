//! Local MCP stdio transport. Scientific state lives in a versioned workflow;
//! requests share neither an open project nor mutable gate selection.
use crate::{agent, agent_cli};
use anyhow::Result;
use serde_json::{Value, json};
use std::{
    io::{self, BufRead, Write},
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
    },
};

const MODERN: &str = "2026-07-28";
const LEGACY: [&str; 3] = ["2025-11-25", "2025-06-18", "2025-03-26"];
const VERSION_KEY: &str = "io.modelcontextprotocol/protocolVersion";
const SERVER_KEY: &str = "io.modelcontextprotocol/serverInfo";

fn info() -> Value {
    json!({"name":"seqtometry-studio","version":env!("CARGO_PKG_VERSION")})
}
fn tools() -> Value {
    json!([
        {"name":"seqtometry_inspect","description":"Inspect a local Studio project, 10x folder or expression matrix. Returns dataset dimensions and saved populations.",
         "inputSchema":{"type":"object","properties":{"path":{"type":"string","minLength":1}},"required":["path"],"additionalProperties":false},
         "annotations":{"readOnlyHint":true,"destructiveHint":false,"openWorldHint":false}},
        {"name":"seqtometry_workflow","description":"Run ordered Seqtometry operations on one local dataset. Open or prepare counts first. Rank signatures, score cells, gate populations, derive markers and export results in one call.",
         "inputSchema":agent::schema(),"annotations":{"readOnlyHint":false,"destructiveHint":false,"openWorldHint":false}}
    ])
}

fn error(id: &Value, code: i32, message: &str) -> Value {
    json!({"jsonrpc":"2.0","id":id,"error":{"code":code,"message":message}})
}
fn result(id: &Value, mut body: Value, modern: bool) -> Value {
    if modern {
        body["resultType"] = json!("complete");
        body["_meta"][SERVER_KEY] = info();
    }
    json!({"jsonrpc":"2.0","id":id,"result":body})
}
fn tool_result(id: &Value, payload: Value, success: bool, modern: bool) -> Value {
    result(
        id,
        json!({"content":[{"type":"text","text":payload.to_string()}],
        "structuredContent":payload, "isError":!success}),
        modern,
    )
}
fn send(message: &Value) -> io::Result<()> {
    let mut out = io::stdout().lock();
    serde_json::to_writer(&mut out, message)?;
    out.write_all(b"\n")?;
    out.flush()
}

struct Running {
    request_id: Value,
    cancelled: Arc<AtomicBool>,
}
#[derive(Default)]
struct Server {
    legacy_initialized: bool,
    running: Arc<Mutex<Option<Running>>>,
    worker: Option<std::thread::JoinHandle<()>>,
}
impl Server {
    fn handle(&mut self, msg: Value) -> Option<Value> {
        let id = msg.get("id").cloned().unwrap_or(Value::Null);
        if msg.get("jsonrpc").and_then(Value::as_str) != Some("2.0") {
            return Some(error(
                &Value::Null,
                -32600,
                "Expected a JSON-RPC 2.0 message",
            ));
        }
        let Some(method) = msg.get("method").and_then(Value::as_str) else {
            return Some(error(&id, -32600, "Missing method"));
        };
        let params = &msg["params"];
        if !params.is_null() && !params.is_object() {
            return Some(error(&id, -32602, "Expected an object for params"));
        }
        if msg.get("id").is_none() {
            if method == "notifications/cancelled"
                && let Some(r) = self.running.lock().unwrap().as_ref()
                && params.get("requestId") == Some(&r.request_id)
            {
                r.cancelled.store(true, Ordering::Release);
            }
            return None;
        }
        if !(id.is_string() || id.is_i64() || id.is_u64()) {
            return Some(error(
                &Value::Null,
                -32600,
                "Expected a string or integer request id",
            ));
        }
        let version = params["_meta"][VERSION_KEY].as_str();
        if let Some(version) = version
            && version != MODERN
            && !LEGACY.contains(&version)
        {
            let mut reply = error(&id, -32022, "Unsupported protocol version");
            reply["error"]["data"] =
                json!({"supported":[MODERN,LEGACY[0],LEGACY[1],LEGACY[2]],"requested":version});
            return Some(reply);
        }
        let modern = version == Some(MODERN);
        if modern && !params["_meta"]["io.modelcontextprotocol/clientCapabilities"].is_object() {
            return Some(error(
                &id,
                -32602,
                "Provide clientCapabilities in request metadata",
            ));
        }
        let reply = match method {
            "server/discover" if modern => result(
                &id,
                json!({"supportedVersions":[MODERN,LEGACY[0],LEGACY[1],LEGACY[2]],
                "capabilities":{"tools":{}},"ttlMs":300000,"cacheScope":"public"}),
                true,
            ),
            "initialize" if !modern => {
                let Some(requested) = params["protocolVersion"].as_str() else {
                    return Some(error(&id, -32602, "Missing protocolVersion"));
                };
                self.legacy_initialized = true;
                let agreed = if LEGACY.contains(&requested) {
                    requested
                } else {
                    LEGACY[0]
                };
                result(
                    &id,
                    json!({"protocolVersion":agreed,"capabilities":{"tools":{}},
                    "serverInfo":info(),"instructions":"Use local paths. Submit related operations as one workflow."}),
                    false,
                )
            }
            "ping" => result(&id, json!({}), modern),
            _ if !modern && !self.legacy_initialized => {
                error(&id, -32600, "Initialize this legacy session first")
            }
            "tools/list" if !params["cursor"].is_null() => error(&id, -32602, "Unknown cursor"),
            "tools/list" if modern => result(
                &id,
                json!({"tools":tools(),"ttlMs":300000,"cacheScope":"public"}),
                true,
            ),
            "tools/list" => result(&id, json!({"tools":tools()}), modern),
            "tools/call" => {
                let arguments = &params["arguments"];
                let workflow = match params["name"].as_str() {
                    Some("seqtometry_inspect") => {
                        let Some(path) = arguments["path"].as_str() else {
                            return Some(error(&id, -32602, "Expected a path"));
                        };
                        if arguments.as_object().is_none_or(|a| a.len() != 1) || path.is_empty() {
                            return Some(error(&id, -32602, "Expected one nonempty path"));
                        }
                        json!({"api_version":1,"steps":[{"op":"open","path":path}]})
                    }
                    Some("seqtometry_workflow") if arguments.is_object() => arguments.clone(),
                    Some("seqtometry_workflow") => {
                        return Some(error(
                            &id,
                            -32602,
                            "Expected a workflow object in arguments",
                        ));
                    }
                    _ => return Some(error(&id, -32602, "Unknown Studio tool")),
                };
                let mut active = self.running.lock().unwrap();
                if active.is_some() {
                    return Some(tool_result(
                        &id,
                        agent_cli::failure(
                            "busy",
                            "A workflow is running on this connection. Retry when it finishes.",
                        ),
                        false,
                        modern,
                    ));
                }
                let cancelled = Arc::new(AtomicBool::new(false));
                *active = Some(Running {
                    request_id: id.clone(),
                    cancelled: cancelled.clone(),
                });
                let shared = self.running.clone();
                self.worker = Some(std::thread::spawn(move || {
                    let (body, success) =
                        agent_cli::outcome(agent::execute_cancellable(workflow, &cancelled));
                    let mut active = shared.lock().unwrap();
                    if !cancelled.load(Ordering::Acquire) {
                        let _ = send(&tool_result(&id, body, success, modern));
                    }
                    *active = None;
                }));
                return None;
            }
            _ => error(&id, -32601, "Unknown method"),
        };
        Some(reply)
    }
}

pub fn serve() -> Result<()> {
    let mut server = Server::default();
    for line in io::stdin().lock().lines() {
        let line = line?;
        let reply = match serde_json::from_str(&line) {
            Ok(msg) => server.handle(msg),
            Err(_) => Some(error(&Value::Null, -32700, "Invalid JSON")),
        };
        if let Some(reply) = reply {
            send(&reply)?;
        }
    }
    if let Some(r) = server.running.lock().unwrap().as_ref() {
        r.cancelled.store(true, Ordering::Release);
    }
    if let Some(worker) = server.worker {
        worker
            .join()
            .map_err(|_| anyhow::anyhow!("The workflow worker stopped unexpectedly"))?;
    }
    Ok(())
}
