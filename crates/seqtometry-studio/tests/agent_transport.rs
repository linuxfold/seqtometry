use serde_json::{Value, json};
use std::{
    fs,
    io::{BufRead, BufReader, Write},
    process::{Child, ChildStdin, ChildStdout, Command, Stdio},
};
use tempfile::tempdir;

const BIN: &str = env!("CARGO_BIN_EXE_seqtometry-studio");

struct Mcp {
    process: Child,
    input: ChildStdin,
    output: BufReader<ChildStdout>,
}
impl Mcp {
    fn start() -> Self {
        let mut process = Command::new(BIN)
            .args(["agent", "mcp"])
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .spawn()
            .unwrap();
        let input = process.stdin.take().unwrap();
        let output = BufReader::new(process.stdout.take().unwrap());
        Self {
            process,
            input,
            output,
        }
    }
    fn call(&mut self, message: Value) -> Value {
        writeln!(self.input, "{message}").unwrap();
        self.input.flush().unwrap();
        let mut line = String::new();
        assert_ne!(self.output.read_line(&mut line).unwrap(), 0);
        let reply: Value = serde_json::from_str(&line).unwrap();
        assert_eq!(message["id"], reply["id"]);
        reply
    }
    fn close(mut self) {
        drop(self.input);
        assert!(self.process.wait().unwrap().success());
    }
}

#[test]
fn modern_and_initialized_mcp_clients_can_read_and_run_workflows() {
    let tmp = tempdir().unwrap();
    let matrix = tmp.path().join("input.tsv");
    fs::write(&matrix, "cell_id\tA\tB\nc1\t4\t0\nc2\t0\t4\nc3\t2\t2\n").unwrap();
    for modern in [false, true] {
        let mut mcp = Mcp::start();
        let meta = if modern {
            json!({"io.modelcontextprotocol/protocolVersion":"2026-07-28",
            "io.modelcontextprotocol/clientCapabilities":{},"io.modelcontextprotocol/clientInfo":{"name":"test","version":"1"}})
        } else {
            json!({})
        };
        if modern {
            let init = mcp.call(
                json!({"jsonrpc":"2.0","id":1,"method":"server/discover","params":{"_meta":meta}}),
            );
            assert_eq!(init["result"]["resultType"], "complete");
            assert_eq!(init["result"]["supportedVersions"][0], "2026-07-28");
        } else {
            let init = mcp.call(json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-11-25","capabilities":{},"clientInfo":{"name":"test","version":"1"}}}));
            assert_eq!(init["result"]["protocolVersion"], "2025-11-25");
            writeln!(
                mcp.input,
                "{}",
                json!({"jsonrpc":"2.0","method":"notifications/initialized"})
            )
            .unwrap();
        }
        let list = mcp.call(
            json!({"jsonrpc":"2.0","method":"tools/list","id":"list","params":{"_meta":meta}}),
        );
        if modern {
            assert_eq!(list["result"]["cacheScope"], "public");
            assert!(list["result"]["ttlMs"].is_u64());
        }
        assert!(list["result"]["tools"].as_array().unwrap().iter().any(|v|v["name"]=="seqtometry_workflow" && v["inputSchema"]["type"]=="object"));
        let inspect = mcp.call(
            json!({"jsonrpc":"2.0","id":3,"method":"tools/call","params":{
            "_meta":meta,"name":"seqtometry_inspect","arguments":{"path":matrix}}}),
        );
        assert_eq!(inspect["result"]["isError"], false, "{inspect}");
        assert_eq!(
            inspect["result"]["structuredContent"]["results"][0]["cells"],
            3
        );
        let invalid=mcp.call(json!({"jsonrpc":"2.0","id":4,"method":"tools/call","params":{
            "_meta":meta,"name":"seqtometry_workflow","arguments":{"api_version":1,"steps":[{"op":"invented"}]}}}));
        assert_eq!(invalid["result"]["isError"], true);
        assert_eq!(invalid["result"]["structuredContent"]["ok"], false);
        mcp.close();
    }
}

#[test]
fn cli_runs_bom_marked_workflows_from_windows_editors_and_powershell() {
    let tmp = tempdir().unwrap();
    let matrix = tmp.path().join("β cells.tsv");
    fs::write(&matrix, "cell_id\tA\tB\nc1\t4\t0\nc2\t0\t4\n").unwrap();
    let request = json!({"api_version":1,"steps":[{"op":"open","path":matrix},{"op":"inspect"}]});
    let text = request.to_string();
    let path = tmp.path().join("workflow.json");
    let mut utf8 = vec![0xef, 0xbb, 0xbf];
    utf8.extend_from_slice(text.as_bytes());
    let mut little = vec![0xff, 0xfe];
    little.extend(text.encode_utf16().flat_map(u16::to_le_bytes));
    let mut big = vec![0xfe, 0xff];
    big.extend(text.encode_utf16().flat_map(u16::to_be_bytes));
    for encoded in [utf8, little, big] {
        fs::write(&path, encoded).unwrap();
        let result = Command::new(BIN)
            .args(["agent", "run"])
            .arg(&path)
            .output()
            .unwrap();
        let receipt: Value = serde_json::from_slice(&result.stdout).unwrap();
        assert!(result.status.success(), "{receipt}");
        assert_eq!(receipt["results"][1]["cells"], 2);
    }
}

#[test]
fn cli_exposes_the_request_schema_and_parse_errors_as_json() {
    let schema = Command::new(BIN)
        .args(["agent", "schema"])
        .output()
        .unwrap();
    assert!(schema.status.success());
    let schema: Value = serde_json::from_slice(&schema.stdout).unwrap();
    assert_eq!(schema["properties"]["api_version"]["const"], 1);
    let mut bad = Command::new(BIN)
        .args(["agent", "run", "-"])
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()
        .unwrap();
    bad.stdin.take().unwrap().write_all(b"{invalid").unwrap();
    let done = bad.wait_with_output().unwrap();
    assert_eq!(done.status.code(), Some(2));
    let error: Value = serde_json::from_slice(&done.stdout).unwrap();
    assert_eq!(error["error"]["code"], "invalid_request");
}
