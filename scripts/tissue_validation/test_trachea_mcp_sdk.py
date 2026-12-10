import asyncio
import csv
import hashlib
import json
from importlib.metadata import version
from pathlib import Path
import tempfile
from jsonschema import validators
from mcp import StdioServerParameters

import argparse

cli = argparse.ArgumentParser(
    description="Exercise the local Seqtometry MCP server using the public mouse trachea benchmark."
)
cli.add_argument("binary", type=Path)
cli.add_argument("benchmark", type=Path)
cli.add_argument("receipts", type=Path)
args = cli.parse_args()
BIN = args.binary.resolve()
DATA = args.benchmark.resolve()
ROOT = args.receipts.resolve()
ROOT.mkdir(parents=True, exist_ok=True)
SDK = version("mcp")
MODERN = SDK.startswith("2.")
DEFAULT_NAME = "Mouse · Macrophages"
SIGNATURE = "Discovery · " + DEFAULT_NAME
THRESHOLD = 0.8650466407613268


def wire(x):
    return x.model_dump(by_alias=True, exclude_none=True)


def payload(result):
    r = wire(result)
    assert "structuredContent" in r, r
    assert bool(r.get("isError")) == (not r["structuredContent"]["ok"]), r
    assert json.loads(r["content"][0]["text"]) == r["structuredContent"]
    return r["structuredContent"]


async def exercise(session, receipt):
    listed = await session.list_tools()
    tools = {entry["name"]: entry for entry in (wire(t) for t in listed.tools)}
    assert set(tools) == {"seqtometry_inspect", "seqtometry_workflow"}
    receipt["tools"] = list(tools)
    with tempfile.TemporaryDirectory(dir=ROOT) as tmp:
        tmp = Path(tmp)
        matrix = tmp / "small.csv"
        matrix.write_text("cell_id,A,B,C\na,0,2,1\nb,3,1,0\nc,1,0,3\n")
        req = {"path": str(matrix)}
        for t in tools.values():
            validators.validator_for(t["inputSchema"]).check_schema(t["inputSchema"])
        ir = payload(await session.call_tool("seqtometry_inspect", req))
        assert ir["ok"] and ir["results"][0]["cells"] == 3
        receipt["inspect_cells"] = 3
        score_csv, member_csv, gmt = (
            tmp / "scores.csv",
            tmp / "members.csv",
            tmp / "markers.gmt",
        )
        workflow = {
            "api_version": 1,
            "steps": [
                {"op": "open", "path": str(DATA / "holdout.seqstudio")},
                {"op": "suggest", "species": "Mouse", "limit": 2},
                {
                    "op": "score",
                    "population": "root",
                    "signatures": [SIGNATURE],
                    "csv": str(score_csv),
                },
                {
                    "op": "gate",
                    "parent": "root",
                    "x": SIGNATURE,
                    "name": "SDK high macrophage score",
                    "region": {"shape": "interval", "bounds": [THRESHOLD, 1]},
                },
                {
                    "op": "members",
                    "population": "SDK high macrophage score",
                    "csv": str(member_csv),
                },
                {
                    "op": "derive",
                    "population": "SDK high macrophage score",
                    "name": "SDK gate-derived",
                    "limit": 7,
                    "gmt": str(gmt),
                },
            ],
        }
        schema = tools["seqtometry_workflow"]["inputSchema"]
        validators.validator_for(schema)(schema).validate(workflow)
        r = payload(await session.call_tool("seqtometry_workflow", workflow))
        assert r["ok"], r
        assert [x["op"] for x in r["results"]] == [x["op"] for x in workflow["steps"]]
        with score_csv.open(newline="") as f:
            got = [(x["cell_id"], float(x[SIGNATURE])) for x in csv.DictReader(f)]
        with (DATA / "holdout-defaults.csv").open(newline="") as f:
            expected = [(x["cell_id"], float(x[DEFAULT_NAME])) for x in csv.DictReader(f)]
        assert got == expected and len(got) == 3627
        with member_csv.open(newline="") as f:
            members = [x["cell_id"] for x in csv.DictReader(f)]
        assert members == [k for k, v in expected if v >= THRESHOLD]
        genes = gmt.read_text().strip().split("\t")[2:]
        assert len(set(genes)) == 7
        receipt.update(
            schema_valid=True,
            workflow_operations=[x["op"] for x in r["results"]],
            heldout_cells=len(got),
            score_mismatches=0,
            gate_cells=len(members),
            gate_barcode_mismatches=0,
            gate_derived_gene_count=len(genes),
            structured_content_matches_text=True,
        )
        failed = payload(
            await session.call_tool(
                "seqtometry_workflow",
                {
                    "api_version": 1,
                    "steps": [
                        {"op": "open", "path": str(matrix)},
                        {
                            "op": "derive",
                            "population": "nonexistent",
                            "name": "unavailable",
                        },
                    ],
                },
            )
        )
        assert failed["ok"] is False and failed["error"]["code"], failed
        receipt["workflow_error_code"] = failed["error"]["code"]
        success = payload(await session.call_tool("seqtometry_inspect", req))
        assert success["ok"]
        receipt["session_usable_after_failure"] = True


async def main():
    receipt = {
        "sdk": "modelcontextprotocol/python-sdk",
        "sdk_version": SDK,
        "transport": "stdio",
        "server_sha256": hashlib.sha256(BIN.read_bytes()).hexdigest(),
    }
    params = StdioServerParameters(command=str(BIN), args=["agent", "mcp"])
    if MODERN:
        from mcp import Client

        async with Client(params, read_timeout_seconds=150) as cli:
            receipt["negotiated_protocol"] = cli.protocol_version
            await exercise(cli, receipt)
    else:
        from mcp import ClientSession
        from mcp.client.stdio import stdio_client

        async with (
            stdio_client(params) as (read, write),
            ClientSession(read, write) as cli,
        ):
            result = await cli.initialize()
            receipt["negotiated_protocol"] = result.protocolVersion
            await exercise(cli, receipt)
    print(json.dumps(receipt, indent=2))
    (ROOT / ("sdk-" + SDK + ".json")).write_text(json.dumps(receipt, indent=2) + "\n")


asyncio.run(main())
