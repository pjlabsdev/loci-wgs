//! Starts `loci-wgs mcp`, calls every tool and checks the answers.

mod common;
use serde_json::{json, Value};
use std::io::{BufRead, BufReader, Write};

#[test]
fn every_tool_answers() {
    let d = common::tmp("mcp");
    let (bam, tree) = common::sample(&d);
    let prefix = d.join("S").to_string_lossy().to_string();
    let mut p = std::process::Command::new(env!("CARGO_BIN_EXE_loci-wgs")).arg("mcp").stdin(std::process::Stdio::piped()).stdout(std::process::Stdio::piped()).spawn().unwrap();
    let mut inp = p.stdin.take().unwrap();
    let mut out = BufReader::new(p.stdout.take().unwrap());
    let mut id = 0;
    let mut call = |method: &str, params: Value| -> Value {
        id += 1;
        writeln!(inp, "{}", json!({"jsonrpc": "2.0", "id": id, "method": method, "params": params})).unwrap();
        let mut line = String::new();
        out.read_line(&mut line).unwrap();
        serde_json::from_str(&line).unwrap()
    };
    let init = call("initialize", json!({"protocolVersion": "2025-06-18"}));
    assert_eq!(init["result"]["serverInfo"]["name"], "loci-wgs");
    let tools = call("tools/list", json!({}));
    let names: Vec<String> = tools["result"]["tools"].as_array().unwrap().iter().map(|t| t["name"].as_str().unwrap().to_string()).collect();
    let doc = std::fs::read_to_string(concat!(env!("CARGO_MANIFEST_DIR"), "/docs/mcp.md")).unwrap().replace("\r\n", "\n");
    for n in &names {
        assert!(doc.contains(&format!("## {n}\n")), "{n} missing in docs/mcp.md");
    }
    let tool = |call: &mut dyn FnMut(&str, Value) -> Value, name: &str, args: Value| -> Value {
        let r = call("tools/call", json!({"name": name, "arguments": args}));
        assert_eq!(r["result"]["isError"], false, "{name}: {r}");
        r["result"]["structuredContent"].clone()
    };
    let v = tool(&mut call, "version", json!({}));
    assert_eq!(v["tool"], "loci-wgs");
    let s = tool(&mut call, "run_start", json!({"part": "mt", "input": bam, "tree": tree, "prefix": prefix, "threads": 1, "trace": "16093C"}));
    let run = s["run_id"].as_str().unwrap().to_string();
    let mut state = String::new();
    for _ in 0..600 {
        let st = tool(&mut call, "run_status", json!({"run_id": run}));
        state = st["state"].as_str().unwrap().to_string();
        if state != "running" {
            break;
        }
        std::thread::sleep(std::time::Duration::from_millis(100));
    }
    assert_eq!(state, "finished");
    let r = tool(&mut call, "result_read", json!({"prefix": prefix, "part": "mt"}));
    assert_eq!(r["haplogroup"]["best"]["haplogroup"], "H");
    let l = tool(&mut call, "log_read", json!({"prefix": prefix, "kind": "decision"}));
    assert!(l["matched"].as_u64().unwrap() >= 1);
    let e = tool(&mut call, "explain", json!({"prefix": prefix, "subject": "haplogroup"}));
    assert!(e["summary"][0].as_str().unwrap().contains('H'));
    let t = tool(&mut call, "explain", json!({"prefix": prefix, "subject": "16093C"}));
    assert_eq!(t["trace"].as_array().unwrap().len(), 1);
    let c = tool(&mut call, "run_cancel", json!({"run_id": run}));
    assert_eq!(c["stopped"], false);
    let res = call("resources/list", json!({}));
    assert!(res["result"]["resources"].as_array().unwrap().len() >= 8);
    drop(inp);
    let _ = p.wait();
    let _ = std::fs::remove_dir_all(&d);
}
