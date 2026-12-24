//! PhyloTree in the form Haplogrep distributes it (tree.xml, weights.txt, tree.yaml with hotspots).
//! The rCRS trees are rooted at the haplogroup of the reference (H2a2a1); every node lists its
//! polymorphisms relative to its parent, `X!` marks a back mutation. The files are not shipped
//! with loci-wgs: the user downloads them once (see docs).

use std::collections::{HashMap, HashSet};

pub struct Node {
    pub name: String,
    pub parent: Option<usize>,
    pub polys: Vec<String>,
    pub children: Vec<usize>,
}

pub struct Tree {
    pub id: String,
    pub nodes: Vec<Node>,
    pub weights: HashMap<String, f64>,
    pub hotspots: HashSet<String>,
}

fn attr<'a>(tag: &'a str, key: &str) -> Option<&'a str> {
    let k = format!("{key}=\"");
    let i = tag.find(&k)? + k.len();
    let j = tag[i..].find('"')?;
    Some(&tag[i..i + j])
}

impl Tree {
    /// read a tree folder: tree.xml, weights.txt and the hotspots of tree.yaml
    pub fn load(dir: &str) -> std::io::Result<Tree> {
        let p = std::path::Path::new(dir);
        let xml = std::fs::read_to_string(p.join("tree.xml"))?;
        let nodes = parse_xml(&xml).ok_or_else(|| std::io::Error::new(std::io::ErrorKind::InvalidData, "tree.xml: unexpected structure"))?;
        let mut weights = HashMap::new();
        for line in std::fs::read_to_string(p.join("weights.txt"))?.lines() {
            let mut it = line.split('\t');
            if let (Some(k), Some(v)) = (it.next(), it.next()) {
                if let Ok(w) = v.trim().parse::<f64>() {
                    weights.insert(k.trim().to_string(), w);
                }
            }
        }
        let mut hotspots = HashSet::new();
        let mut id = String::new();
        let mut version = String::new();
        if let Ok(y) = std::fs::read_to_string(p.join("tree.yaml")) {
            let mut inside = false;
            for line in y.lines() {
                if let Some(v) = line.strip_prefix("id:") {
                    id = v.trim().trim_matches('"').to_string();
                }
                if let Some(v) = line.strip_prefix("version:") {
                    version = v.trim().trim_matches('"').to_string();
                }
                if line.starts_with("hotspots:") {
                    inside = true;
                    continue;
                }
                if inside {
                    let t = line.trim();
                    if let Some(v) = t.strip_prefix('-') {
                        hotspots.insert(v.trim().trim_matches('"').to_string());
                    } else if !t.is_empty() {
                        inside = false;
                    }
                }
            }
        }
        if !version.is_empty() {
            id = format!("{id}@{version}");
        }
        Ok(Tree { id, nodes, weights, hotspots })
    }

    pub fn weight(&self, poly: &str) -> f64 {
        self.weights.get(poly).copied().unwrap_or(0.0)
    }

    pub fn find(&self, name: &str) -> Option<usize> {
        self.nodes.iter().position(|n| n.name == name)
    }

    /// path from the root to node `i` (inclusive)
    pub fn path(&self, mut i: usize) -> Vec<usize> {
        let mut v = vec![i];
        while let Some(p) = self.nodes[i].parent {
            v.push(p);
            i = p;
        }
        v.reverse();
        v
    }

    /// names (without `!`) on the path to `i` and on every node below it
    pub fn expected_or_below(&self, i: usize) -> HashSet<String> {
        let mut set: HashSet<String> = self.expected(i).into_iter().collect();
        for (j, n) in self.nodes.iter().enumerate() {
            let mut k = Some(j);
            while let Some(x) = k {
                if x == i {
                    set.extend(n.polys.iter().map(|p| p.trim_end_matches('!').to_string()));
                    break;
                }
                k = self.nodes[x].parent;
            }
        }
        set
    }

    /// the polymorphisms a sample of haplogroup `i` carries relative to rCRS (back mutations applied)
    pub fn expected(&self, i: usize) -> Vec<String> {
        let mut set: Vec<String> = Vec::new();
        for n in self.path(i) {
            for p in &self.nodes[n].polys {
                if let Some(b) = p.strip_suffix('!') {
                    let b = b.trim_end_matches('!');
                    if let Some(k) = set.iter().position(|x| x == b) {
                        set.remove(k);
                    } else {
                        set.push(b.to_string());
                    }
                } else if !set.contains(p) {
                    set.push(p.clone());
                }
            }
        }
        set
    }
}

/// a small parser for the fixed tree.xml layout: <haplogroup name=".."> <details> <poly>..</poly>
fn parse_xml(xml: &str) -> Option<Vec<Node>> {
    let mut nodes: Vec<Node> = Vec::new();
    let mut stack: Vec<usize> = Vec::new();
    let mut i = 0;
    let b = xml.as_bytes();
    while let Some(off) = xml[i..].find('<') {
        let s = i + off;
        let e = s + xml[s..].find('>')?;
        let tag = &xml[s + 1..e];
        if let Some(rest) = tag.strip_prefix("haplogroup") {
            let name = attr(rest, "name")?.to_string();
            let parent = stack.last().copied();
            let id = nodes.len();
            nodes.push(Node { name, parent, polys: Vec::new(), children: Vec::new() });
            if let Some(p) = parent {
                nodes[p].children.push(id);
            }
            if !tag.ends_with('/') {
                stack.push(id);
            }
        } else if tag == "/haplogroup" {
            stack.pop()?;
        } else if tag == "poly" {
            let c = e + 1 + xml[e + 1..].find('<')?;
            let txt = xml[e + 1..c].trim();
            if let Some(&cur) = stack.last() {
                if !txt.is_empty() {
                    nodes[cur].polys.push(txt.to_string());
                }
            }
        }
        i = e + 1;
        if i >= b.len() {
            break;
        }
    }
    if nodes.is_empty() || !stack.is_empty() {
        return None;
    }
    Some(nodes)
}
