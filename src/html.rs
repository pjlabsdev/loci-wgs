//! `PREFIX.html`: the result page, built only from `PREFIX.mt.json`, `PREFIX.y.json`, `PREFIX.repeats.json` and their run
//! logs (whichever exist). One self-contained file (fonts embedded), German and English and the
//! tabs "Result / Details" to switch without JavaScript, light and dark, print with page numbers.
use serde_json::Value;

const FONT400: &[u8] = include_bytes!("fonts/plex-mono-400.woff2");
const FONT500: &[u8] = include_bytes!("fonts/plex-mono-500.woff2");
pub const REPO: &str = "https://github.com/pjlabsdev/loci-wgs";

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;").replace('"', "&quot;")
}

fn b64(d: &[u8]) -> String {
    const A: &[u8; 64] = b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/";
    let mut o = String::with_capacity(d.len() / 3 * 4 + 4);
    for c in d.chunks(3) {
        let n = (c[0] as u32) << 16 | (*c.get(1).unwrap_or(&0) as u32) << 8 | *c.get(2).unwrap_or(&0) as u32;
        for i in 0..4 {
            o.push(if i <= c.len() { A[(n >> (18 - 6 * i) & 63) as usize] as char } else { '=' });
        }
    }
    o
}

const CSS: &str = r#"
:root{--bg:#FAF9F5;--surface:#FFFFFF;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc:#a88600;--acc-t:#8a6e00;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:0 1px 2px rgba(20,20,19,.04),0 10px 28px rgba(20,20,19,.055);--r:14px;--ease:cubic-bezier(.22,.61,.36,1)}
@media (prefers-color-scheme:dark){:root{--bg:#1C1C1E;--surface:#2C2C2E;--fg:#FFFFFF;--mut:rgba(235,235,245,.72);--soft-fg:rgba(235,235,245,.55);--line:#38383A;--hair:rgba(255,255,255,.1);--acc-t:#d7af00;--ok:#30D158;--okdot:#30D158;--warn:#E38B69;--soft:#242426;--f1:#FB8A5C;--f2:#E3B341;--f3:#9BCB5A;--f4:#4FC3D9;--shadow:0 1px 2px rgba(0,0,0,.28),0 12px 30px rgba(0,0,0,.3)}}
@font-face{font-family:'IBM Plex Mono';font-weight:400;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F400) format('woff2')}
@font-face{font-family:'IBM Plex Mono';font-weight:500;font-style:normal;font-display:swap;src:url(data:font/woff2;base64,F500) format('woff2')}
*{box-sizing:border-box}
html{-webkit-text-size-adjust:100%}
body{margin:0;background:var(--bg);color:var(--fg);font:400 14px/1.6 'IBM Plex Mono',ui-monospace,SFMono-Regular,Menlo,Consolas,monospace;-webkit-font-smoothing:antialiased}
.bar{position:sticky;top:0;z-index:5;background:color-mix(in srgb,var(--bg) 82%,transparent);-webkit-backdrop-filter:saturate(180%) blur(18px);backdrop-filter:saturate(180%) blur(18px);border-bottom:1px solid var(--hair)}
.bar-in{max-width:1000px;margin:0 auto;padding:12px 24px;display:flex;align-items:center;justify-content:space-between;gap:16px}
.brand{font-weight:500;letter-spacing:.02em;font-size:13px}.brand i{font-style:normal;color:var(--acc-t)}
.seg{display:inline-flex;background:var(--soft);border:1px solid var(--hair);border-radius:999px;padding:3px;gap:2px}
.seg button,.seg label{font:inherit;font-size:12px;font-weight:500;background:none;border:0;border-radius:999px;color:var(--soft-fg);padding:5px 14px;cursor:pointer;transition:background 140ms var(--ease),color 140ms var(--ease)}
.seg button:hover,.seg label:hover{color:var(--fg)}
body:has(#L-de:checked) nav.lang label[for=L-de],body:has(#L-en:checked) nav.lang label[for=L-en],body:has(#T-r:checked) nav.tabs label[for=T-r],body:has(#T-d:checked) nav.tabs label[for=T-d]{background:var(--surface);color:var(--fg);box-shadow:0 1px 2px rgba(20,20,19,.12)}
main{max-width:1000px;margin:0 auto;padding:40px 24px 64px}
input.sw{position:absolute;opacity:0;width:1px;height:1px;pointer-events:none}body:has(#L-de:checked) main.l-en,body:has(#L-en:checked) main.l-de{display:none}
body:has(#T-r:checked) section.tab-d,body:has(#T-d:checked) section.tab-r{display:none}body:has(input.sw:focus-visible) .seg{outline:2px solid var(--acc);outline-offset:2px}
.eyebrow{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin-bottom:8px}
h1{font-size:30px;line-height:1.2;font-weight:500;margin:0;letter-spacing:-.01em}
h2{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--soft-fg);margin:40px 0 12px}
nav.tabs{margin:28px 0 4px}
.ruo{font-size:11px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--acc-t);border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);border-radius:999px;display:inline-block;padding:3px 12px;margin:0 0 22px}
.head{display:grid;grid-template-columns:repeat(4,1fr);gap:0;margin-top:22px;background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);overflow:hidden}
.head div{padding:12px 16px;border-right:1px solid var(--hair);border-bottom:1px solid var(--hair);min-width:0}.head div:nth-child(4n){border-right:0}.head div:nth-last-child(-n+4){border-bottom:0}
.head span{display:block;font-size:11px;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg)}.head b{display:block;font-weight:500;font-size:13px;margin-top:3px;overflow-wrap:anywhere}
.cards{display:grid;grid-template-columns:repeat(4,1fr);gap:14px;margin-top:28px}
.card{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);padding:18px 18px 16px;box-shadow:var(--shadow)}
.card b{display:block;font-size:26px;line-height:1.15;font-weight:500;letter-spacing:-.01em}
.card span{display:block;margin-top:6px;color:var(--soft-fg);font-size:12px;line-height:1.4}
.card.w b{color:var(--warn)}
.panel{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:6px 20px;overflow-x:auto}
.panel.fig{padding:16px 20px 10px}
table{width:100%;border-collapse:collapse}
th{font-weight:500;text-align:left;color:var(--soft-fg);font-size:11px;letter-spacing:.06em;text-transform:uppercase;border-bottom:1px solid var(--line);padding:12px 12px 10px 0}
td{border-bottom:1px solid var(--hair);padding:11px 12px 11px 0;vertical-align:top}
tr:last-child td{border-bottom:0}
td.g{font-weight:500;white-space:nowrap}
td.n,th.n{text-align:right;white-space:nowrap}.panel+.panel{margin-top:12px}th:last-child,td:last-child{padding-right:0}
tr.absent td{color:var(--soft-fg)}tr.absent td.g{font-weight:400}
.copies{display:grid;grid-template-columns:repeat(auto-fill,minmax(min(19em,100%),1fr));gap:6px 28px}
.full{display:block;color:var(--soft-fg);font-size:12px}
.nm{white-space:nowrap;font-weight:500;letter-spacing:.01em}.nm .gn{color:var(--soft-fg);font-weight:400}
.fd{-webkit-print-color-adjust:exact;print-color-adjust:exact}
.fd.k1{color:var(--f1)}.fd.k2{color:var(--f2)}.fd.k3{color:var(--f3)}
.fd.off{color:var(--soft-fg);font-weight:400}
.note{color:var(--soft-fg);font-size:12px;line-height:1.55}
.warn{color:var(--warn)}
.ok{color:var(--ok)}
a{color:var(--acc-t);text-decoration:none}a:hover{text-decoration:underline}
.alert{margin:22px 0 0;padding:12px 16px;border-radius:var(--r);background:color-mix(in srgb,var(--acc) 12%,var(--surface));border:1px solid color-mix(in srgb,var(--acc) 40%,transparent);font-size:12px;line-height:1.55}
.kv{color:var(--mut);font-size:12px;margin:10px 0}
.kv b{color:var(--fg);font-weight:500}
ul.find{list-style:none;padding:0;margin:0}ul.find li{padding:10px 0;border-bottom:1px solid var(--hair);font-size:13px}ul.find li:last-child{border-bottom:0}
.lv{display:inline-block;width:8px;height:8px;border-radius:50%;margin-right:10px;border:1px solid var(--okdot);vertical-align:1px;-webkit-print-color-adjust:exact;print-color-adjust:exact}.lv.certain{background:var(--okdot)}.lv.partial{background:linear-gradient(90deg,var(--okdot) 50%,transparent 50%)}.lv.none{border-color:var(--line)}
details{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);margin:0 0 10px;padding:0 20px;box-shadow:0 1px 2px rgba(20,20,19,.04);transition:box-shadow 220ms var(--ease)}
details[open]{box-shadow:var(--shadow);padding-bottom:12px}
summary{cursor:pointer;list-style:none;padding:14px 0;display:flex;align-items:baseline;gap:12px;flex-wrap:wrap}summary::-webkit-details-marker{display:none}
summary:after{content:'';margin-left:auto;width:7px;height:7px;border-right:1.5px solid var(--soft-fg);border-bottom:1.5px solid var(--soft-fg);transform:rotate(-45deg);transition:transform 220ms var(--ease);align-self:center}
details[open] summary:after{transform:rotate(45deg)}
summary b{font-weight:500;min-width:6em}summary .c{color:var(--soft-fg);font-size:12px}
h4.ah{font-size:12px;font-weight:500;letter-spacing:.1em;text-transform:uppercase;color:var(--acc-t);margin:18px 0 2px;padding-top:12px;border-top:1px solid var(--hair)}details h4.ah:first-of-type{border-top:0;padding-top:0}
.legend{background:var(--surface);border:1px solid var(--hair);border-radius:var(--r);box-shadow:var(--shadow);padding:16px 20px 6px;margin:0 0 14px;overflow-x:auto}.legend .note{margin:2px 0 10px}.legend h3{font-size:12px;font-weight:500;letter-spacing:.06em;text-transform:uppercase;color:var(--soft-fg);margin:0 0 6px}
.alist{font-size:12px;color:var(--mut);margin:4px 0 10px;overflow-wrap:anywhere}.alist b{color:var(--fg);font-weight:500}
svg{-webkit-print-color-adjust:exact;print-color-adjust:exact;display:block;max-width:100%;height:auto;overflow:visible}
svg text{font-family:'IBM Plex Mono',ui-monospace,monospace}
@media (max-width:720px){.panel svg:not(.fdia){min-width:640px;max-width:none}}
svg.fdia{margin:6px 0 10px}
svg.fdia .fn{font:500 18px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--fg)}svg.fdia .fg{fill:var(--soft-fg);font-weight:400}
svg.fdia .br,svg.fdia .ln{fill:none!important;stroke-width:1.6;stroke-linejoin:round;stroke-linecap:round}
svg.fdia .k1{stroke:var(--f1);fill:var(--f1)}svg.fdia .k2{stroke:var(--f2);fill:var(--f2)}svg.fdia .k3{stroke:var(--f3);fill:var(--f3)}
svg.fdia tspan.fk1{fill:var(--f1)}svg.fdia tspan.fk2{fill:var(--f2)}svg.fdia tspan.fk3{fill:var(--f3)}svg.fdia tspan.off{fill:var(--soft-fg);font-weight:400}
svg.fdia .br.off,svg.fdia .ln.off{stroke:var(--line);stroke-dasharray:3 3}svg.fdia circle.off{fill:var(--line);stroke:none}svg.fdia circle{stroke:none}
svg.fdia .lb{font:400 12px 'IBM Plex Mono',ui-monospace,monospace;fill:var(--mut)}svg.fdia .lb.off{fill:var(--soft-fg)}
svg .ax{font-size:11px;fill:var(--soft-fg)}svg .axt{font-size:11px;fill:var(--soft-fg);letter-spacing:.06em}
svg .grid{stroke:var(--line);stroke-width:1}svg .band{fill:var(--soft)}
svg .dot.ok{fill:var(--okdot)}svg .dot.bad{fill:var(--warn)}svg .dot.zero{fill:var(--surface);stroke:var(--soft-fg);stroke-width:1.4}
svg .vl{font-size:11px;fill:var(--mut);font-weight:500}svg .vl.bad{fill:var(--warn)}
svg .gb{stroke-width:1.4}svg .gb.a{fill:color-mix(in srgb,var(--f4) 16%,var(--surface));stroke:var(--f4)}svg .gb.b{fill:color-mix(in srgb,var(--acc) 18%,var(--surface));stroke:var(--acc)}svg .gb.no{fill:none;stroke:var(--line);stroke-dasharray:4 3}
svg .gt{font-size:11px;font-weight:500;fill:var(--fg)}svg .gt.no{fill:var(--soft-fg);font-weight:400}svg .gc{font-size:11px;fill:var(--mut)}svg .gc.bad{fill:var(--warn);font-weight:500}
svg .sep{stroke:var(--soft-fg);stroke-dasharray:2 3}svg .fw{stroke:var(--fg);stroke-width:2}
svg .rb.r-gene{fill:var(--soft-fg)}svg .rb.r-3{fill:var(--f1)}svg .rb.r-5{fill:var(--f2)}svg .rb.r-7{fill:var(--f3)}
.keys{display:flex;flex-wrap:wrap;gap:6px 18px;font-size:11px;color:var(--soft-fg);margin:6px 0 4px}.keys i{display:inline-block;width:12px;height:12px;border-radius:3px;vertical-align:-2px;margin-right:6px;border:1.4px solid;-webkit-print-color-adjust:exact;print-color-adjust:exact}
.keys i.a{background:color-mix(in srgb,var(--f4) 16%,var(--surface));border-color:var(--f4)}.keys i.b{background:color-mix(in srgb,var(--acc) 18%,var(--surface));border-color:var(--acc)}.keys i.no{border-color:var(--line);border-style:dashed}.keys i.fw{border:0;border-top:2px solid var(--fg);border-radius:0;height:6px}
.keys i.ok{background:var(--okdot);border-color:var(--okdot);border-radius:50%}.keys i.bad{background:var(--warn);border-color:var(--warn);border-radius:50%}.keys i.band{background:var(--soft);border-color:var(--line)}
.prose{padding:8px 20px}.prose p,.prose li{margin:10px 0;color:var(--mut);font-size:13px;line-height:1.65}.prose ul{padding-left:18px}
.tip{cursor:help;text-decoration:underline dotted color-mix(in srgb,var(--soft-fg) 70%,transparent);text-underline-offset:3px;text-decoration-thickness:1px;outline:none}.tip:focus-visible{outline:2px solid var(--acc);outline-offset:2px;border-radius:3px}
#tt{position:fixed;z-index:50;max-width:min(420px,calc(100vw - 24px));background:var(--fg);color:var(--bg);font:400 11.5px/1.55 'IBM Plex Mono',ui-monospace,monospace;letter-spacing:0;text-transform:none;white-space:pre-line;padding:10px 12px;border-radius:10px;box-shadow:0 8px 28px rgba(20,20,19,.22);pointer-events:none;opacity:0;transform:translateY(2px);transition:opacity 120ms var(--ease),transform 120ms var(--ease)}#tt.on{opacity:1;transform:none}
footer{margin-top:48px;border-top:1px solid var(--line);padding-top:18px;color:var(--soft-fg);font-size:12px}
footer p{margin:6px 0}
@page{size:A4;margin:16mm 14mm 18mm;@bottom-right{content:counter(page) ' / ' counter(pages);font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}@bottom-left{content:'loci-wgs · RUO';font:400 9px 'IBM Plex Mono',monospace;color:#6E6C63}}
@media print{.bar,nav.tabs{display:none}section.tab-r,section.tab-d{display:block!important}section.tab-d{break-before:page}summary:after{display:none}#tt{display:none}.tip{text-decoration:none}:root{--bg:#fff;--surface:#fff;--fg:#141413;--mut:#3F3E38;--soft-fg:#6E6C63;--line:#D8D5C7;--hair:rgba(216,213,199,.78);--acc-t:#8a6e00;--ok:#248A3D;--okdot:#34C759;--warn:#8a6e00;--soft:#F2F0E8;--f1:#C2410C;--f2:#9A7400;--f3:#4D7C0F;--f4:#0E7490;--shadow:none}main{padding:0;max-width:none}a{color:inherit}tr,summary,.kv,svg{break-inside:avoid}h2,h4{break-after:avoid}body{font-size:11px}.card,.panel,details,.legend{box-shadow:none}.head{grid-template-columns:repeat(4,1fr)}}
@media (max-width:720px){.cards{grid-template-columns:repeat(2,1fr)}h1{font-size:24px}.panel,details{padding-left:14px;padding-right:14px}#tt{max-width:calc(100vw - 16px)}.head{grid-template-columns:repeat(2,1fr)}.head div:nth-child(4n){border-right:1px solid var(--hair)}.head div:nth-child(2n){border-right:0}.head div:nth-last-child(-n+4){border-bottom:1px solid var(--hair)}.head div:nth-last-child(-n+2){border-bottom:0}}
"#;

const JS: &str = r#"
// the switches work without JavaScript (radio fields and CSS); the script only remembers the language
const L=document.getElementById('L-de'),E=document.getElementById('L-en');
try{const s=localStorage.getItem('loci-wgs-lang');if(s==='de')L.checked=true;if(s==='en')E.checked=true}catch(e){}
function lang(){const l=L.checked?'de':'en';document.documentElement.lang=l;try{localStorage.setItem('loci-wgs-lang',l)}catch(e){}}
[L,E].forEach(x=>x.addEventListener('change',lang));lang();
document.querySelectorAll('#T-r,#T-d').forEach(x=>x.addEventListener('change',()=>scrollTo(0,0)));
const tt=document.createElement('div');tt.id='tt';tt.setAttribute('role','tooltip');document.body.appendChild(tt);let cur=null;
function showT(el){cur=el;tt.textContent=el.dataset.tip;tt.classList.add('on');const r=el.getBoundingClientRect(),w=tt.offsetWidth,h=tt.offsetHeight;let x=Math.min(Math.max(8,r.left),innerWidth-w-8),y=r.bottom+8;if(y+h>innerHeight-8)y=Math.max(8,r.top-h-8);tt.style.left=x+'px';tt.style.top=y+'px'}
function hideT(){cur=null;tt.classList.remove('on')}
document.addEventListener('pointerover',e=>{if(e.pointerType!=='mouse')return;const el=e.target.closest('[data-tip]');if(el&&el!==cur)showT(el);else if(!el&&cur)hideT()});
document.addEventListener('focusin',e=>{const el=e.target.closest('[data-tip]');if(el)showT(el)});document.addEventListener('focusout',hideT);
document.addEventListener('click',e=>{const el=e.target.closest('[data-tip]');if(el&&el.tagName!=='A')showT(el);else if(!el)hideT()});
addEventListener('scroll',hideT,{passive:true});addEventListener('keydown',e=>{if(e.key==='Escape')hideT()});
addEventListener('beforeprint',()=>document.querySelectorAll('details').forEach(d=>d.open=true));
"#;

fn val(v: &Value) -> String {
    match v {
        Value::Null => "-".into(),
        Value::String(s) => s.clone(),
        Value::Bool(b) => if *b { "✓".into() } else { "✗".into() },
        x => x.to_string(),
    }
}

fn num(v: &Value) -> f64 {
    v.as_f64().unwrap_or(0.0)
}

fn list(v: &Value) -> Vec<Value> {
    v.as_array().cloned().unwrap_or_default()
}

/// a label with an explanation shown on hover, focus or tap
fn tip(text: &str, explain: &str) -> String {
    format!("<span class=\"tip\" tabindex=\"0\" data-tip=\"{}\">{text}</span>", esc(explain))
}

/// round axis values from 0 up to at most top: steps of 1, 2 or 5 times a power of ten
fn ticks(top: f64) -> Vec<f64> {
    let raw = (top / 4.0).max(1e-9);
    let p = 10f64.powf(raw.log10().floor());
    let step = [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= raw).unwrap();
    (0..).map(|i| i as f64 * step).take_while(|v| *v <= top + 1e-9).collect()
}

/// top of an axis: the next round value at or above v
fn nice_top(v: f64) -> f64 {
    let v = v.max(1.0);
    let p = 10f64.powf(v.log10().floor());
    [1.0, 2.0, 5.0, 10.0].iter().map(|m| m * p).find(|s| *s >= v).unwrap()
}

/// 95 % interval of a share k of n after Wilson
pub fn wilson(k: f64, n: f64) -> (f64, f64) {
    if n <= 0.0 {
        return (0.0, 1.0);
    }
    let z = 1.96f64;
    let p = k / n;
    let d = 1.0 + z * z / n;
    let c = (p + z * z / (2.0 * n)) / d;
    let h = z * (p * (1.0 - p) / n + z * z / (4.0 * n * n)).sqrt() / d;
    ((c - h).max(0.0), (c + h).min(1.0))
}

fn fmt_poly(p: &Value) -> String {
    let name = esc(p["poly"].as_str().unwrap_or(""));
    if p["not_scored"] == true {
        format!("<span class=\"pp ns\">{name}</span>")
    } else if p["found"] == true {
        format!("<span class=\"pp ok\">{name}</span>")
    } else {
        format!("<span class=\"pp no\">{name}</span>")
    }
}

/// the mtDNA from 1 to 16569: depth per 100 bases, the variants of the profile, the heteroplasmies
/// and the polymorphisms the haplogroup expects but the sample lacks
fn fig_mt_map(mt: &Value, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let (w, l, pw) = (860.0, 64.0, 780.0);
    let x = |p: f64| l + (p - 1.0).clamp(0.0, 16568.0) / 16568.0 * pw;
    let (vy, hy, my) = (22.0, 48.0, 70.0);
    let (d0, dh) = (210.0, 110.0);
    let h = 262.0;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", t("mtDNA: Varianten und Tiefe", "mtDNA: variants and depth"));
    for (y, lab) in [(vy, t("PROFIL", "PROFILE")), (hy, t("HETEROPL.", "HETEROPL.")), (my, t("FEHLEND", "MISSING"))] {
        s.push_str(&format!("<line class=\"grid\" x1=\"{l}\" y1=\"{y}\" x2=\"{}\" y2=\"{y}\"/><text class=\"axt\" x=\"0\" y=\"{}\">{lab}</text>", l + pw, y + 4.0));
    }
    for v in list(&mt["variants"]) {
        let px = x(num(&v["pos"]));
        let name = list(&v["notation"]).iter().map(val).collect::<Vec<_>>().join(" ");
        let tt = format!("{name} · {:.0} % · {} reads", num(&v["level"]) * 100.0, val(&v["depth"]));
        if v["in_profile"] == true {
            s.push_str(&format!("<line class=\"vp\" x1=\"{px:.1}\" y1=\"{}\" x2=\"{px:.1}\" y2=\"{}\"><title>{}</title></line>", vy - 9.0, vy + 9.0, esc(&tt)));
        } else if v["heteroplasmy"] == true {
            s.push_str(&format!("<circle class=\"vh\" cx=\"{px:.1}\" cy=\"{hy}\" r=\"4\"><title>{}</title></circle>", esc(&tt)));
        }
    }
    for p in list(&mt["haplogroup"]["missing"]) {
        let name = val(&p);
        let pos: f64 = name.chars().take_while(|c| c.is_ascii_digit()).collect::<String>().parse().unwrap_or(0.0);
        s.push_str(&format!("<circle class=\"vm\" cx=\"{:.1}\" cy=\"{my}\" r=\"4\"><title>{}</title></circle>", x(pos), esc(&name)));
    }
    // depth per 100 bases
    let dep: Vec<f64> = list(&mt["depth_per_100bp"]).iter().map(num).collect();
    let top = nice_top(dep.iter().cloned().fold(0.0, f64::max));
    let y = |v: f64| d0 - v.clamp(0.0, top) / top * dh;
    for tv in ticks(top) {
        s.push_str(&format!("<line class=\"grid\" x1=\"{l}\" y1=\"{:.1}\" x2=\"{}\" y2=\"{:.1}\"/><text class=\"ax\" x=\"{}\" y=\"{:.1}\" text-anchor=\"end\">{tv:.0}</text>", y(tv), l + pw, y(tv), l - 6.0, y(tv) + 4.0));
    }
    if !dep.is_empty() {
        let mut path = format!("M{l:.1},{d0:.1}");
        for (i, d) in dep.iter().enumerate() {
            let a = x(i as f64 * 100.0 + 1.0);
            let b = x(((i + 1) as f64 * 100.0).min(16569.0));
            path.push_str(&format!(" L{a:.1},{:.1} L{b:.1},{:.1}", y(*d), y(*d)));
        }
        path.push_str(&format!(" L{:.1},{d0:.1} Z", l + pw));
        s.push_str(&format!("<path class=\"dep\" d=\"{path}\"/>"));
    }
    s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{d0}\" x2=\"{}\" y2=\"{d0}\"/><line class=\"axl\" x1=\"{l}\" y1=\"{d0}\" x2=\"{l}\" y2=\"{}\"/>", l + pw, d0 - dh));
    let mut p: f64 = 0.0;
    while p <= 16000.0 {
        let px = x(p.max(1.0));
        s.push_str(&format!("<line class=\"axl\" x1=\"{px:.1}\" y1=\"{d0}\" x2=\"{px:.1}\" y2=\"{}\"/><text class=\"ax\" x=\"{px:.1}\" y=\"{}\" text-anchor=\"middle\">{p:.0}</text>", d0 + 4.0, d0 + 17.0));
        p += 2000.0;
    }
    s.push_str(&format!(
        "<text class=\"axt\" x=\"{:.1}\" y=\"{}\" text-anchor=\"middle\">{}</text><text class=\"axt\" transform=\"translate(12,{:.1}) rotate(-90)\" text-anchor=\"middle\">{}</text></svg>",
        l + pw / 2.0,
        h - 4.0,
        t("POSITION AUF DER mtDNA (rCRS, BASEN)", "POSITION ON THE mtDNA (rCRS, BASES)"),
        d0 - dh / 2.0,
        t("TIEFE (READS)", "DEPTH (READS)")
    ));
    s
}

/// every heteroplasmy with its level and the 95 % interval (Wilson) from its reads
fn fig_het(hets: &[Value], de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let (w, l, pw) = (860.0, 190.0, 640.0);
    let rh = 22.0;
    let top = 14.0;
    let h = top + rh * hets.len() as f64 + 44.0;
    let x = |v: f64| l + v.clamp(0.0, 1.0) * pw;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h:.0}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", t("Anteil jeder Heteroplasmie", "Level of every heteroplasmy"));
    let bottom = top + rh * hets.len() as f64;
    for i in 0..=5 {
        let v = i as f64 * 0.2;
        s.push_str(&format!("<line class=\"grid\" x1=\"{:.1}\" y1=\"{top}\" x2=\"{:.1}\" y2=\"{bottom:.1}\"/><line class=\"axl\" x1=\"{:.1}\" y1=\"{bottom:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/><text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{v:.1}</text>", x(v), x(v), x(v), x(v), bottom + 4.0, x(v), bottom + 17.0));
    }
    s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{bottom:.1}\" x2=\"{}\" y2=\"{bottom:.1}\"/>", l + pw));
    for (i, v) in hets.iter().enumerate() {
        let y = top + rh * (i as f64 + 0.5);
        let k = num(&v["forward"]) + num(&v["reverse"]);
        let n = num(&v["depth"]);
        let (lo, hi) = wilson(k, n);
        let lv = num(&v["level"]);
        let name = list(&v["notation"]).iter().map(val).collect::<Vec<_>>().join(" ");
        s.push_str(&format!(
            "<text class=\"gt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text><line class=\"ci\" x1=\"{:.1}\" y1=\"{y:.1}\" x2=\"{:.1}\" y2=\"{y:.1}\"/><circle class=\"vh\" cx=\"{:.1}\" cy=\"{y:.1}\" r=\"4.5\"><title>{} · {:.1} % ({:.1}–{:.1} %) · {} / {} reads</title></circle>",
            l - 10.0,
            y + 4.0,
            esc(&name),
            x(lo),
            x(hi),
            x(lv),
            esc(&name),
            lv * 100.0,
            lo * 100.0,
            hi * 100.0,
            k,
            n
        ));
    }
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text></svg>", l + pw / 2.0, h - 4.0, t("ANTEIL DER READS MIT DER VARIANTE", "SHARE OF READS WITH THE VARIANT")));
    s
}

/// Y: per node on the path to the haplogroup the markers in the derived state, and the markers in
/// the ancestral state (conflicts)
fn fig_y_path(y: &Value, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let mut nodes: Vec<(String, u32, u32)> = vec![];
    for (arr, der) in [(&y["path_markers"], true), (&y["path_conflicts"], false)] {
        for m in list(arr) {
            let n = val(&m[0]);
            let i = match nodes.iter().position(|x| x.0 == n) {
                Some(i) => i,
                None => {
                    nodes.push((n, 0, 0));
                    nodes.len() - 1
                }
            };
            if der {
                nodes[i].1 += 1;
            } else {
                nodes[i].2 += 1;
            }
        }
    }
    let (w, l, pw) = (860.0, 150.0, 640.0);
    let rh = 18.0;
    let top = 12.0;
    let bottom = top + rh * nodes.len() as f64;
    let h = bottom + 44.0;
    let max = nice_top(nodes.iter().map(|n| n.1.max(n.2) as f64).fold(1.0, f64::max));
    // square-root axis: the root carries hundreds of markers, the last nodes one or two
    let x = |v: f64| l + (v.clamp(0.0, max) / max).sqrt() * pw;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h:.0}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", t("Y-Marker je Knoten auf dem Weg", "Y markers per node on the path"));
    let mut tv: Vec<f64> = vec![0.0, 1.0, 10.0, 50.0, 100.0, 200.0, 500.0, 1000.0, 2000.0, 5000.0].into_iter().filter(|v| *v <= max).collect();
    if tv.len() > 6 {
        tv.retain(|v| *v == 0.0 || *v >= max / 50.0);
    }
    for v in tv {
        s.push_str(&format!("<line class=\"grid\" x1=\"{:.1}\" y1=\"{top}\" x2=\"{:.1}\" y2=\"{bottom:.1}\"/><line class=\"axl\" x1=\"{:.1}\" y1=\"{bottom:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/><text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{v:.0}</text>", x(v), x(v), x(v), x(v), bottom + 4.0, x(v), bottom + 17.0));
    }
    s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{bottom:.1}\" x2=\"{}\" y2=\"{bottom:.1}\"/>", l + pw));
    for (i, (n, d, a)) in nodes.iter().enumerate() {
        let yy = top + rh * i as f64;
        s.push_str(&format!("<text class=\"gt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>", l - 10.0, yy + rh / 2.0 + 4.0, esc(n)));
        let wd = (x(*d as f64) - l).max(if *d > 0 { 2.0 } else { 0.0 });
        s.push_str(&format!("<rect class=\"yd\" x=\"{l}\" y=\"{:.1}\" width=\"{wd:.1}\" height=\"{:.1}\" rx=\"2\"><title>{}: {d}</title></rect>", yy + 3.0, if *a > 0 { 7.0 } else { rh - 6.0 }, esc(n)));
        if *a > 0 {
            let wa = (x(*a as f64) - l).max(2.0);
            s.push_str(&format!("<rect class=\"ya\" x=\"{l}\" y=\"{:.1}\" width=\"{wa:.1}\" height=\"5\" rx=\"1\"><title>{}: {a}</title></rect>", yy + 11.0, esc(n)));
        }
        s.push_str(&format!("<text class=\"vl{}\" x=\"{:.1}\" y=\"{:.1}\">{d}{}</text>", if *a > 0 { " bad" } else { "" }, x(*d.max(a) as f64).max(l + 2.0) + 6.0, yy + rh / 2.0 + 4.0, if *a > 0 { format!(" / {a}") } else { String::new() }));
    }
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text></svg>", l + pw / 2.0, h - 4.0, t("MARKER (WURZEL-ACHSE)", "MARKERS (SQUARE-ROOT AXIS)")));
    s
}

/// a figure row: label, reference copies, alleles (copies, interval), genotype text
type RepeatRow = (String, f64, Vec<(f64, f64, f64)>, String);

/// repeats: per repeat the alleles (with their 95 % interval) and the reference length
fn fig_repeats(r: &Value, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let mut rows: Vec<RepeatRow> = vec![];
    for l in list(&r["loci"]) {
        for v in list(&l["variants"]) {
            let g: Vec<f64> = list(&v["genotype"]).iter().map(num).collect();
            let ci: Vec<Value> = list(&v["ci"]);
            let al: Vec<(f64, f64, f64)> = g.iter().enumerate().map(|(i, &a)| ci.get(i).map(|c| (a, num(&c[0]), if v["open_end"][i] == true { f64::INFINITY } else { num(&c[1]) })).unwrap_or((a, a, a))).collect();
            let label = format!("{} ({})", val(&v["id"]), val(&v["unit"]));
            rows.push((label, num(&v["reference_copies"]), al, list(&v["genotype"]).iter().map(val).collect::<Vec<_>>().join(" / ")));
        }
    }
    let (w, l, pw) = (860.0, 190.0, 560.0);
    let rh = 16.0;
    let top = 10.0;
    let bottom = top + rh * rows.len() as f64;
    let h = bottom + 44.0;
    let max = nice_top(rows.iter().flat_map(|r| std::iter::once(r.1).chain(r.2.iter().map(|a| if a.2.is_finite() { a.2 } else { a.1.max(a.0) }))).fold(10.0, f64::max));
    // square-root axis: most repeats have 5-40 copies, expansions hundreds
    let x = |v: f64| l + (v.clamp(0.0, max) / max).sqrt() * pw;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h:.0}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", t("Repeat-Längen je Allel", "Repeat lengths per allele"));
    let mut tv: Vec<f64> = vec![0.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 500.0, 1000.0].into_iter().filter(|v| *v <= max).collect();
    if tv.len() > 7 {
        tv.remove(1);
    }
    for v in tv {
        s.push_str(&format!("<line class=\"grid\" x1=\"{:.1}\" y1=\"{top}\" x2=\"{:.1}\" y2=\"{bottom:.1}\"/><line class=\"axl\" x1=\"{:.1}\" y1=\"{bottom:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/><text class=\"ax\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{v:.0}</text>", x(v), x(v), x(v), x(v), bottom + 4.0, x(v), bottom + 17.0));
    }
    s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{bottom:.1}\" x2=\"{}\" y2=\"{bottom:.1}\"/>", l + pw));
    for (i, (label, rc, al, gt)) in rows.iter().enumerate() {
        let yy = top + rh * i as f64 + rh / 2.0;
        s.push_str(&format!("<text class=\"gt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>", l - 10.0, yy + 4.0, esc(label)));
        s.push_str(&format!("<circle class=\"vm\" cx=\"{:.1}\" cy=\"{yy:.1}\" r=\"4\"><title>{}: {rc:.0}</title></circle>", x(*rc), t("Referenz", "reference")));
        for (k, (a, lo, hi)) in al.iter().enumerate() {
            let dy = if al.len() == 2 { if k == 0 { -2.5 } else { 2.5 } } else { 0.0 };
            if hi > lo {
                s.push_str(&format!("<line class=\"ci\" x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/>", x(*lo), yy + dy, x(*hi), yy + dy));
            }
            s.push_str(&format!("<line class=\"vp\" x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"><title>{}: {a:.0} ({})</title></line>", x(*a), yy - 6.0, x(*a), yy + 6.0, esc(label), if hi.is_finite() { format!("{lo:.0}-{hi:.0}") } else { format!("≥{lo:.0}") }));
        }
        s.push_str(&format!("<text class=\"vl\" x=\"{:.1}\" y=\"{:.1}\">{}</text>", l + pw + 12.0, yy + 4.0, esc(gt)));
    }
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text></svg>", l + pw / 2.0, h - 4.0, t("KOPIEN DER EINHEIT (WURZEL-ACHSE)", "COPIES OF THE UNIT (SQUARE-ROOT AXIS)")));
    s
}

/// pharmacogenes: per gene its defined positions and the alleles of the sample that differ
fn fig_pgx(p: &Value, de: bool) -> String {
    let t = |d: &'static str, e: &'static str| if de { d } else { e };
    let genes = list(&p["genes"]);
    let (w, l, pw) = (860.0, 90.0, 420.0);
    let rh = 18.0;
    let top = 10.0;
    let bottom = top + rh * genes.len() as f64;
    let h = bottom + 46.0;
    let mut s = format!("<svg viewBox=\"0 0 {w} {h:.0}\" width=\"{w}\" role=\"img\" aria-label=\"{}\">", t("Pharmakogene: Stellen und abweichende Allele", "Pharmacogenes: positions and alleles that differ"));
    for (i, g) in genes.iter().enumerate() {
        let yy = top + rh * i as f64 + rh / 2.0;
        let vs = list(&g["variants"]);
        let pos: Vec<f64> = vs.iter().map(|v| num(&v["position"])).collect();
        let (lo, hi) = (pos.iter().copied().fold(f64::INFINITY, f64::min), pos.iter().copied().fold(f64::NEG_INFINITY, f64::max));
        let x = |p: f64| if hi > lo { l + (p - lo) / (hi - lo) * pw } else { l + pw / 2.0 };
        s.push_str(&format!("<text class=\"gt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"end\">{}</text>", l - 10.0, yy + 4.0, esc(&val(&g["gene"]))));
        s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{yy:.1}\" x2=\"{:.1}\" y2=\"{yy:.1}\"/>", l + pw));
        for v in &vs {
            s.push_str(&format!("<line class=\"dep\" x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\"/>", x(num(&v["position"])), yy - 3.0, x(num(&v["position"])), yy + 3.0));
        }
        for v in &vs {
            let gt: Vec<u64> = list(&v["genotype"]).iter().filter_map(|a| a.as_u64()).collect();
            let alt = gt.iter().filter(|&&a| a != 0).count();
            if alt == 0 {
                continue;
            }
            let lab = if val(&v["rsid"]).is_empty() { val(&v["hgvs"]) } else { val(&v["rsid"]) };
            s.push_str(&format!("<circle class=\"{}\" cx=\"{:.1}\" cy=\"{yy:.1}\" r=\"4.5\"><title>{} {}: {}</title></circle>", if alt == 2 { "vh" } else { "vm" }, x(num(&v["position"])), esc(&val(&g["gene"])), esc(&lab), list(&v["reads"]).iter().map(val).collect::<Vec<_>>().join("/")));
        }
        let dv: Vec<String> = list(&g["diplotype"]).iter().map(val).collect();
        // single-variant genes name both alleles after the rsID: name it once
        let dip = match (dv.first().and_then(|a| a.split_once(' ')), dv.get(1).and_then(|b| b.split_once(' '))) {
            (Some((r1, a)), Some((r2, b))) if r1 == r2 && r1.starts_with("rs") => format!("{r1}: {a} / {b}"),
            _ if g["read_as"].is_array() => t("nicht bestimmt", "not determined").to_string(),
            _ => dv.join(" / "),
        };
        let short: String = if dip.chars().count() > 40 { dip.chars().take(39).collect::<String>() + "…" } else { dip.clone() };
        s.push_str(&format!("<text class=\"vl\" x=\"{:.1}\" y=\"{:.1}\"><title>{}</title>{}</text>", l + pw + 14.0, yy + 4.0, esc(&dip), esc(&short)));
    }
    s.push_str(&format!("<line class=\"axl\" x1=\"{l}\" y1=\"{bottom:.1}\" x2=\"{:.1}\" y2=\"{bottom:.1}\"/>", l + pw));
    for f in [0.0, 25.0, 50.0, 75.0, 100.0] {
        let xx = l + f / 100.0 * pw;
        s.push_str(&format!("<line class=\"axl\" x1=\"{xx:.1}\" y1=\"{bottom:.1}\" x2=\"{xx:.1}\" y2=\"{:.1}\"/><text class=\"ax\" x=\"{xx:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{f:.0} %</text>", bottom + 4.0, bottom + 17.0));
    }
    s.push_str(&format!("<text class=\"axt\" x=\"{:.1}\" y=\"{:.1}\" text-anchor=\"middle\">{}</text></svg>", l + pw / 2.0, h - 4.0, t("LAGE IM GEN (ANTEIL VON DER ERSTEN BIS ZUR LETZTEN DEFINIERTEN STELLE)", "POSITION IN THE GENE (SHARE FROM THE FIRST TO THE LAST DEFINED POSITION)")));
    s
}

fn grid(head: &[String], rows: &[Vec<String>]) -> String {
    let numeric = |c: &str| {
        let c = c.trim();
        matches!(c, "-" | "✓" | "✗" | "") || (c.trim_start_matches('-').starts_with(|ch: char| ch.is_ascii_digit()) && c.chars().all(|ch| ch.is_ascii_digit() || " .,/()-–%".contains(ch)))
    };
    let right: Vec<bool> = (0..head.len()).map(|i| i > 0 && rows.iter().any(|r| r.get(i).is_some_and(|c| c.starts_with(|ch: char| ch.is_ascii_digit() || ch == '-'))) && rows.iter().all(|r| r.get(i).is_none_or(|c| numeric(c)))).collect();
    let mut o = String::from("<div class=\"panel\"><table><thead><tr>");
    for (i, h) in head.iter().enumerate() {
        o.push_str(&format!("<th{}>{h}</th>", if right[i] { " class=\"n\"" } else { "" }));
    }
    o.push_str("</tr></thead><tbody>");
    for r in rows {
        o.push_str("<tr>");
        for (i, c) in r.iter().enumerate() {
            o.push_str(&format!("<td class=\"{}\">{c}</td>", if i == 0 { "g" } else if right.get(i) == Some(&true) { "n" } else { "" }));
        }
        o.push_str("</tr>");
    }
    o.push_str("</tbody></table></div>\n");
    o
}

fn table(o: &mut String, head: &[&str], rows: Vec<Vec<String>>) {
    let head: Vec<String> = head.iter().map(|h| h.to_string()).collect();
    o.push_str(&grid(&head, &rows));
}

/// what the page is built from
pub struct Data {
    pub sample: String,
    pub mt: Option<Value>,
    pub y: Option<Value>,
    pub mt_log: Vec<Value>,
    pub y_log: Vec<Value>,
    pub rep: Option<Value>,
    pub rep_log: Vec<Value>,
    pub pgx: Option<Value>,
    pub pgx_log: Vec<Value>,
    /// the report part of the same results
    pub report: Option<Value>,
}

fn header_of(log: &[Value]) -> Option<&Value> {
    log.iter().find(|e| e["kind"] == "header")
}

/// run time of a part: from its end, or (the page is written just before the end) its last event
fn seconds_of(log: &[Value]) -> Option<f64> {
    log.iter().rev().find(|e| e["kind"] == "end_run").and_then(|e| e["seconds"].as_f64()).or_else(|| log.last().and_then(|e| e["t"].as_f64()))
}

fn one(d: &Data, de: bool) -> String {
    let t = |a: &'static str, b: &'static str| if de { a } else { b };
    let mut o = String::new();
    o.push_str(&format!(
        "<div class=\"ruo\">{}</div>\n<div class=\"eyebrow\">{}</div><h1>{}</h1>\n",
        t("Nur für die Forschung · keine Diagnose", "Research use only · not for diagnosis"),
        t("Zielregionen aus dem Genom", "Target regions from the genome"),
        esc(&d.sample)
    ));
    let mut inputs: Vec<String> = vec![];
    let mut in_tip: Vec<String> = vec![];
    let mut version = String::from("-");
    let mut commit = String::from("unknown");
    for log in [&d.mt_log, &d.y_log, &d.rep_log, &d.pgx_log] {
        if let Some(h) = header_of(log) {
            version = val(&h["version"]);
            commit = val(&h["commit"]);
            for x in list(&h["inputs"]) {
                let n = val(&x["name"]);
                if !inputs.contains(&n) {
                    in_tip.push(format!("{n} · {} bytes · crc32 {} ({})", val(&x["bytes"]), val(&x["crc32"]), val(&x["crc32_scope"])));
                    inputs.push(n);
                }
            }
        }
    }
    let mut times: Vec<String> = vec![];
    if let Some(s) = seconds_of(&d.mt_log) {
        times.push(format!("mt {s:.1} s"));
    }
    if let Some(s) = seconds_of(&d.y_log) {
        times.push(format!("Y {s:.1} s"));
    }
    if let Some(s) = seconds_of(&d.rep_log) {
        times.push(format!("Repeats {s:.1} s"));
    }
    if let Some(s) = seconds_of(&d.pgx_log) {
        times.push(format!("PGx {s:.1} s"));
    }
    let dash = || "-".to_string();
    let cells = [
        (tip(t("Probe", "Sample"), t("Name der Probe, aus dem Namen der Ausgabedateien.", "Name of the sample, from the name of the output files.")), esc(&d.sample)),
        (tip(t("Eingabe", "Input"), &if in_tip.is_empty() { dash() } else { in_tip.join("\n") }), if inputs.is_empty() { dash() } else { esc(&inputs.join(", ")) }),
        (tip(t("Laufzeit", "Run time"), t("Dauer jedes Teils von der Eingabe bis zum Ergebnis.", "Time of each part from input to result.")), if times.is_empty() { dash() } else { times.join(" · ") }),
        (tip(t("Software", "Software"), &format!("loci-wgs {version} · commit {commit}")), format!("loci-wgs {}", esc(&version))),
        (
            tip(t("mt-Baum", "mt tree"), t("PhyloTree in rCRS-Schreibweise mit den Gewichten von Haplogrep, vom Nutzer geladen.", "PhyloTree in rCRS notation with the weights of Haplogrep, downloaded by the user.")),
            d.mt.as_ref().map(|m| esc(&val(&m["haplogroup"]["tree"]))).unwrap_or_else(dash),
        ),
        (
            tip(t("Tiefe chrM", "Depth chrM"), t("Mittlere Zahl verwendeter Reads je Position der mtDNA.", "Mean number of used reads per position of the mtDNA.")),
            d.mt.as_ref().map(|m| format!("{:.0}", num(&m["mean_depth"]))).unwrap_or_else(dash),
        ),
        (
            tip(t("Y-Baum", "Y tree"), t("YFull-Baum und Markerliste, wie Yleaf sie verteilt, vom Nutzer geladen.", "YFull tree and marker list as distributed by Yleaf, downloaded by the user.")),
            d.y.as_ref().map(|y| format!("YFull · {} {}", val(&y["markers_total"]), t("Marker", "markers"))).unwrap_or_else(dash),
        ),
        (
            tip(t("Y-Marker gelesen", "Y markers read"), t("Marker mit genug Reads für einen Zustand (abgeleitet oder ursprünglich).", "Markers with enough reads for a state (derived or ancestral).")),
            d.y.as_ref().map(|y| val(&y["markers_covered"])).unwrap_or_else(dash),
        ),
    ];
    o.push_str("<div class=\"head\">");
    for (a, b) in cells {
        o.push_str(&format!("<div><span>{a}</span><b>{b}</b></div>"));
    }
    o.push_str("</div>\n");
    o.push_str(&format!("<nav class=\"tabs seg\"><label for=\"T-r\">{}</label><label for=\"T-d\">{}</label></nav>\n", t("Ergebnis", "Result"), t("Details", "Details")));
    o.push_str("<section class=\"tab-r\">\n");

    // cards
    let card = |w: bool, big: String, label: String| format!("<div class=\"card{}\"><b>{big}</b><span>{label}</span></div>", if w { " w" } else { "" });
    o.push_str("<div class=\"cards\">");
    match &d.mt {
        Some(m) => {
            let b = &m["haplogroup"]["best"];
            let sc = num(&b["score"]);
            o.push_str(&card(false, esc(&val(&b["haplogroup"])), tip(t("mt-Haplogruppe", "mt haplogroup"), t("Knoten von PhyloTree mit der höchsten Übereinstimmung.", "Node of PhyloTree with the highest agreement."))));
            o.push_str(&card(sc < 0.8, format!("{sc:.3}"), tip(t("Übereinstimmung mt", "agreement mt"), t("Kulczynski-Maß wie Haplogrep: Mittel aus dem Anteil des Probengewichts, den die Haplogruppe erklärt, und dem Anteil des erwarteten Gewichts, den die Probe zeigt. Unter 0,8 ist die Zuordnung unsicher.", "Kulczynski measure as in Haplogrep: mean of the share of the sample weight that the haplogroup explains and the share of the expected weight that the sample shows. Below 0.8 the assignment is uncertain."))));
        }
        None => {
            o.push_str(&card(false, "–".into(), t("mt-Haplogruppe (nicht gerechnet)", "mt haplogroup (not run)").into()));
            o.push_str(&card(false, "–".into(), t("Übereinstimmung mt", "agreement mt").into()));
        }
    }
    match d.y.as_ref().map(|y| &y["best"]).filter(|b| b.is_object()) {
        Some(b) => {
            let sc = num(&b["score"]);
            o.push_str(&card(false, esc(&val(&b["haplogroup"])), tip(t("Y-Haplogruppe", "Y haplogroup"), t("Tiefster Knoten des YFull-Baums, dessen Weg die Marker der Probe am besten erklärt.", "Deepest node of the YFull tree whose path explains the markers of the sample best."))));
            o.push_str(&card(sc < 0.9, format!("{sc:.3}"), tip(t("Übereinstimmung Y", "agreement Y"), t("Mittel aus dem Anteil abgeleiteter Marker auf dem Weg unter allen gelesenen Markern des Wegs und dem Anteil der abgeleiteten Marker der Probe, die auf dem Weg liegen.", "Mean of the share of derived markers among all read markers of the path and the share of the sample's derived markers that lie on the path."))));
        }
        None => {
            let why = if d.y.is_some() { t("Y-Haplogruppe (keine abgeleiteten Marker)", "Y haplogroup (no derived markers)") } else { t("Y-Haplogruppe (nicht gerechnet)", "Y haplogroup (not run)") };
            o.push_str(&card(false, "–".into(), why.into()));
            o.push_str(&card(false, "–".into(), t("Übereinstimmung Y", "agreement Y").into()));
        }
    }
    o.push_str("</div>\n");

    if let Some(r) = &d.report {
        o.push_str(&assessment(r, de));
    }

    if let Some(m) = &d.mt {
        let hp = &m["haplogroup"];
        o.push_str(&format!(
            "<h2>{}</h2>\n<div class=\"panel fig\">{}<div class=\"keys\"><span><i class=\"vp\"></i>{}</span><span><i class=\"vh\"></i>{}</span><span><i class=\"vm\"></i>{}</span><span><i class=\"dep\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
            t("mtDNA", "mtDNA"),
            fig_mt_map(m, de),
            t("Variante im Profil (ab 50 % der Reads)", "variant in the profile (from 50 % of the reads)"),
            t("Heteroplasmie (3–97 %, beide Stränge)", "heteroplasmy (3–97 %, both strands)"),
            t("von der Haplogruppe erwartet, fehlt", "expected by the haplogroup, missing"),
            t("Tiefe je 100 Basen", "depth per 100 bases"),
            t(
                "Figure 1: Varianten dieser Probe auf der mtDNA (16 569 Basen, Referenz rCRS) über der Zahl verwendeter Reads je 100 Basen. Jede Marke nennt beim Zeigen Name, Anteil und Tiefe. Quelle: PREFIX.mt.json (variants, haplogroup.missing, depth_per_100bp).",
                "Figure 1: Variants of this sample on the mtDNA (16,569 bases, reference rCRS) above the number of used reads per 100 bases. Each mark names name, level and depth on pointing. Source: PREFIX.mt.json (variants, haplogroup.missing, depth_per_100bp)."
            )
        ));
        o.push_str(&format!("<h2>{}</h2>\n", t("Weg im Baum zur mt-Haplogruppe", "Path in the tree to the mt haplogroup")));
        o.push_str(&format!(
            "<div class=\"keys\"><span><span class=\"pp ok\">73G</span> {}</span><span><span class=\"pp no\">73G</span> {}</span><span><span class=\"pp ns\">73G</span> {}</span></div>",
            t("in der Probe", "in the sample"),
            t("fehlt", "missing"),
            t("nicht gewertet (Hotspot oder nicht abgedeckt)", "not scored (hotspot or not covered)")
        ));
        table(
            &mut o,
            &[t("Knoten", "Node"), t("Polymorphismen", "Polymorphisms")],
            list(&hp["path"]).iter().filter(|n| !list(&n["polys"]).is_empty()).map(|n| vec![esc(&val(&n["haplogroup"])), list(&n["polys"]).iter().map(fmt_poly).collect::<Vec<_>>().join(" ")]).collect(),
        );
        let extra: Vec<String> = list(&hp["extra"]).iter().map(|p| esc(&val(p))).collect();
        o.push_str(&format!(
            "<p class=\"alist\"><b>{}</b> ({}): {}</p>",
            t("Über die Haplogruppe hinaus", "Beyond the haplogroup"),
            extra.len(),
            if extra.is_empty() { "-".into() } else { extra.join(" ") }
        ));
        let hets: Vec<Value> = list(&m["variants"]).into_iter().filter(|v| v["heteroplasmy"] == true).collect();
        o.push_str(&format!("<h2>{}</h2>\n", t("Heteroplasmien", "Heteroplasmies")));
        if hets.is_empty() {
            o.push_str(&format!("<div class=\"panel prose\"><p>{}</p></div>\n", t("Keine Variante zwischen 3 und 97 % mit mindestens 3 Reads auf jedem Strang.", "No variant between 3 and 97 % with at least 3 reads on each strand.")));
        } else {
            o.push_str(&format!(
                "<div class=\"panel fig\">{}<div class=\"keys\"><span><i class=\"vh\"></i>{}</span><span><i class=\"ci\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
                fig_het(&hets, de),
                t("Anteil der Reads", "share of reads"),
                t("95-%-Intervall (Wilson)", "95 % interval (Wilson)"),
                if de {
                    format!("Figure 2: Die {} Heteroplasmien dieser Probe, n = Reads an der Stelle (beim Zeigen). In Wiederholungen (z. B. 16184-16193, 303-315) ist eine Längen-Heteroplasmie häufig und meist ohne Bedeutung. Quelle: PREFIX.mt.json (variants).", hets.len())
                } else {
                    format!("Figure 2: The {} heteroplasmies of this sample, n = reads at the position (on pointing). In repeats (e.g. 16184-16193, 303-315) a length heteroplasmy is common and mostly without meaning. Source: PREFIX.mt.json (variants).", hets.len())
                }
            ));
        }
    }

    if let Some(y) = &d.y {
        o.push_str(&format!("<h2>{}</h2>\n", t("Y-Chromosom", "Y chromosome")));
        if y["best"].is_object() {
            o.push_str(&format!(
                "<div class=\"panel fig\">{}<div class=\"keys\"><span><i class=\"yd\"></i>{}</span><span><i class=\"ya\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
                fig_y_path(y, de),
                t("Marker abgeleitet", "markers derived"),
                t("Marker ursprünglich (Widerspruch)", "markers ancestral (conflict)"),
                t(
                    "Figure 3: Für jeden Knoten auf dem Weg von der Wurzel zur Y-Haplogruppe die gelesenen Marker im abgeleiteten Zustand und die im ursprünglichen Zustand, die dem Weg widersprechen (Zahl rechts: abgeleitet / ursprünglich). Wurzel-Achse, damit Knoten mit einem Marker neben solchen mit Hunderten sichtbar bleiben. Quelle: PREFIX.y.json (path_markers, path_conflicts).",
                    "Figure 3: For every node on the path from the root to the Y haplogroup the read markers in the derived state, and those in the ancestral state that contradict the path (number on the right: derived / ancestral). Square-root axis, so that nodes with one marker stay visible next to those with hundreds. Source: PREFIX.y.json (path_markers, path_conflicts)."
                )
            ));
        } else {
            o.push_str(&format!("<div class=\"panel prose\"><p>{}</p></div>\n", t("Keine Y-Haplogruppe: kein Marker im abgeleiteten Zustand (Probe ohne Y-Chromosom oder zu wenige Reads).", "No Y haplogroup: no marker in the derived state (sample without a Y chromosome or too few reads).")));
        }
    }
    if let Some(r) = &d.rep {
        o.push_str(&format!(
            "<h2>{}</h2>\n<div class=\"panel fig\">{}<div class=\"keys\"><span><i class=\"vp\"></i>{}</span><span><i class=\"ci\"></i>{}</span><span><i class=\"vm\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
            t("Repeat-Längen", "Repeat lengths"),
            fig_repeats(r, de),
            t("Allel", "allele"),
            t("95-%-Intervall", "95 % interval"),
            t("Referenz", "reference"),
            if de {
                format!("Figure 4: Kopien der Repeat-Einheit je Allel an den {} Repeats des Katalogs ({}), Wurzel-Achse. Ein Allel nur aus Reads mit einer Flanke (Evidenz flanking) ist länger als die Reads und hat ein weites Intervall. Einordnung oben unter Kernaussagen. Quelle: PREFIX.repeats.json (genotype, ci, reference_copies).", r["loci"].as_array().map(|l| l.iter().map(|x| list(&x["variants"]).len()).sum::<usize>()).unwrap_or(0), esc(&val(&r["catalog"])))
            } else {
                format!("Figure 4: Copies of the repeat unit per allele at the {} repeats of the catalog ({}), square-root axis. An allele from reads with one flank only (evidence flanking) is longer than the reads and has a wide interval. Assessment above under key findings. Source: PREFIX.repeats.json (genotype, ci, reference_copies).", r["loci"].as_array().map(|l| l.iter().map(|x| list(&x["variants"]).len()).sum::<usize>()).unwrap_or(0), esc(&val(&r["catalog"])))
            }
        ));
    }
    if let Some(p) = &d.pgx {
        let n = list(&p["genes"]).len();
        o.push_str(&format!(
            "<h2>{}</h2>\n<div class=\"panel fig\">{}<div class=\"keys\"><span><i class=\"vh\"></i>{}</span><span><i class=\"vm\"></i>{}</span><span><i class=\"dep\"></i>{}</span></div><p class=\"note\">{}</p></div>\n",
            t("Pharmakogene", "Pharmacogenes"),
            fig_pgx(p, de),
            t("zwei Kopien", "two copies"),
            t("eine Kopie", "one copy"),
            t("untersuchte Stelle", "position looked at"),
            if de {
                format!("Figure 5: Die {n} Gene mit ihren Stellen aus den Allel-Definitionen (Strich), Lage im Gen von der ersten bis zur letzten Stelle. Kreise: von der Referenz abweichende Allele dieser Probe. Rechts der Diplotyp (Sternallele); Gene mit Kombination (DPYD) nennen die Varianten. Phänotyp und betroffene Wirkstoffe oben unter Kernaussagen. Quelle: PREFIX.pgx.json (genes, variants).")
            } else {
                format!("Figure 5: The {n} genes with their positions from the allele definitions (tick), placed from the first to the last position. Circles: alleles of this sample that differ from the reference. On the right the diplotype (star alleles); genes reported as combinations (DPYD) name the variants. Phenotype and drugs concerned above under key findings. Source: PREFIX.pgx.json (genes, variants).")
            }
        ));
    }
    o.push_str("</section>\n");
    o.push_str(&details_tab(d, de));
    o.push_str(&format!(
        "<footer><p>loci-wgs · PJ Labs · <a href=\"{REPO}\">{REPO}</a></p><p>{}</p><p>{}</p></footer>\n",
        t(
            "Bäume: PhyloTree Build 17 (van Oven 2015, rCRS-Fassung mit Gewichten von Haplogrep 3, Schönherr et al. 2023); YFull-Baum mit der Markerliste von Yleaf (Ralf et al. 2018). Repeat-Katalog: GRCh38-Katalog von ExpansionHunter (Dolzhenko et al. 2019, Apache License 2.0).",
            "Trees: PhyloTree Build 17 (van Oven 2015, rCRS version with the weights of Haplogrep 3, Schönherr et al. 2023); YFull tree with the marker list of Yleaf (Ralf et al. 2018). Repeat catalog: GRCh38 variant catalog of ExpansionHunter (Dolzhenko et al. 2019, Apache License 2.0)."
        ),
        t("Nur für die Forschung. Eine Haplogruppe beschreibt die mütterliche oder väterliche Linie, nicht die Herkunft eines Menschen als Ganzes.", "Research use only. A haplogroup describes the maternal or paternal line, not the ancestry of a person as a whole.")
    ));
    o
}

/// what the results say and how certain each statement is, from the report part (the same texts)
fn assessment(r: &Value, de: bool) -> String {
    let t = |a: &'static str, b: &'static str| if de { a } else { b };
    let m = val(&r["messages"][if de { "de" } else { "en" }]);
    let say = |x: &Value| esc(&crate::report::resolve(&m, x));
    let level = |f: &Value| f["certainty"]["level"].as_str().map(|l| if l == "none" { "open" } else if l == "partial" { "partial" } else { "certain" }).unwrap_or("open");
    let mut o = format!(
        "<h2>{}</h2>\n<div class=\"keys\"><span><i class=\"lv certain\"></i>{}</span><span><i class=\"lv partial\"></i>{}</span><span><i class=\"lv open\"></i>{}</span></div>\n<div class=\"panel\"><ul class=\"find\">",
        t("Kernaussagen und wie sicher sie sind", "Key findings and how certain they are"),
        t("gesichert", "supported"),
        t("mit Vorbehalt", "with reservation"),
        t("nicht sicher bestimmt", "not determined with certainty")
    );
    let f = list(&r["findings"]);
    // what needs attention first, in the order of the parts otherwise
    for want in ["open", "partial", "certain"] {
        for x in f.iter().filter(|x| level(x) == want) {
            let word = match want { "open" => t("nicht sicher bestimmt", "not determined with certainty"), "partial" => t("mit Vorbehalt", "with reservation"), _ => t("gesichert", "supported") };
            o.push_str(&format!("<li><i class=\"lv {want}\" role=\"img\" aria-label=\"{word}\"></i>{}", say(&x["text"])));
            if x["certainty"]["text"].is_object() {
                o.push_str(&format!("<span class=\"full\">{}</span>", say(&x["certainty"]["text"])));
            }
            if x["meaning"].is_object() {
                o.push_str(&format!("<span class=\"full\">{}</span>", say(&x["meaning"]["text"])));
            }
            o.push_str("</li>");
        }
    }
    o.push_str(&format!("</ul></div>\n<h2>{}</h2>\n<div class=\"panel prose\"><ul>", t("Grenzen", "Limits")));
    for l in list(&r["limits"]) {
        o.push_str(&format!("<li>{}</li>", say(&l["text"])));
    }
    o.push_str("</ul></div>\n");
    o
}

/// the tab "Details": the measurements behind each result, the decisions of the run and its parameters
fn details_tab(d: &Data, de: bool) -> String {
    let t = |a: &'static str, b: &'static str| if de { a } else { b };
    let mut o = String::from("<section class=\"tab-d\">\n");
    if let Some(m) = &d.mt {
        o.push_str(&format!("<h2>{}</h2>\n", t("mtDNA-Varianten", "mtDNA variants")));
        table(
            &mut o,
            &[t("Name", "Name"), t("Art", "Kind"), t("Ref.", "Ref."), t("Alt.", "Alt."), t("Anteil", "Level"), t("Tiefe", "Depth"), t("Reads +/−", "Reads +/−"), t("Profil", "Profile"), t("Heteropl.", "Heteropl.")],
            list(&m["variants"])
                .iter()
                .map(|v| {
                    vec![
                        esc(&list(&v["notation"]).iter().map(val).collect::<Vec<_>>().join(" ")),
                        esc(&val(&v["kind"])),
                        esc(&val(&v["reference"])),
                        esc(&val(&v["alt"])),
                        format!("{:.1} %", num(&v["level"]) * 100.0),
                        val(&v["depth"]),
                        format!("{} / {}", val(&v["forward"]), val(&v["reverse"])),
                        val(&v["in_profile"]),
                        val(&v["heteroplasmy"]),
                    ]
                })
                .collect(),
        );
        let wins: Vec<&Value> = d.mt_log.iter().filter(|e| e["kind"] == "decision" && e["subject"].as_str().is_some_and(|s| s.starts_with("window "))).collect();
        if !wins.is_empty() {
            o.push_str(&format!(
                "<h2>{}</h2>\n<p class=\"note\">{}</p>\n",
                t("Schwierige Regionen als Sequenz", "Hard regions as sequences"),
                t(
                    "In diesen Wiederholungen liest das Programm die ganze Sequenz jedes überspannenden Reads und benennt sie mit Namen des Baums (LOCI_MT_WINDOWS=0 schaltet das ab).",
                    "In these repeats the program reads the whole sequence of every spanning read and names it with names of the tree (LOCI_MT_WINDOWS=0 switches this off)."
                )
            ));
            table(
                &mut o,
                &[t("Region", "Region"), t("Ergebnis", "Result"), t("Reads", "Reads"), t("häufigste Sequenz", "most frequent sequence"), t("Anteil", "Share"), t("Sequenzen", "Sequences")],
                wins.iter()
                    .map(|e| {
                        let v = &e["values"];
                        vec![
                            esc(val(&e["subject"]).trim_start_matches("window ")),
                            esc(&val(&e["decision"])),
                            val(&v["spanning_reads"]),
                            format!("<span class=\"seq\">{}</span>", esc(&val(&v["most_frequent"]))),
                            v["most_frequent_level"].as_f64().map(|x| format!("{:.1} %", x * 100.0)).unwrap_or("-".into()),
                            val(&v["distinct_sequences"]),
                        ]
                    })
                    .collect(),
            );
        }
        let hp = &m["haplogroup"];
        o.push_str(&format!("<h2>{}</h2>\n", t("mt-Haplogruppen nach Übereinstimmung", "mt haplogroups by agreement")));
        let mut rows: Vec<Vec<String>> = vec![];
        for h in std::iter::once(&hp["best"]).chain(list(&hp["runners_up"]).iter()) {
            rows.push(vec![esc(&val(&h["haplogroup"])), format!("{:.4}", num(&h["score"])), format!("{:.1}", num(&h["found_weight"])), format!("{:.1}", num(&h["expected_weight"])), format!("{:.1}", num(&h["sample_weight"]))]);
        }
        table(&mut o, &[t("Haplogruppe", "Haplogroup"), t("Übereinstimmung", "Agreement"), t("gefunden", "found"), t("erwartet", "expected"), t("Probe", "sample")], rows);
        let rules = list(&m["rules_applied"]);
        if !rules.is_empty() {
            o.push_str(&format!("<p class=\"alist\"><b>{}</b>: {}</p>", t("Ausrichtungsregeln des Baums angewandt", "Alignment rules of the tree applied"), rules.iter().map(|r| esc(&val(r))).collect::<Vec<_>>().join(" · ")));
        }
        o.push_str(&format!("<p class=\"alist\"><b>{}</b>: {}</p>", t("Positionen unter 10 Reads", "Positions below 10 reads"), val(&m["not_covered"])));
    }
    if let Some(y) = &d.y {
        o.push_str(&format!("<h2>{}</h2>\n", t("Y-Haplogruppen nach Übereinstimmung", "Y haplogroups by agreement")));
        let mut rows: Vec<Vec<String>> = vec![];
        for h in std::iter::once(&y["best"]).filter(|b| b.is_object()).chain(list(&y["runners_up"]).iter()) {
            rows.push(vec![esc(&val(&h["haplogroup"])), format!("{:.4}", num(&h["score"])), val(&h["derived_on_path"]), val(&h["ancestral_on_path"]), val(&h["derived_all"]), val(&h["depth"])]);
        }
        table(&mut o, &[t("Haplogruppe", "Haplogroup"), t("Übereinstimmung", "Agreement"), t("abgel. auf Weg", "derived on path"), t("urspr. auf Weg", "ancestral on path"), t("abgel. gesamt", "derived total"), t("Tiefe im Baum", "depth in tree")], rows);
        let conf = list(&y["path_conflicts"]);
        if !conf.is_empty() {
            o.push_str(&format!("<h2>{}</h2>\n", t("Y-Marker gegen den Weg", "Y markers against the path")));
            table(
                &mut o,
                &[t("Knoten", "Node"), t("Marker", "Marker"), t("Reads abgel.", "Reads derived"), t("Reads urspr.", "Reads ancestral")],
                conf.iter().map(|c| vec![esc(&val(&c[0])), esc(&val(&c[1])), val(&c[2]), val(&c[3])]).collect(),
            );
        }
        o.push_str(&format!("<h2>{}</h2>\n", t("Y-Marker", "Y markers")));
        table(
            &mut o,
            &[t("Größe", "Quantity"), t("Wert", "Value")],
            vec![
                vec![t("in der Liste", "in the list").into(), val(&y["markers_total"])],
                vec![t("gelesen", "read").into(), val(&y["markers_covered"])],
                vec![t("abgeleitet", "derived").into(), val(&y["markers_derived"])],
                vec![t("ursprünglich", "ancestral").into(), val(&y["markers_ancestral"])],
                vec![t("unklar (Reads uneinig)", "unclear (reads disagree)").into(), val(&y["markers_unclear"])],
            ],
        );
    }
    if let Some(r) = &d.rep {
        o.push_str(&format!("<h2>{}</h2>\n", t("Repeats", "Repeats")));
        let dist = |v: &Value| v.as_object().map(|m| m.iter().map(|(k, n)| format!("{k}×{}", val(n))).collect::<Vec<_>>().join(" ")).unwrap_or_default();
        let mut rows = vec![];
        let mut reads = vec![];
        for l in list(&r["loci"]) {
            for v in list(&l["variants"]) {
                let ci = list(&v["ci"]).iter().enumerate().map(|(i, c)| if v["open_end"][i] == true { format!("≥{}", val(&c[0])) } else { format!("{}-{}", val(&c[0]), val(&c[1])) }).collect::<Vec<_>>().join(" / ") + &v["more"].as_object().map(|m| m.iter().map(|(c, n)| format!(" + {c} ({} Reads)", val(n))).collect::<String>()).unwrap_or_default();
                rows.push(vec![
                    esc(&val(&v["id"])),
                    esc(&format!("{}:{}", val(&l["contig"]), val(&l["start"]))),
                    esc(&val(&v["unit"])),
                    val(&v["reference_copies"]),
                    list(&v["genotype"]).iter().map(val).collect::<Vec<_>>().join(" / "),
                    if ci.is_empty() { "-".into() } else { ci },
                    esc(&val(&v["evidence"])),
                    format!("{} / {} / {}", val(&v["reads"]["spanning"]), val(&v["reads"]["flanking"]), val(&v["reads"]["in_repeat"])),
                    format!("{:.1}", num(&v["lod"])),
                ]);
                reads.push(vec![esc(&val(&v["id"])), format!("<span class=\"seq\">{}</span>", dist(&v["spanning_copies"])), format!("<span class=\"seq\">{}</span>", dist(&v["flanking_copies"]))]);
            }
        }
        table(
            &mut o,
            &[t("Repeat", "Repeat"), t("Ort", "Position"), t("Einheit", "Unit"), t("Ref.", "Ref."), t("Allele", "Alleles"), t("95 %", "95 %"), t("Evidenz", "Evidence"), t("Reads über / Flanke / innen", "Reads span / flank / inside"), "LOD"],
            rows,
        );
        o.push_str(&format!("<h2>{}</h2>\n", t("Repeat-Reads je Kopienzahl (Kopien×Reads)", "Repeat reads per copy number (copies×reads)")));
        table(&mut o, &[t("Repeat", "Repeat"), t("überspannende Reads", "spanning reads"), t("Reads mit einer Flanke (Untergrenze)", "reads with one flank (lower bound)")], reads);
        if let Some(m) = list(&r["loci"]).iter().filter(|l| l["id"] == "RFC1").find_map(|l| l["variants"][0]["motifs"].as_object()) {
            let units = m.iter().map(|(u, n)| format!("{} {}", esc(u), n)).collect::<Vec<_>>().join(", ");
            o.push_str(&format!("<p class=\"alist\"><b>{}</b>: {}</p>", t("RFC1, Reads je Basenfolge (AAGGG, ACAGG, AGGGC, AAGGC und AGAGG sind mit CANVAS verbunden)", "RFC1, reads per unit (AAGGG, ACAGG, AGGGC, AAGGC and AGAGG are linked to CANVAS)"), if units.is_empty() { "-".to_string() } else { units }));
        }
        o.push_str(&format!("<p class=\"alist\"><b>{}</b>: {} ({})</p>", t("Geschlecht für chrX", "Sex for chrX"), esc(&val(&r["sex"])), esc(&val(&r["sex_from"]))));
    }
    if let Some(p) = &d.pgx {
        o.push_str(&format!("<h2>{}</h2>\n", t("Pharmakogene", "Pharmacogenes")));
        let rows: Vec<Vec<String>> = list(&p["genes"])
            .iter()
            .map(|g| {
                vec![
                    esc(&val(&g["gene"])),
                    if g["read_as"].is_array() { t("nicht bestimmt", "not determined").to_string() } else { esc(&list(&g["diplotype"]).iter().map(val).collect::<Vec<_>>().join(" / ")) },
                    format!("{:.1}", num(&g["lod"])),
                    esc(&list(&g["equal"]).iter().map(|x| list(x).iter().map(val).collect::<Vec<_>>().join("/")).collect::<Vec<_>>().join(", ")),
                    esc(&list(&g["unexplained"]).iter().map(val).collect::<Vec<_>>().join(", ")),
                    list(&g["low_coverage"]).len().to_string(),
                    esc(&val(&g["definitions"])),
                ]
            })
            .collect();
        table(&mut o, &[t("Gen", "Gene"), t("Diplotyp", "Diplotype"), "LOD", t("gleich gut erklärt", "explained as well"), t("nicht erklärt", "not explained"), t("Stellen < 5 Reads", "positions < 5 reads"), t("Definitionen", "Definitions")], rows);
        o.push_str(&format!("<h2>{}</h2>\n", t("Pharmakogene: abweichende Stellen", "Pharmacogenes: positions that differ")));
        let mut rows = vec![];
        for g in list(&p["genes"]) {
            for v in list(&g["variants"]) {
                let gt: Vec<u64> = list(&v["genotype"]).iter().filter_map(|x| x.as_u64()).collect();
                if gt.iter().all(|&x| x == 0) {
                    continue;
                }
                let al = list(&v["alleles"]);
                rows.push(vec![
                    esc(&val(&g["gene"])),
                    esc(&val(&v["rsid"])),
                    esc(&val(&v["hgvs"])),
                    format!("<span class=\"seq\">{}</span>", esc(&gt.iter().map(|&i| val(&al[i as usize])).collect::<Vec<_>>().join(" / "))),
                    list(&v["reads"]).iter().map(val).collect::<Vec<_>>().join(" / "),
                    format!("{:.1}", num(&v["quality"])),
                ]);
            }
        }
        table(&mut o, &[t("Gen", "Gene"), "rsID", "HGVS", t("Genotyp (VCF)", "Genotype (VCF)"), t("Reads je Allel", "Reads per allele"), t("Qualität", "Quality")], rows);
    }
    o.push_str(&format!("<h2>{}</h2>\n", t("Reads", "Reads")));
    let parts: Vec<(&str, &Value)> = [("mt", d.mt.as_ref()), ("Y", d.y.as_ref())].into_iter().filter_map(|(n, v)| v.map(|v| (n, &v["reads"]))).collect();
    let keys = [
        ("seen", t("gelesen", "read")),
        ("secondary_or_supplementary", t("sekundär/ergänzend (verworfen)", "secondary/supplementary (dropped)")),
        ("duplicate", t("Duplikat (verworfen)", "duplicate (dropped)")),
        ("qc_fail", t("QC nicht bestanden (verworfen)", "QC fail (dropped)")),
        ("low_mapq", t("Mapping-Qualität zu klein (verworfen)", "mapping quality too low (dropped)")),
        ("used", t("verwendet", "used")),
    ];
    let mut head = vec![t("Reads", "Reads")];
    head.extend(parts.iter().map(|p| p.0));
    table(&mut o, &head, keys.iter().map(|(k, lab)| std::iter::once(lab.to_string()).chain(parts.iter().map(|p| val(&p.1[*k]))).collect()).collect());

    let decisions: Vec<&Value> = d.mt_log.iter().chain(d.y_log.iter()).chain(d.rep_log.iter()).chain(d.pgx_log.iter()).filter(|e| e["kind"] == "decision" && !e["subject"].as_str().is_some_and(|s| s.starts_with("window "))).collect();
    if !decisions.is_empty() {
        o.push_str(&format!("<h2>{}</h2>\n<div class=\"panel prose\">", t("Entscheidungen des Programms", "Decisions of the program")));
        if de {
            o.push_str("<p>Aus den Protokollen PREFIX.mt.log.jsonl, PREFIX.y.log.jsonl und PREFIX.repeats.log.jsonl, im Wortlaut (Englisch).</p>");
        }
        o.push_str("<ul>");
        for e in decisions {
            o.push_str(&format!("<li><b>{} · {}</b>: {} <span class=\"note\">({})</span></li>", esc(&val(&e["step"])), esc(&val(&e["subject"])), esc(&val(&e["decision"])), esc(&val(&e["reason"]))));
        }
        o.push_str("</ul></div>\n");
    }
    for (name, log) in [("mt", &d.mt_log), ("Y", &d.y_log), ("Repeats", &d.rep_log), ("PGx", &d.pgx_log)] {
        if let Some(hd) = header_of(log) {
            o.push_str(&format!("<h2>{} ({name})</h2>\n", t("Parameter des Laufs", "Parameters of the run")));
            let mut rows: Vec<Vec<String>> = vec![];
            if let Some(m) = hd["parameters"].as_object() {
                for (k, v) in m {
                    rows.push(vec![esc(k), esc(&if v.is_string() { val(v) } else { v.to_string() })]);
                }
            }
            if let Some(m) = hd["environment_set"].as_object() {
                for (k, v) in m {
                    rows.push(vec![esc(k), esc(&val(v))]);
                }
            }
            rows.push(vec![t("Befehl", "command").into(), esc(&list(&hd["command"]).iter().map(val).collect::<Vec<_>>().join(" "))]);
            table(&mut o, &[t("Parameter", "Parameter"), t("Wert", "Value")], rows);
        }
    }
    o.push_str("</section>\n");
    o
}

const EXTRA_CSS: &str = "
.lv.open{background:none;border:2px solid var(--warn)}.keys i.lv{border-radius:50%;width:8px;height:8px;margin-right:8px;vertical-align:1px}ul.find .full{margin-left:18px}
svg .axl{stroke:var(--soft-fg);stroke-width:1}
svg .vp{stroke:var(--acc);stroke-width:2.2}svg .vh{fill:var(--f4)}svg .vm{fill:var(--surface);stroke:var(--soft-fg);stroke-width:1.4}
svg .dep{fill:color-mix(in srgb,var(--soft-fg) 22%,var(--surface));stroke:var(--soft-fg);stroke-width:1}
svg .ci{stroke:var(--f4);stroke-width:2;stroke-linecap:round;opacity:.55}
svg .yd{fill:var(--acc)}svg .ya{fill:var(--warn)}
.keys i.vp{border:0;border-left:2.5px solid var(--acc);border-radius:0;width:6px}.keys i.vh{background:var(--f4);border-color:var(--f4);border-radius:50%}.keys i.vm{border-color:var(--soft-fg);border-radius:50%}
.keys i.dep{background:color-mix(in srgb,var(--soft-fg) 22%,var(--surface));border-color:var(--soft-fg)}.keys i.ci{border:0;border-top:2px solid var(--f4);border-radius:0;height:6px;opacity:.55}
.keys i.yd{background:var(--acc);border-color:var(--acc)}.keys i.ya{background:var(--warn);border-color:var(--warn)}
.pp{display:inline-block;margin:0 8px 2px 0;font-size:12px;white-space:nowrap}.pp.ok{color:var(--fg);font-weight:500}.pp.ok:before{content:'✓ ';color:var(--ok)}.pp.no{color:var(--warn)}.pp.no:before{content:'✗ '}.pp.ns{color:var(--soft-fg)}.pp.ns:before{content:'· '}
.seq{font-size:11px;overflow-wrap:anywhere}
";

/// the page; first language from `LOCI_LANG` (de/en) or `LANG`
pub fn render(d: &Data) -> String {
    let lang = std::env::var("LOCI_LANG").or_else(|_| std::env::var("LANG")).unwrap_or_default().to_ascii_lowercase();
    let first = if lang.starts_with("de") { "de" } else { "en" };
    let css = CSS.replace("F400", &b64(FONT400)).replace("F500", &b64(FONT500)) + EXTRA_CSS;
    let sample = esc(&d.sample);
    let mut o = format!(
        "<!DOCTYPE html>\n<html lang=\"{first}\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">\n<title>loci-wgs · {sample}</title>\n<style>{css}\n@page{{@bottom-left{{content:'{sample} · loci-wgs · RUO'}}}}</style></head><body>\n<input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-de\" aria-label=\"Deutsch\"{}><input class=\"sw\" type=\"radio\" name=\"lang\" id=\"L-en\" aria-label=\"English\"{}><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-r\" aria-label=\"Ergebnis / Result\" checked><input class=\"sw\" type=\"radio\" name=\"tab\" id=\"T-d\" aria-label=\"Details\">\n<header class=\"bar\"><div class=\"bar-in\"><div class=\"brand\">PJ Labs <i>·</i> loci-wgs</div><nav class=\"seg lang\"><label for=\"L-de\">Deutsch</label><label for=\"L-en\">English</label></nav></div></header>\n",
        if first == "de" { " checked" } else { "" },
        if first == "en" { " checked" } else { "" }
    );
    o.push_str(&format!("<main lang=\"de\" class=\"l-de\">\n{}</main>\n<main lang=\"en\" class=\"l-en\">\n{}</main>\n", one(d, true), one(d, false)));
    o.push_str("<script>");
    o.push_str(JS);
    o.push_str("</script></body></html>\n");
    o
}

fn read_json(p: &str) -> Option<Value> {
    std::fs::read_to_string(p).ok().and_then(|t| serde_json::from_str(&t).ok())
}

fn read_log(p: &str) -> Vec<Value> {
    std::fs::read_to_string(p).map(|t| t.lines().filter_map(|l| serde_json::from_str(l).ok()).collect()).unwrap_or_default()
}

/// write PREFIX.html from the results of all parts, as far as they exist
pub fn write(prefix: &str) -> Result<String, String> {
    let d = Data {
        sample: std::path::Path::new(prefix).file_name().map(|s| s.to_string_lossy().to_string()).unwrap_or_default(),
        mt: read_json(&format!("{prefix}.mt.json")),
        y: read_json(&format!("{prefix}.y.json")),
        mt_log: read_log(&format!("{prefix}.mt.log.jsonl")),
        y_log: read_log(&format!("{prefix}.y.log.jsonl")),
        rep: read_json(&format!("{prefix}.repeats.json")),
        rep_log: read_log(&format!("{prefix}.repeats.log.jsonl")),
        pgx: read_json(&format!("{prefix}.pgx.json")),
        pgx_log: read_log(&format!("{prefix}.pgx.log.jsonl")),
        report: crate::report::build(prefix).ok(),
    };
    if d.mt.is_none() && d.y.is_none() && d.rep.is_none() && d.pgx.is_none() {
        return Err(format!("{prefix}.mt.json, {prefix}.y.json, {prefix}.repeats.json, {prefix}.pgx.json: no result found"));
    }
    let out = format!("{prefix}.html");
    std::fs::write(&out, render(&d)).map_err(|e| format!("{out}: {e}"))?;
    Ok(out)
}

/// `loci-wgs html PREFIX`: the page again, e.g. after an update of the program
pub fn run(a: &[String]) {
    let Some(p) = a.first() else { crate::errors::fail("LO-E001", "usage: loci-wgs html PREFIX") };
    let prefix = p.trim_end_matches(".html").trim_end_matches(".json").trim_end_matches(".mt").trim_end_matches(".y").trim_end_matches(".repeats").trim_end_matches(".pgx");
    match write(prefix) {
        Ok(out) => eprintln!("[html] wrote {out}"),
        Err(e) if e.contains("no result") => crate::errors::fail("LO-E021", &e),
        Err(e) => crate::errors::fail("LO-E020", &e),
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn axis_steps_are_round() {
        assert_eq!(ticks(100.0), vec![0.0, 50.0, 100.0]);
        assert_eq!(ticks(2000.0), vec![0.0, 500.0, 1000.0, 1500.0, 2000.0]);
        assert_eq!(nice_top(3456.0), 5000.0);
        let (lo, hi) = wilson(10.0, 100.0);
        assert!((lo - 0.0552).abs() < 1e-3 && (hi - 0.1744).abs() < 1e-3, "{lo} {hi}");
    }
}
