"""Turn both wikis into one HTML page: python wiki/build_html.py  →  wiki.html in the repo root.

Pictures stay as separate files (wiki/images/, wiki/symfn/images/); the page links to them, so keep
wiki.html next to the wiki/ folder. Needs the `markdown` and `pygments` packages (pip install markdown pygments).
"""
from __future__ import annotations

import html
import re
import sys
from pathlib import Path

import markdown
import struct
from pygments import highlight
from pygments.formatters import HtmlFormatter
from pygments.lexers import BashLexer, PythonLexer, TextLexer

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
OUT = ROOT / "wiki.html"

BOOKS = [  # (prefix, title, folder, image prefix as seen from wiki.html)
    ("lb", "lovebomb", HERE, "wiki/images/"),
    ("sf", "symfn", HERE / "symfn", "wiki/symfn/images/"),
]

FENCE = re.compile(r"^```([^\n]*)\n(.*?)^```[ \t]*$", re.S | re.M)
OUTPUT = re.compile(r"<!-- out -->\n(.*?)<!-- /out -->", re.S)
IMAGE = re.compile(r"!\[([^\]]*)\]\(([^)]+)\)")


def slug(text):
    text = re.sub(r"<[^>]+>", "", text)
    text = html.unescape(text).lower()
    text = re.sub(r"[^\w\s-]", "", text)
    return re.sub(r"[\s_]+", "-", text).strip("-")


def page_id(prefix, path):
    return f"{prefix}-{slug(path.stem)}"


def render_code(lang, code):
    lang = lang.strip()
    raises = lang.endswith("raises")
    base = lang.split()[0] if lang else "text"
    lexer = {"python": PythonLexer, "bash": BashLexer, "sh": BashLexer}.get(base, TextLexer)()
    body = highlight(code, lexer, HtmlFormatter(nowrap=True))
    label = {"python": "python", "bash": "shell", "sh": "shell"}.get(base, base or "text")
    badge = '<span class="badge warn">raises</span>' if raises else ""
    return (f'<div class="code"><div class="code-head"><span>{label}</span>{badge}'
            f'<button class="copy" type="button" aria-label="Copy code">copy</button></div>'
            f'<pre class="hl"><code>{body}</code></pre></div>')


def png_size(rel):
    with open(ROOT / rel, "rb") as f:
        head = f.read(24)
    return struct.unpack(">II", head[16:24])


def render_output(block, img_prefix, title):
    parts = []
    for m in re.finditer(r"```text\n(.*?)\n```|!\[[^\]]*\]\(([^)]+)\)", block, re.S):
        if m.group(1) is not None:
            parts.append(f'<pre class="out"><code>{html.escape(m.group(1))}</code></pre>')
        else:
            src = img_prefix + m.group(2).split("images/", 1)[-1]
            w, h = png_size(src)
            parts.append(f'<figure class="plot"><a href="{src}" target="_blank" rel="noopener">'
                         f'<img loading="lazy" width="{w}" height="{h}" src="{src}" alt="Plot from the example above ({html.escape(title)})"></a></figure>')
    return '<div class="output"><div class="out-head">output</div>' + "".join(parts) + "</div>"


def convert_page(prefix, path, img_prefix, all_ids):
    src = path.read_text()
    pid = page_id(prefix, path)
    title_m = re.search(r"^# (.+)$", src, re.M)
    title = title_m.group(1).strip() if title_m else path.stem
    src = src[title_m.end():] if title_m else src
    stash = {}

    def keep(html_text):
        key = f"XSTASHX{len(stash):05d}X"
        stash[key] = html_text
        return f"\n\n{key}\n\n"

    src = OUTPUT.sub(lambda m: keep(render_output(m.group(1), img_prefix, title)), src)
    src = FENCE.sub(lambda m: keep(render_code(m.group(1), m.group(2))), src)
    body = markdown.markdown(src, extensions=["tables", "sane_lists"], output_format="html5")
    for key, val in stash.items():
        body = body.replace(f"<p>{key}</p>", val).replace(key, val)

    # links between pages → anchors on this page
    def link(m):
        href = m.group(1)
        if re.match(r"^[a-z]+://", href) or href.startswith("#"):
            return m.group(0)
        target, _, frag = href.partition("#")
        if not target.endswith(".md"):
            return m.group(0)
        tpath = (path.parent / target).resolve()
        tprefix = "sf" if tpath.parent == (HERE / "symfn").resolve() else "lb"
        tid = page_id(tprefix, tpath)
        return f'href="#{tid}-{slug(frag)}"' if frag else f'href="#{tid}"'

    body = re.sub(r'href="([^"]+)"', link, body)
    body = re.sub(r'src="images/', f'src="{img_prefix}', body)

    # heading ids, unique per page
    subs = []

    def heading(m):
        level, inner = m.group(1), m.group(2)
        hid = f"{pid}-{slug(inner)}"
        while hid in all_ids:
            hid += "-x"
        all_ids.add(hid)
        if level == "2":
            subs.append((hid, re.sub(r"<[^>]+>", "", inner)))
        return f'<h{level} id="{hid}"><a class="anchor" href="#{hid}" aria-hidden="true">#</a>{inner}</h{level}>'

    body = re.sub(r"<h([2-4])>(.*?)</h\1>", heading, body)
    body = body.replace("<table>", '<div class="table-wrap"><table>').replace("</table>", "</table></div>")
    return pid, title, subs, body


CSS = """
:root{--bg:#ffffff;--panel:#f7f7f8;--ink:#191919;--ink2:#5f6368;--line:#e4e4e7;--accent:#257de0;--accent-soft:#e8f1fc;
--code-bg:#f6f8fa;--out-bg:#fbfbfc;--warn:#b54708;--warn-bg:#fef3e7;--side:280px}
@media (prefers-color-scheme:dark){:root{--bg:#141517;--panel:#1b1c1f;--ink:#e8e8ea;--ink2:#a1a1aa;--line:#2c2d31;
--accent:#5aa2f0;--accent-soft:#1d2a3a;--code-bg:#1d1f23;--out-bg:#18191c;--warn:#f5a35c;--warn-bg:#33240f}
figure.plot img{background:#fff;border-radius:6px}}
*{box-sizing:border-box}html{scroll-padding-top:16px}
body{margin:0;background:var(--bg);color:var(--ink);font:15px/1.6 ui-sans-serif,-apple-system,"Segoe UI",Roboto,Helvetica,Arial,sans-serif}
a{color:var(--accent);text-decoration:none}a:hover{text-decoration:underline}
#side{position:fixed;inset:0 auto 0 0;width:var(--side);background:var(--panel);border-right:1px solid var(--line);
display:flex;flex-direction:column;z-index:20}
#side .brand{padding:18px 18px 10px;font-weight:700;font-size:17px;letter-spacing:.2px}
#side .brand small{display:block;font-weight:400;color:var(--ink2);font-size:12.5px;margin-top:2px}
#search{margin:4px 14px 10px;padding:8px 10px;border:1px solid var(--line);border-radius:8px;background:var(--bg);color:var(--ink);font:inherit;font-size:14px}
#search:focus{outline:2px solid var(--accent);outline-offset:-1px}
#hits{margin:-4px 16px 8px;font-size:12px;color:var(--ink2);min-height:16px}
nav{overflow-y:auto;padding:0 8px 24px;flex:1}
nav .book{margin:14px 10px 6px;font-size:11.5px;text-transform:uppercase;letter-spacing:.8px;color:var(--ink2);font-weight:600}
nav a.page{display:block;padding:5px 10px;border-radius:6px;color:var(--ink);font-size:14px;line-height:1.35}
nav a.page:hover{background:var(--accent-soft);text-decoration:none}
nav a.page.active{background:var(--accent-soft);color:var(--accent);font-weight:600}
nav ul{list-style:none;margin:2px 0 6px 12px;padding:0 0 0 8px;border-left:1px solid var(--line);display:none}
nav li.open>ul,nav.searching ul{display:block}
nav ul a{display:block;padding:2px 8px;font-size:13px;color:var(--ink2);line-height:1.4}
nav ul a.active{color:var(--accent)}
nav li.hidden,nav ul li.hidden{display:none}
main{margin-left:var(--side);padding:24px 48px 120px;max-width:calc(var(--side) + 1000px)}
section.page{padding-top:28px;border-top:1px solid var(--line);margin-top:40px}
section.page:first-of-type{border-top:0;margin-top:0}
.kicker{font-size:12px;text-transform:uppercase;letter-spacing:.8px;color:var(--ink2);font-weight:600}
h1{font-size:30px;line-height:1.2;margin:4px 0 14px}
h2{font-size:21px;margin:34px 0 10px;padding-top:4px}h3{font-size:17px;margin:24px 0 8px}h4{font-size:15px}
h2 .anchor,h3 .anchor,h4 .anchor{float:left;margin-left:-20px;width:20px;color:var(--ink2);opacity:0;font-weight:400}
h2:hover .anchor,h3:hover .anchor,h4:hover .anchor{opacity:1;text-decoration:none}
p,li{max-width:80ch}code{font:13px/1.5 ui-monospace,SFMono-Regular,Menlo,Consolas,monospace}
p code,li code,td code{background:var(--code-bg);padding:1px 5px;border-radius:4px;font-size:12.5px}
.code{border:1px solid var(--line);border-radius:10px;overflow:hidden;margin:14px 0 0;background:var(--code-bg)}
.code-head{display:flex;align-items:center;gap:8px;padding:4px 8px 4px 12px;font-size:11.5px;color:var(--ink2);border-bottom:1px solid var(--line);text-transform:uppercase;letter-spacing:.6px}
.code-head .copy{margin-left:auto;font:inherit;text-transform:none;letter-spacing:0;color:var(--ink2);background:none;border:1px solid transparent;border-radius:6px;padding:2px 8px;cursor:pointer}
.code-head .copy:hover{border-color:var(--line);color:var(--ink)}
.badge{font-size:10.5px;padding:1px 6px;border-radius:10px;text-transform:none;letter-spacing:0}
.badge.warn{color:var(--warn);background:var(--warn-bg)}
pre{margin:0;padding:12px 14px;overflow-x:auto}pre code{font-size:13px}
.output{border:1px solid var(--line);border-top:0;border-radius:0 0 10px 10px;background:var(--out-bg);margin:0 0 18px}
.code:has(+ .output){border-radius:10px 10px 0 0}
.out-head{font-size:11.5px;color:var(--ink2);padding:4px 12px;text-transform:uppercase;letter-spacing:.6px;border-bottom:1px dashed var(--line)}
pre.out code{color:var(--ink);white-space:pre}
figure.plot{margin:8px 12px 12px}figure.plot img{max-width:100%;height:auto;display:block;border:1px solid var(--line);border-radius:6px}
.code+:not(.output){margin-top:18px}
.table-wrap{overflow-x:auto;margin:12px 0}
table{border-collapse:collapse;font-size:14px}th,td{border-bottom:1px solid var(--line);padding:6px 12px;text-align:left;vertical-align:top}
th{color:var(--ink2);font-weight:600;font-size:12.5px;text-transform:uppercase;letter-spacing:.4px}
#top{position:fixed;right:20px;bottom:20px;background:var(--panel);border:1px solid var(--line);color:var(--ink);border-radius:20px;padding:6px 12px;font-size:13px;z-index:30}
#menu{display:none}
@media (max-width:900px){#side{transform:translateX(-100%);transition:transform .2s}
body.menu #side{transform:none;box-shadow:0 0 30px rgba(0,0,0,.25)}html{scroll-padding-top:60px}main{margin-left:0;padding:64px 18px 100px}
#menu{display:block;position:fixed;top:12px;left:12px;z-index:30;background:var(--panel);border:1px solid var(--line);color:var(--ink);border-radius:8px;padding:6px 12px;font:inherit;font-size:14px}}
mark{background:#ffe58a;color:#191919;border-radius:2px}
"""

JS = r"""
const nav=document.querySelector('nav'),search=document.getElementById('search'),hits=document.getElementById('hits');
const pages=[...document.querySelectorAll('section.page')];
const navItems=new Map([...nav.querySelectorAll('li.pg')].map(li=>[li.dataset.id,li]));
document.querySelectorAll('.copy').forEach(b=>b.addEventListener('click',()=>{
  const t=b.closest('.code').querySelector('code').innerText;
  navigator.clipboard.writeText(t).then(()=>{b.textContent='copied';setTimeout(()=>b.textContent='copy',1200)});}));
let texts=null;
search.addEventListener('input',()=>{
  const q=search.value.trim().toLowerCase();
  if(!texts)texts=new Map(pages.map(p=>[p.id,p.innerText.toLowerCase()]));
  nav.classList.toggle('searching',!!q);let n=0;
  navItems.forEach((li,id)=>{
    const title=li.querySelector('a.page').textContent.toLowerCase();
    const inPage=!q||title.includes(q)||texts.get(id).includes(q);
    li.classList.toggle('hidden',!inPage);if(q&&inPage)n++;
    li.querySelectorAll('ul li').forEach(s=>s.classList.toggle('hidden',!!q&&!s.textContent.toLowerCase().includes(q)&&!title.includes(q)));
  });
  hits.textContent=q?`${n} page${n==1?'':'s'} mention “${search.value.trim()}”`:'';
});
function activate(id){
  navItems.forEach((li,k)=>{const on=k===id;li.classList.toggle('open',on);li.querySelector('a.page').classList.toggle('active',on);});
  const li=navItems.get(id);if(li){const r=li.getBoundingClientRect(),nr=nav.getBoundingClientRect();
    if(r.top<nr.top||r.bottom>nr.bottom)li.scrollIntoView({block:'nearest'});}
}
const heads=[...document.querySelectorAll('section.page > h2[id]')];
let current=null;
function onScroll(){
  const y=window.scrollY+80;let page=pages[0];
  for(const p of pages){if(p.offsetTop<=y)page=p;else break;}
  if(page&&page.id!==current){current=page.id;activate(current);}
  let h=null;for(const x of heads){if(x.offsetTop<=y)h=x;else break;}
  nav.querySelectorAll('ul a').forEach(a=>a.classList.toggle('active',h&&a.getAttribute('href')==='#'+h.id));
}
document.addEventListener('scroll',onScroll,{passive:true});onScroll();
document.getElementById('menu').addEventListener('click',()=>document.body.classList.toggle('menu'));
nav.addEventListener('click',e=>{if(e.target.closest('a'))document.body.classList.remove('menu');});
document.addEventListener('keydown',e=>{if(e.key==='/'&&document.activeElement!==search){e.preventDefault();search.focus();}});
"""


def main():
    all_ids = set()
    books = []
    for prefix, name, folder, img in BOOKS:
        files = sorted(folder.glob("*.md"), key=lambda p: (p.stem != "Home", p.stem))
        books.append((name, [convert_page(prefix, p, img, all_ids) for p in files]))
    light = HtmlFormatter(style="friendly").get_style_defs(".hl")
    dark = HtmlFormatter(style="github-dark").get_style_defs(".hl")
    dark = dark.replace(".hl { background: #0d1117; }", "").replace(".hl {", ".hl {")
    pyg = (light.replace(".hl { background: #f0f0f0; }", "")
           + "\n@media (prefers-color-scheme:dark){" + dark + "}\n.hl{background:transparent!important}")
    nav_html, body_html = [], []
    for name, pages in books:
        nav_html.append(f'<div class="book">{name}</div><ul class="pages" style="display:block;margin:0;padding:0;border:0">')
        for pid, title, subs, body in pages:
            sub = "".join(f'<li><a href="#{h}">{html.escape(t)}</a></li>' for h, t in subs)
            label = "Overview" if title.lower().endswith("wiki") else title
            nav_html.append(f'<li class="pg" data-id="{pid}"><a class="page" href="#{pid}">{html.escape(label)}</a>'
                            + (f"<ul>{sub}</ul>" if sub else "") + "</li>")
            body_html.append(f'<section class="page" id="{pid}"><div class="kicker">{name}</div><h1>{html.escape(title)}</h1>{body}</section>')
        nav_html.append("</ul>")
    n_examples = sum(body.count('<div class="code">') for _, pages in books for *_, body in pages)
    doc = f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>lovebomb + symfn — wiki</title>
<meta name="description" content="Every lovebomb and symfn wiki page, with runnable examples and their real output.">
<style>{CSS}
{pyg}</style>
</head>
<body>
<button id="menu" type="button">☰ Contents</button>
<aside id="side">
  <div class="brand">lovebomb + symfn<small>wiki · {n_examples} examples with real output</small></div>
  <input id="search" type="search" placeholder="Search pages…  ( / )" aria-label="Search the wiki">
  <div id="hits" aria-live="polite"></div>
  <nav aria-label="Contents">{''.join(nav_html)}</nav>
</aside>
<main>
{''.join(body_html)}
</main>
<a id="top" href="#">↑ top</a>
<script>{JS}</script>
</body>
</html>
"""
    titles = {pid: title for _, pages in books for pid, title, *_ in pages}
    doc = re.sub(r'<a href="#([^"]+)">([^<]*\.md)</a>',
                 lambda m: f'<a href="#{m.group(1)}">{html.escape(titles.get(m.group(1), m.group(2)))}</a>', doc)
    OUT.write_text(doc)
    print(f"wrote {OUT.relative_to(ROOT)}: {len(doc) // 1024} KB, {sum(len(p) for _, p in books)} pages, {n_examples} code blocks")


if __name__ == "__main__":
    sys.exit(main())
