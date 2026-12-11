#!/usr/bin/env python3
"""bake_vis.py - bake lại 2 widget ở phần Visualization từ code thật của nhóm.

  python code/bake_vis.py            # chạy từ thư mục DSA-presentation

Nguồn code:   code/hamilton_bruteforce_superstring.py : brute_hamilton
              code/fast_greedy.py : find_overlaps + greedy_events
Giao diện:    lấy từ assets/04-visualization/backup/{brute,fast_greedy}.html (widget cũ),
              chỉ thay dữ liệu trace và hàm tô màu (plan) cho khớp số dòng / tên biến mới.
Kết quả:      assets/04-visualization/{brute,fast_greedy}.html
"""
import copy, importlib.util, inspect, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
VIS = os.path.join(ROOT, "assets", "04-visualization")


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(HERE, name + ".py"))
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def snap(loc):
    out = {}
    for k, v in loc.items():
        if callable(v) or inspect.ismodule(v) or k.startswith("."):
            continue
        out[k] = json.loads(json.dumps(v, default=repr))
    return out


def trace(entry, fns, args):
    """Ghi lại từng dòng của các hàm trong `fns` (không đi vào hàm khác)."""
    codes = {f.__code__: f.__name__ for f in fns}
    steps = []

    def tracer(frame, event, arg):
        name = codes.get(frame.f_code)
        if name is None:
            return None
        steps.append({"l": frame.f_lineno, "f": name, "v": snap(frame.f_locals)})

        def local(frame, event, arg):
            if event in ("line", "return"):
                v = snap(frame.f_locals)
                if event == "return":
                    v["return"] = json.loads(json.dumps(arg, default=repr))
                st = {"l": frame.f_lineno, "f": name, "v": v}
                # list comprehension (PEP 709) sinh nhiều bước liền nhau trên cùng 1 dòng -> gộp
                if steps and steps[-1]["l"] == st["l"] and steps[-1]["f"] == name and event == "line":
                    steps[-1] = st
                else:
                    steps.append(st)
            return local
        return local

    sys.settrace(tracer)
    try:
        entry(*copy.deepcopy(args))
    finally:
        sys.settrace(None)
    return steps


def source_lines(fn, wraps):
    """Dòng code hiển thị: bỏ docstring, dòng trống, comment; dòng quá dài thì xuống dòng theo `wraps`."""
    lines, start = inspect.getsourcelines(fn)
    out, in_doc = [], False
    for i, t in enumerate(lines):
        s = t.rstrip("\n").rstrip()
        st = s.strip()
        if in_doc:
            in_doc = not st.endswith('"""')
            continue
        if st.startswith('"""'):
            in_doc = not (len(st) > 3 and st.endswith('"""'))
            continue
        if not st or st.startswith("#"):
            continue
        for at, indent in wraps.get(start + i, []):
            k = s.index(at) + len(at)
            s = s[:k].rstrip() + "\n" + " " * indent + s[k:].lstrip()
        out.append({"n": start + i, "t": s})
    return out


def template(name):
    s = open(os.path.join(VIS, "backup", name + ".html"), encoding="utf-8").read()
    m = re.search(r"const D=(\{.*?\}),\s*root", s, re.S)
    old = json.loads(m.group(1))
    return s[: m.start(1)] + "__DATA__" + s[m.end(1):], old


def replace_fn(s, name, body):
    a = s.index("function " + name + "(")
    b = s.index("\nconst ", a) if name == "planFast" else s.index("\nfunction ", a)
    return s[:a] + body + s[b:]


# dòng hiển thị trong ô code: chiều rộng tính theo đoạn dài nhất sau khi xuống dòng
WIDTH_OLD = "mx=Math.max(...D.lines.map(l=>l.t.length))"
WIDTH_NEW = 'mx=Math.max(...D.lines.flatMap(l=>l.t.split("\\n").map(x=>x.length)))'

PLAN_BRUTE = r"""function planBrute(st,g){
 const arr=g.processed_strings||g.unique_strings||g.strings||[],L=st.l,X={},bp=Array.isArray(g.best_path)?g.best_path:[];
 X.hl=bp;X.he=seq(bp);                                   // cam: best_path hiện tại
 if(L>=68&&L<=74&&Array.isArray(g.current_path)){X.cmp=g.current_path;X.ce=seq(g.current_path);}      // xanh: hoán vị đang xét
 else if(L>=77&&L<=80&&g.left_node!==undefined){const q=L>=78&&g.right_node!==undefined?[g.left_node,g.right_node]:[g.left_node];X.cmp=q;X.ce=seq(q);} // xanh: cạnh đang ghép
 return[arr,X];}"""

PLAN_FAST = r"""function planFast(st,nx,g){
 const arr=g.reads||[],L=st.l,f=nx.f,X={hl:[],he:[],cmp:[],ce:[],re:[],lab:{}};
 const add=(u,v,o)=>{X.hl.push(u,v);X.he.push([u,v]);if(o!=null)X.lab[u+">"+v]=o;};
 if(f==="find_overlaps"){
  if(L===29&&g.j!==undefined)X.cmp=[g.j];                              // dựng chỉ mục tiền tố
  if(Array.isArray(g.overlaps)&&g.overlaps.length){const q=g.overlaps[g.overlaps.length-1];add(q[1],q[2],q[0]);}   // cam: overlap vừa tìm thấy
  if(L>=32&&g.i!==undefined){X.cmp=[g.i];
   if((L===37&&nx.l===38)||(L>=38&&L<=40)){if(g.j!==undefined&&g.j!==g.i){X.cmp.push(g.j);X.ce=[[g.i,g.j]];X.lab[g.i+">"+g.j]=g.read_a.length-g.start_pos;}}}
  return[arr,X];}
 const sc=g.right||[];sc.forEach((v,k)=>{if(Array.isArray(v))add(k,v[0],v[1]);});       // cam: các cạnh đã nối (right)
 if(((L===72&&nx.l===73)||(L>=73&&L<=93))&&g.a!==undefined){
  const a=g.a,b=g.b,rej=((L===73||L===78)&&nx.l===72)||L===74||L===79||((L===73||L===78)&&(nx.l===74||nx.l===79));X.lab[a+">"+b]=g.overlap_len;
  if(rej)X.re=[[a,b]];                                                 // đỏ: cạnh bị bỏ qua
  else if(L>=81)X.mk={keep:a,cons:b,from:a,to:b};                      // nối a -> b
  else{X.cmp=[a,b];X.ce=[[a,b]];}                                      // xanh: cạnh đang xét
 }
 if(L===95||L===96)X.cmp=g.heads||[];
 if(((L===98&&nx.l===99)||(L>=99&&L<=109))&&g.head!==undefined){
  const q=[g.head];if(L>=100&&g.current!==undefined){let c=g.head,t=0;while(c!==g.current&&sc[c]&&t++<99){c=sc[c][0];q.push(c);}}
  X.cmp=q;X.ce=seq(q);const ek=new Set(X.ce.map(e=>e[0]+">"+e[1]));X.hl=X.hl.filter(t=>!q.includes(t));X.he=X.he.filter(e=>!ek.has(e[0]+">"+e[1]));}   // chuỗi đang duyệt: xanh đè cam
 return[arr,X];}"""


# chỉnh giao diện cho code mới: tên biến dài hơn, dòng code xuống dòng giữ thụt lề
UI_PATCHES = [
    (".vz-vars b{display:inline-block;width:15ch;", ".vz-vars b{display:inline-block;width:19ch;"),
    ("padding-left:18ch;text-indent:-18ch", "padding-left:21ch;text-indent:-21ch"),
    ("Math.ceil((18+JSON.stringify(x).length)", "Math.ceil((21+JSON.stringify(x).length)"),
    ("${l.d?'<span class=\"s\">'+esc(l.t)+'</span>':hl(l.t)}",
     "<span style=\"display:inline-block;vertical-align:top\">${hl(l.t)}</span>"),
]


def write(name, tpl, data):
    for a, b in UI_PATCHES:
        assert a in tpl, a
        tpl = tpl.replace(a, b)
    out = tpl.replace("__DATA__", json.dumps(data, ensure_ascii=False))
    open(os.path.join(VIS, name + ".html"), "w", encoding="utf-8").write(out)
    print(f"{name}.html: {len(data['steps'])} bước, {len(data['lines'])} dòng code")


def bake_brute():
    mod = load("hamilton_bruteforce_superstring")
    fn = mod.brute_hamilton
    tpl, old = template("brute")
    args = [old["steps"][0]["v"]["strings"]]          # giữ nguyên input cũ
    steps = trace(fn, [fn], args)
    lines = source_lines(fn, {
        61: [("if i != j else 0", 12)],
        69: [("sum(", 12)],
    })
    data = dict(old, lines=lines, steps=steps, hide=["num_strings", "unique_strings"], bp=[69])
    tpl = replace_fn(tpl, "planBrute", PLAN_BRUTE).replace(WIDTH_OLD, WIDTH_NEW)
    write("brute", tpl, data)


def bake_fast():
    mod = load("fast_greedy")
    tpl, old = template("fast_greedy")
    v0 = old["steps"][0]["v"]
    args = [v0["rs"], v0["m"]]                         # giữ nguyên input cũ
    fns = [mod.find_overlaps, mod.greedy_events]
    steps = trace(mod.greedy_events, fns, args)
    # các dòng 87-93 chỉ là thân dict trong events.append(...) -> không đổi biến, bỏ cho gọn
    steps = [st for st in steps if not (st["f"] == "greedy_events" and 87 <= st["l"] <= 93)]
    lines = source_lines(mod.find_overlaps, {20: [("find_overlaps(", 4), ("min_overlap: int", 0)]}) + \
        source_lines(mod.greedy_events, {44: [("greedy_events(", 4), ("min_overlap: int = 20", 0)]})
    data = dict(old, lines=lines, steps=steps, hide=["min_overlap", "n", "parent"], bp=[81, 111],
                hideAt=[{"f": "greedy_events", "from": 95,
                         "hide": ["edges", "left", "contig_lengths", "a", "b", "root_a", "root_b", "overlap_len"]}])
    tpl = replace_fn(tpl, "planFast", PLAN_FAST).replace(WIDTH_OLD, WIDTH_NEW)
    write("fast_greedy", tpl, data)


if __name__ == "__main__":
    bake_brute()
    bake_fast()
